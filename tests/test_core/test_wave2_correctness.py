"""Regression tests for get-RPF Wave 2 correctness and crash fixes."""

import gzip
from pathlib import Path
from types import SimpleNamespace

from getRPF.core.pipeline import _weighted_extracted_population
from getRPF.core.processors.alignment import STARAligner
from getRPF.core.processors.collapsed import parse_collapsed_fasta
from getRPF.core.release import check_self_consistency


def test_parse_collapsed_fasta_keeps_max_reads_entry_and_syncs_counts(tmp_path: Path):
    fa = tmp_path / "reads.collapsed.fa"
    fa.write_text(">seq1_x10\nACGTACGT\n>seq2_x5\nTTTTGGGG\n>seq3_x2\nCCCCAAAA\n")

    sequences, counts = parse_collapsed_fasta(fa, "seq{id}_x{count}", max_reads=2)

    assert len(sequences) == 2
    assert set(sequences.keys()) == set(counts.keys())
    assert sequences["seq2_x5"] == "TTTTGGGG"
    assert counts["seq2_x5"] == 5


def test_star_aligner_prepare_input_respects_max_reads_and_multiline_gz_fasta(
    tmp_path: Path,
):
    fq = tmp_path / "reads.fastq"
    fq.write_text("".join(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n" for i in range(10)))
    aligner = STARAligner.__new__(STARAligner)
    aligner.max_reads = 3
    aligner.temp_files = []

    out_fq = aligner._prepare_input_file(fq, format="fastq")
    assert out_fq != fq
    assert len(out_fq.read_text().splitlines()) == 12  # 3 records * 4 lines

    fa_gz = tmp_path / "reads.fa.gz"
    with gzip.open(fa_gz, "wt") as fh:
        fh.write(">r1\nACGT\nTGCA\n>r2\nGGGG\nCCCC\n>r3\nAAAA\nTTTT\n")

    aligner.max_reads = 2
    out_from_fa = aligner._prepare_input_file(fa_gz, format="fasta")
    lines = out_from_fa.read_text().splitlines()
    assert len(lines) == 8  # 2 records * 4 lines
    assert lines[1] == "ACGTTGCA"
    assert lines[5] == "GGGGCCCC"


def test_star_aligner_parse_star_log_sums_all_unmapped_categories(tmp_path: Path):
    log = tmp_path / "Log.final.out"
    log.write_text(
        "Number of input reads |\t1000\n"
        "Uniquely mapped reads number |\t700\n"
        "Number of reads mapped to multiple loci |\t100\n"
        "Number of reads unmapped: too many mismatches |\t50\n"
        "Number of reads unmapped: too short |\t120\n"
        "Number of reads unmapped: other |\t30\n"
    )
    aligner = STARAligner.__new__(STARAligner)
    stats = aligner._parse_star_log(log)
    assert stats["unmapped"] == 200


def test_check_self_consistency_handles_trim_3p_exceeding_entropies():
    # trim_3p > len(entropies) must not raise IndexError
    sketch = SimpleNamespace(per_length={30: SimpleNamespace(entropy_3p=[1.5] * 12)})
    res = check_self_consistency(sketch, {30: {"trim_3p": 20}})
    assert res["arithmetic_closes"] is True


def test_weighted_extracted_population_handles_uncollapsed_fastq_and_weighted_sample(
    tmp_path: Path,
):
    # Case 1: collapse_output=False (no .collapsed.fa, only FASTQ)
    fq = tmp_path / "out.fastq"
    fq.write_text(
        "@r1\n"
        + "A" * 28
        + "\n+\n"
        + "I" * 28
        + "\n@r2\n"
        + "C" * 29
        + "\n+\n"
        + "I" * 29
        + "\n"
    )
    reads, length_dist = _weighted_extracted_population(fq)
    assert len(reads) == 2
    assert length_dist == {28: 1, 29: 1}

    # Case 2: collapsed FASTA with high-count first read must not starve other reads
    out2 = tmp_path / "sample2.fastq"
    collapsed = out2.with_suffix(".collapsed.fa")
    collapsed.write_text(f">seq1_x60000\n{'A' * 28}\n>seq2_x40000\n{'C' * 29}\n")
    reads2, length_dist2 = _weighted_extracted_population(out2)
    assert length_dist2 == {28: 60000, 29: 40000}
    assert len(reads2) == 50_000
    # Both sequences should be well represented (~60%/40%), not 100% seq1
    assert reads2.count("C" * 29) > 15_000
