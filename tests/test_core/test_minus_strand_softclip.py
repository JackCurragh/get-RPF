"""Regression tests for reverse-strand BAM soft-clip orientation."""

from pathlib import Path

import pysam
import pytest

from getRPF.core.processors.alignment import STARAligner
from getRPF.core.processors.alignment_extractor import AlignmentBasedExtractor


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def _write_reverse_strand_bam(path: Path, n_reads: int = 30) -> Path:
    """Write a BAM of reverse-strand reads with known 5' (3 nt) and 3' (8 nt) clips."""
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    five_prime = "ACG"
    rpf = "G" * 28
    three_prime = "AGATCGGA"
    original_read = five_prime + rpf + three_prime
    bam_seq = _rc(original_read)  # SAM/BAM stores reverse-complement for flag 16

    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(n_reads):
            rec = pysam.AlignedSegment()
            rec.query_name = f"r{i}"
            rec.query_sequence = bam_seq
            rec.flag = 16  # reverse strand
            rec.reference_id = 0
            rec.reference_start = 100
            rec.mapping_quality = 60
            # Forward-reference CIGAR: 3' clip (8S) on left, 28M, 5' clip (3S) on right
            rec.cigartuples = [
                (4, len(three_prime)),
                (0, len(rpf)),
                (4, len(five_prime)),
            ]
            rec.query_qualities = pysam.qualitystring_to_array("I" * len(bam_seq))
            out.write(rec)
    return path


def test_star_aligner_soft_clipping_respects_reverse_strand(tmp_path: Path):
    bam_path = _write_reverse_strand_bam(tmp_path / "rev.bam", n_reads=20)
    aligner = STARAligner.__new__(STARAligner)
    stats = aligner._analyze_soft_clipping(bam_path)

    assert stats["total_reads_analyzed"] == 20
    assert stats["mean_5prime_clips"] == pytest.approx(3.0)
    assert stats["mean_3prime_clips"] == pytest.approx(8.0)


def test_alignment_extractor_soft_clipping_respects_reverse_strand(tmp_path: Path):
    bam_path = _write_reverse_strand_bam(tmp_path / "rev.bam", n_reads=30)
    extractor = AlignmentBasedExtractor.__new__(AlignmentBasedExtractor)
    extractor.adapters = []

    clip_stats = extractor._analyze_soft_clipping(bam_path)
    assert clip_stats.consensus_5p == 3
    assert clip_stats.consensus_3p == 8

    learned = extractor._learn_read_structure_reliable(bam_path)
    assert learned.five_prime.length == 3
    assert learned.five_prime.consensus_sequence == "ACG"
    assert learned.three_prime.length == 8
    assert learned.three_prime.consensus_sequence == "AGATCGGA"
