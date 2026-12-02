"""Canary fixtures are always checked; real STAR integration is opt-in."""

import importlib.util
import os
import sys
from collections import Counter
from pathlib import Path

import pytest


@pytest.fixture(scope="module")
def canary():
    path = Path(__file__).resolve().parents[2] / "scripts" / "run_preparation_canary.py"
    spec = importlib.util.spec_from_file_location("getrpf_preparation_canary", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_constructed_canary_has_distinct_loci_and_unambiguous_adjacent_bases(canary):
    genome, records = canary.constructed_reads(reads_per_length=100)
    assert len(genome) == 100_000
    assert Counter(len(record.sequence) for record in records) == {35: 100, 40: 100}
    assert len({record.insert for record in records}) == 200
    for record in records:
        start = record.reference_start
        end = start + len(record.insert)
        assert record.insert == genome[start:end]
        assert record.sequence[record.trim_5p : -record.trim_3p] == record.insert
        assert record.sequence[record.trim_5p - 1] != genome[start - 1]
        assert record.sequence[-record.trim_3p] != genome[end]
    assert canary.constructed_reads(reads_per_length=100) == (genome, records)


def test_canary_collapse_parser_preserves_multiplicities_and_wrapped_sequence(
    canary, tmp_path
):
    path = tmp_path / "counts.fa"
    path.write_text(">seq1_x3\nACGT\nAC\n>seq2_x2\nACGTAC\n")
    assert canary.read_collapsed(path) == {"ACGTAC": 5}


def test_canary_no_reference_arm_retains_all_records(canary, tmp_path):
    from getRPF.core.structure.config import InferenceConfig

    _, records = canary.constructed_reads(reads_per_length=100)
    input_path = tmp_path / "input.fastq"
    canary.write_fastq(input_path, records)
    report, counts = canary._run_preparation(
        tmp_path / "prepared", input_path, InferenceConfig(sample_reads=len(records))
    )
    assert counts == Counter(record.sequence for record in records)
    assert (
        report["preparation"]["trim_plan"]["alignment_recovery"]["status"]
        == "reference_unavailable"
    )


@pytest.mark.skipif(
    not os.environ.get("GETRPF_CANARY_STAR"),
    reason="set GETRPF_CANARY_STAR to a working STAR executable",
)
def test_exact_truth_preparation_canary_with_star(canary, tmp_path):
    result = canary.run_canary(
        tmp_path / "canary",
        Path(os.environ["GETRPF_CANARY_STAR"]),
        reads_per_length=250,
    )
    assert result["status"] == "passed"
    assert result["exact_fraction"] >= 0.95
    assert result["final_alignment"]["fraction"] >= 0.95
