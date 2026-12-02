"""`getRPF extract --infer-structure`: one command from FASTQ to RPFs."""

import json

from click.testing import CliRunner

from getRPF.cli import cli
from getRPF.core.structure.workflow import output_prefix

from .sim import nta, random_bases, simulate
from .test_cli_structure import write_fastq


def run(directory, reads, *args):
    directory.mkdir(parents=True, exist_ok=True)
    fastq = directory / "in.fastq"
    write_fastq(fastq, reads)
    out = directory / "out" / "s_trimmed.fastq"
    result = CliRunner().invoke(
        cli, ["extract", str(fastq), str(out), "--infer-structure", *args]
    )
    return result, out.parent


def report(out):
    return json.loads((out / "s_trimmed.extraction_report.json").read_text())


def test_output_prefix_matches_the_legacy_naming(tmp_path):
    assert output_prefix(tmp_path / "x_trimmed.fastq").name == "x_trimmed"
    assert output_prefix(tmp_path / "x.rpf.fastq.gz").name == "x.rpf"
    assert output_prefix(tmp_path / "x.fq.gz").name == "x"


def test_collapsed_output_counts_every_accepted_insert(tmp_path):
    library = simulate(five_prime=[random_bases(5)], n_reads=5_000)
    result, out = run(tmp_path, library.reads, "--collapsed-only")
    assert result.exit_code == 0, result.output
    extraction = report(out)
    assert extraction["status"] == "emitted"
    assert extraction["architecture"].startswith("[random 5 UMI][insert]")
    headers = [
        line
        for line in (out / "s_trimmed.collapsed.fa").read_text().splitlines()
        if line.startswith(">")
    ]
    counts = [int(header.rsplit("_x", 1)[1]) for header in headers]
    assert sum(counts) == extraction["extraction"]["accepted"] > 0
    for name in ("structure.json", "structure.txt", "seqspec.yaml"):
        assert (out / f"s_trimmed.{name}").exists()
    assert not (out / "s_trimmed.fastq").exists()


def test_fastq_output_keeps_names_qualities_and_umis(tmp_path):
    library = simulate(five_prime=[random_bases(5)], n_reads=5_000)
    result, out = run(tmp_path, library.reads)
    assert result.exit_code == 0, result.output
    name, sequence, _, quality = (out / "s_trimmed.fastq").read_text().splitlines()[:4]
    assert name.startswith("@r") and len(name.split("_")[-1]) == 5
    assert len(sequence) == len(quality)


def test_common_junction_bases_are_kept_and_flagged(tmp_path):
    skewed = {"T": 0.7, "C": 0.1, "A": 0.1, "G": 0.1}
    library = simulate(five_prime=[nta({2: 1.0}, skewed)])
    result, out = run(tmp_path, library.reads, "--collapsed-only")
    assert result.exit_code == 0, result.output
    extraction = report(out)
    assert extraction["status"] == "emitted"
    assert any(flag.startswith("Q2:") for flag in extraction["transform"]["flags"])
    assert "flag: Q2:" in (out / "s_trimmed.structure.txt").read_text()
    review, _ = run(tmp_path / "review", library.reads, "--fail-on", "review")
    assert review.exit_code == 3
    hold, _ = run(tmp_path / "hold", library.reads, "--fail-on", "hold")
    assert hold.exit_code == 0


def test_withheld_structure_writes_reports_and_no_reads(tmp_path):
    library = simulate(n_reads=20_000, n_transcripts=5_000, zipf_s=0.0)
    result, out = run(tmp_path, library.reads, "--collapsed-only")
    assert result.exit_code == 0, result.output
    extraction = report(out)
    assert extraction["status"] == "withheld"
    assert extraction["transform"]["reasons"]
    assert (out / "s_trimmed.structure.txt").exists()
    assert not (out / "s_trimmed.collapsed.fa").exists()
    held, _ = run(
        tmp_path / "hold", library.reads, "--collapsed-only", "--fail-on", "hold"
    )
    assert held.exit_code == 3


def test_preparation_recipe_caps_survive_length_and_adapter_alternatives(
    tmp_path, monkeypatch
):
    from dataclasses import replace
    from types import SimpleNamespace

    from getRPF.core.structure import workflow
    from getRPF.core.structure.anchors import Adapter
    from getRPF.core.structure.assemble import (
        build_preparation_architecture,
        infer_structure,
    )
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.model import Status

    config = InferenceConfig()
    library = simulate(five_prime=[random_bases(5)], n_reads=5_000, error_rate=0)
    inferred = infer_structure(library.reads)
    assert inferred.q2.status is Status.RESOLVED
    assert inferred.q2.value.technical_length == 5
    monkeypatch.setattr(workflow, "infer_structure", lambda *_args, **_kw: inferred)
    selection = SimpleNamespace(prepare=lambda *_: None, to_dict=lambda: {})
    protocols = SimpleNamespace(assess=lambda *_args, **_kw: selection)
    monkeypatch.setattr(
        "getRPF.core.structure.protocols.load_protocols", lambda *_: protocols
    )
    adapter = "AGATCGGAAGAG"
    reads = ["ACGTA" + "C" * 18 + adapter] * 200 + ["ACGTA" + "C" * 23 + adapter] * 200
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, reads)
    outcome = workflow.infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        config,
        prepare_for_alignment=True,
        trim_recipe={"5p_barcode_length": 3},
        alignment_recovery=False,
    )
    preparation = json.loads(outcome.report_path.read_text())["preparation"]
    assert preparation["actual_bases_cut"]["5p"] == 1_200
    assert preparation["input_reads"] == preparation["emitted_reads"] == 400
    decision = preparation["recipe_decisions"]["5p_barcode_length"]
    assert decision["status"] == "verified"
    assert set(decision["per_input_length"]) == {"35", "40"}
    assert all(
        entry["status"] == "verified" and entry["requested"] == 3
        for entry in decision["per_input_length"].values()
    )

    # Equivalent supported adapter leaves must preserve the same recipe cap.
    call = inferred.q1.value
    candidate = replace(call, adapter=Adapter("short_variant", adapter), candidates=())
    alternatives = replace(
        inferred,
        q1=replace(
            inferred.q1,
            value=replace(call, candidates=(replace(call, candidates=()), candidate)),
        ),
    )
    architecture = workflow._limit_recipe_span(
        build_preparation_architecture(alternatives, config), "Q2", 3
    )
    prepare = workflow._preparer(alternatives, architecture, config, False, True, True)
    prepared = prepare(reads[0], "I" * len(reads[0]))
    assert prepared.cut_5p == 3
    assert prepared.sequence.startswith("TA")
