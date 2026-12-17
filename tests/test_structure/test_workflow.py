"""`getRPF extract --infer-structure`: one command from FASTQ to RPFs."""

import json
from collections import Counter

from click.testing import CliRunner

from getRPF.cli import cli
from getRPF.core.structure.workflow import output_prefix

from .sim import fixed, nta, random_bases, simulate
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


def test_tandem_linker_reanchors_q3_and_recovers_exact_green_inserts(tmp_path):
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.workflow import infer_and_extract

    linker = "TTCGGATGTCACCTGA"
    library = simulate(
        five_prime=[random_bases(4)],
        three_prime=[random_bases(6), fixed(linker)],
        n_reads=5_000,
        read_length=75,
        error_rate=0,
    )
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, library.reads)
    outcome = infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        InferenceConfig(sample_reads=len(library.reads)),
        prepare_for_alignment=True,
        trim_recipe={"adapter": linker, "5p_barcode_length": 5},
        alignment_recovery=False,
    )
    report_data = json.loads(outcome.report_path.read_text())
    decisions = report_data["preparation"]["recipe_decisions"]
    assert decisions["tandem"]["paired_reads"] == len(library.reads)
    assert decisions["tandem"]["q3_supported_technical_length"] == 6
    assert decisions["5p_barcode_length"]["requested"] == 5
    assert decisions["5p_barcode_length"]["applied_length_cap"] == 4
    assert decisions["5p_barcode_length"]["actual_applied_lengths_by_input_length"] == {
        "75": {"4": len(library.reads)}
    }
    lines = outcome.reads_path.read_text().splitlines()
    observed = Counter(
        {
            sequence: int(header.rsplit("_x", 1)[1])
            for header, sequence in zip(lines[::2], lines[1::2])
        }
    )
    expected = Counter(
        read[start:end] for read, (start, end) in zip(library.reads, library.inserts)
    )
    assert observed == expected


def test_competing_upstream_anchor_keeps_the_disputed_interval(tmp_path):
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.workflow import infer_and_extract

    linker = "TTCGGATGTCACCTGA"
    competing_adapter = "TGGAATTCTCGGGTGCCAAGG"
    downstream_adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    library = simulate(
        five_prime=[random_bases(4)],
        three_prime=[fixed(competing_adapter), random_bases(6), fixed(linker)],
        n_reads=5_000,
        read_length=105,
        error_rate=0,
    )
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, library.reads)
    outcome = infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        InferenceConfig(sample_reads=len(library.reads)),
        prepare_for_alignment=True,
        trim_recipe={"adapter": linker},
        alignment_recovery=False,
    )
    decisions = json.loads(outcome.report_path.read_text())["preparation"][
        "recipe_decisions"
    ]
    assert "tandem" not in decisions
    assert decisions["adapter"]["status"] == "declined"
    lines = outcome.reads_path.read_text().splitlines()
    observed = Counter(
        {
            sequence: int(header.rsplit("_x", 1)[1])
            for header, sequence in zip(lines[::2], lines[1::2])
        }
    )
    expected = Counter(
        read[: read.index(downstream_adapter[:12])] for read in library.reads
    )
    assert observed == expected


def test_tandem_pairing_uses_the_current_read_order():
    from getRPF.core.structure.assemble import infer_structure
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.workflow import _tandem_inference

    linker = "TTCGGATGTCACCTGA"
    reads = simulate(
        five_prime=[random_bases(4)],
        three_prime=[random_bases(6), fixed(linker)],
        n_reads=5_000,
        read_length=75,
        error_rate=0,
    ).reads
    config = InferenceConfig(sample_reads=len(reads))
    initial = infer_structure(reads, config=config)
    refined = _tandem_inference(list(reversed(reads)), (), initial, linker, config)
    assert refined is not None
    assert refined[1]["paired_reads"] == len(reads)
    assert refined[0].q3.value.technical_length == 6


def test_protocol_path_obeys_shorter_q2_cut_than_recipe(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from getRPF.core.structure import workflow
    from getRPF.core.structure.assemble import infer_structure
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.model import Status
    from getRPF.core.structure.transform import Prepared

    library = simulate(five_prime=[random_bases(4)], n_reads=5_000, error_rate=0)
    inferred = infer_structure(library.reads)
    assert inferred.q2.status is Status.RESOLVED
    assert inferred.q2.value.technical_length == 4
    monkeypatch.setattr(workflow, "infer_structure", lambda *_args, **_kw: inferred)

    def protocol_cut(read, quality):
        adapter = read.index("AGATCGGAAGAG")
        return Prepared(
            read[5:adapter],
            quality[5:adapter],
            5,
            len(read) - adapter,
            "protocol",
            "protocol",
        )

    selection = SimpleNamespace(prepare=protocol_cut, to_dict=lambda: {})
    monkeypatch.setattr(
        "getRPF.core.structure.protocols.load_protocols",
        lambda *_args, **_kw: SimpleNamespace(assess=lambda *_args, **_kw: selection),
    )
    reads = ["ACGT" + "C" * 30 + "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"] * 200
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, reads)
    outcome = workflow.infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        InferenceConfig(sample_reads=len(reads)),
        prepare_for_alignment=True,
        trim_recipe={"5p_barcode_length": 5},
        alignment_recovery=False,
    )
    preparation = json.loads(outcome.report_path.read_text())["preparation"]
    decision = preparation["recipe_decisions"]["5p_barcode_length"]
    assert decision["requested"] == 5
    assert decision["supported_length"] == decision["applied_length_cap"] == 4
    assert decision["actual_applied_lengths_by_input_length"] == {
        str(len(reads[0])): {"4": len(reads)}
    }
    assert preparation["actual_bases_cut"]["5p"] == 4 * len(reads)


def test_per_length_preparers_keep_the_global_q2_cap(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from getRPF.core.structure import workflow
    from getRPF.core.structure.assemble import infer_structure
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.model import Status

    global_call = infer_structure(
        simulate(five_prime=[random_bases(4)], n_reads=5_000, error_rate=0).reads
    )
    local_call = infer_structure(
        simulate(five_prime=[random_bases(5)], n_reads=5_000, error_rate=0).reads
    )
    assert global_call.q2.status is local_call.q2.status is Status.RESOLVED
    assert global_call.q2.value.technical_length == 4
    assert local_call.q2.value.technical_length == 5
    calls = iter((global_call, local_call, local_call))
    monkeypatch.setattr(workflow, "infer_structure", lambda *_args, **_kw: next(calls))
    selection = SimpleNamespace(prepare=lambda *_: None, to_dict=lambda: {})
    monkeypatch.setattr(
        "getRPF.core.structure.protocols.load_protocols",
        lambda *_args, **_kw: SimpleNamespace(assess=lambda *_args, **_kw: selection),
    )
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    reads = ["ACGTA" + "C" * 18 + adapter[:12]] * 200 + [
        "ACGTA" + "C" * 23 + adapter[:12]
    ] * 200
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, reads)
    outcome = workflow.infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        InferenceConfig(sample_reads=len(reads)),
        prepare_for_alignment=True,
        trim_recipe={"5p_barcode_length": 5},
        alignment_recovery=False,
    )
    preparation = json.loads(outcome.report_path.read_text())["preparation"]
    assert preparation["actual_bases_cut"]["5p"] == 4 * len(reads)
    assert preparation["recipe_decisions"]["5p_barcode_length"]["per_input_length"] == {
        "35": {
            "requested": 5,
            "supported_length": 5,
            "applied_length_cap": 4,
            "status": "declined",
        },
        "40": {
            "requested": 5,
            "supported_length": 5,
            "applied_length_cap": 4,
            "status": "declined",
        },
    }


def test_protocol_path_uses_the_shorter_local_q2_cap(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from getRPF.core.structure import workflow
    from getRPF.core.structure.assemble import infer_structure
    from getRPF.core.structure.config import InferenceConfig
    from getRPF.core.structure.transform import Prepared

    def call(length):
        return infer_structure(
            simulate(
                five_prime=[random_bases(length)], n_reads=5_000, error_rate=0
            ).reads
        )

    calls = iter((call(4), call(2), call(5)))
    monkeypatch.setattr(workflow, "infer_structure", lambda *_args, **_kw: next(calls))

    def protocol_cut(read, quality):
        adapter = read.index("AGATCGGAAGAG")
        return Prepared(
            read[5:adapter],
            quality[5:adapter],
            5,
            len(read) - adapter,
            "protocol",
            "protocol",
        )

    selection = SimpleNamespace(prepare=protocol_cut, to_dict=lambda: {})
    monkeypatch.setattr(
        "getRPF.core.structure.protocols.load_protocols",
        lambda *_args, **_kw: SimpleNamespace(assess=lambda *_args, **_kw: selection),
    )
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    reads = ["ACGTA" + "C" * 18 + adapter[:12]] * 200 + [
        "ACGTA" + "C" * 23 + adapter[:12]
    ] * 200
    fastq = tmp_path / "input.fastq"
    write_fastq(fastq, reads)
    outcome = workflow.infer_and_extract(
        fastq,
        tmp_path / "prepared.fastq",
        InferenceConfig(sample_reads=len(reads)),
        prepare_for_alignment=True,
        alignment_recovery=False,
    )
    cuts = json.loads(outcome.report_path.read_text())["preparation"]["trim_plan"][
        "applied_cut_pairs_by_input_length"
    ]
    assert cuts == {"35": {"2,12": 200}, "40": {"4,12": 200}}
