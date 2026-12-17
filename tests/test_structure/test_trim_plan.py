"""Exact-coordinate tests for bounded per-input-length clipping recovery."""

from pathlib import Path

from getRPF.core.structure.config import InferenceConfig
from getRPF.core.structure.transform import Prepared
from getRPF.core.structure.trim_plan import Clip, build_trim_plan, parse_probe_sam


def untouched(read, quality):
    return Prepared(read, quality, 0, 0, "unresolved", "unresolved")


def test_length_rules_use_joint_clips_and_original_lengths():
    reads = ["AC" + "G" * 28 + "T" * 5] * 210 + ["ACGT" + "C" * 29 + "T" * 7] * 210

    def align(probes, reference, config):
        return [
            Clip(i, 2, 5) if p.original_length == 35 else Clip(i, 4, 7)
            for i, p in enumerate(probes)
        ]

    plan = build_trim_plan(
        reads, untouched, InferenceConfig(), Path("ref"), runner=align
    )
    first = plan.prepare(reads[0], "I" * 35)
    second = plan.prepare(reads[-1], "I" * 40)
    assert first.sequence == "G" * 28
    assert second.sequence == "C" * 29
    assert (first.cut_5p, first.cut_3p) == (2, 5)
    assert (second.cut_5p, second.cut_3p) == (4, 7)
    assert plan.diagnostic["applied_rules"] == 2
    assert plan.rules[(35, True, True, 0, 0)].distinct_sequences == 1


def test_marginal_modes_cannot_invent_an_unobserved_pair():
    reads = ["ACGT" * 10] * 300

    def align(probes, reference, config):
        # Each marginal mode has 70% support, but their joint pair has only40%.
        return [
            Clip(i, *((2, 3) if i < 120 else (2, 7) if i < 210 else (6, 3)))
            for i in range(len(probes))
        ]

    plan = build_trim_plan(
        reads, untouched, InferenceConfig(), Path("ref"), runner=align
    )
    assert plan.prepare(reads[0], "I" * 40).sequence == reads[0]
    assert plan.rules[(40, True, True, 0, 0)].source == "retain"


def test_supported_cuts_are_not_applied_twice_and_resolved_end_is_not_learned():
    def partial(read, quality):
        return Prepared(read[3:], quality[3:], 3, 0, "protocol", "unresolved")

    def align(probes, reference, config):
        return [Clip(i, 5, 4) for i in range(len(probes))]

    read = "ACG" + "C" * 28 + "TTTT"
    plan = build_trim_plan(
        [read] * 200, partial, InferenceConfig(), Path("ref"), runner=align
    )
    result = plan.prepare(read, "I" * len(read))
    assert result.sequence == "C" * 28
    assert (result.cut_5p, result.cut_3p) == (3, 4)
    assert result.endpoint_5p == "protocol"


def test_known_lengths_bypass_alignment_and_new_lengths_are_retained():
    def known(read, quality):
        return Prepared(read[2:-3], quality[2:-3], 2, 3, "protocol", "protocol")

    def forbidden(*args):
        raise AssertionError("a confident layout does not need alignment")

    plan = build_trim_plan(
        ["C" * 35], known, InferenceConfig(), Path("ref"), runner=forbidden
    )
    assert plan.diagnostic["status"] == "not_needed"
    assert len(plan.prepare("C" * 40, "I" * 40).sequence) == 35
    assert (40, False, False, 0, 0) in plan.rules


def test_insufficient_support_and_missing_alignment_keep_reads():
    read = "ACGT" * 10

    def failed(*args):
        raise RuntimeError("reference unavailable")

    plan = build_trim_plan(
        [read] * 210, untouched, InferenceConfig(), Path("ref"), runner=failed
    )
    assert plan.diagnostic["status"] == "unavailable"
    assert plan.prepare(read, "I" * 40).sequence == read
    assert plan.prepare("G" * 33, "I" * 33).sequence == "G" * 33
    sparse = build_trim_plan(
        [read] * 10,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [Clip(i, 2, 3) for i in range(len(probes))],
    )
    assert sparse.rules[(40, True, True, 0, 0)].source == "retain"


def test_zero_and_one_base_clips_are_real_rules():
    read = "ACGT" * 10
    plan = build_trim_plan(
        [read] * 200,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [Clip(i, 1, 0) for i in range(len(probes))],
    )
    assert plan.prepare(read, "I" * 40).sequence == read[1:]
    assert plan.rules[(40, True, True, 0, 0)].trim_3p == 0


def test_supported_zero_clips_are_reported_without_an_applied_rule():
    read = "ACGT" * 10
    plan = build_trim_plan(
        [read] * 200,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [Clip(i, 0, 0) for i in range(len(probes))],
    )
    assert plan.prepare(read, "I" * len(read)).sequence == read
    assert plan.diagnostic["status"] == "zero_clip_supported"
    assert plan.diagnostic["applied_rules"] == 0
    assert plan.rules[(40, True, True, 0, 0)].decision == "zero_clip_supported"


def test_conflicting_clip_lengths_are_distinct_from_insufficient_alignments():
    read = "ACGT" * 10
    conflict = build_trim_plan(
        [read] * 200,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [
            Clip(i, 2 if i % 2 else 3, 0) for i in range(len(probes))
        ],
    )
    assert conflict.diagnostic["status"] == "conflicting_clip_lengths"
    assert conflict.rules[(40, True, True, 0, 0)].decision == "conflicting_clip_lengths"
    sparse = build_trim_plan(
        [read] * 10,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [Clip(i, 2, 0) for i in range(len(probes))],
    )
    assert sparse.diagnostic["status"] == "insufficient_alignments"
    assert sparse.rules[(40, True, True, 0, 0)].decision == "insufficient_alignments"


def test_sampling_is_bounded_stratified_and_deterministic():
    reads = ["C" * 35] * 1000 + ["G" * 40] * 100
    samples = []

    def align(probes, *_):
        samples.append([(p.original_length, p.original_sequence) for p in probes])
        return []

    for _ in range(2):
        build_trim_plan(
            reads,
            untouched,
            InferenceConfig(align_reads=100),
            Path("ref"),
            runner=align,
        )
    assert samples[0] == samples[1]
    assert len(samples[0]) == 100
    assert sum(length == 40 for length, _ in samples[0]) == 50


def test_probe_parser_orients_ends_and_excludes_nonunique_or_gapped_evidence():
    def sam(i, flag, cigar, nh=1):
        return f"probe_{i}\t{flag}\tchr1\t100\t255\t{cigar}\t*\t0\t0\t{'A'*40}\t*\tNH:i:{nh}\tMD:Z:28"

    clips = parse_probe_sam(
        [
            sam(0, 0, "3S28M4S"),
            sam(1, 16, "4S28M3S"),
            sam(2, 0, "3S14M50N14M4S"),
            sam(3, 0, "3S14M1I14M4S"),
            sam(4, 0, "3S28M4S", 2),
            sam(5, 256, "28M"),
            sam(6, 0, "14M"),
            sam(0, 0, "3S28M4S"),
        ]
    )
    assert clips == [Clip(0, 3, 4), Clip(1, 3, 4)]


def test_invalid_residual_correction_does_not_delete_the_read():
    read = "A" * 30
    plan = build_trim_plan(
        [read] * 200,
        untouched,
        InferenceConfig(),
        Path("ref"),
        runner=lambda probes, *_: [Clip(i, 20, 20) for i in range(len(probes))],
    )
    assert plan.prepare(read, "I" * 30).sequence == read
    assert plan.diagnostic["status"] == "rejected_nonpositive_insert"
    assert plan.diagnostic["applied_rules"] == 0


def test_residual_rules_do_not_mix_different_already_applied_cuts():
    first, second = "A" * 40, "C" * 40

    def partial(read, quality):
        cut = 0 if read[0] == "A" else 3
        return Prepared(read[cut:], quality[cut:], cut, 0, "unresolved", "protocol")

    def align(probes, *_):
        return [Clip(i, 5 - p.prepared.cut_5p, 0) for i, p in enumerate(probes)]

    plan = build_trim_plan(
        [first] * 800 + [second] * 200,
        partial,
        InferenceConfig(),
        Path("ref"),
        runner=align,
    )
    assert plan.prepare(first, "I" * 40).cut_5p == 5
    assert plan.prepare(second, "I" * 40).cut_5p == 5
