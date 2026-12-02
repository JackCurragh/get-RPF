"""P3 gate: the pileup must recover known structure, and no more than that.

Anchors come from the simulation truth, so these tests exercise the pileup
alone (spec §11). A test fails if the answer is wrong *or* more certain than
the truth allows.
"""

from collections import Counter

import pytest

from getRPF.core.structure import Status, infer_junctions
from getRPF.core.structure.config import InferenceConfig
from getRPF.core.structure.pileup import (
    FrameProfile,
    Pileup,
    PositionStats,
    _score,
    _Tally,
    call_junction,
)

from .sim import barcode, fixed, nta, random_bases, simulate

DEGENERATE_PREFIX = (
    "NNNNBBNNNBBBNGGG",
    "https://patents.google.com/patent/EP3798319A1/en",
)


def infer(library, trimmed=False):
    return infer_junctions(library.reads, None if trimmed else library.anchors)


def contradicted(answer):
    return {alt.value for alt in answer.alternatives if alt.verdict == "contradicted"}


def test_case1_insert_then_adapter_has_no_technical_bases():
    result = infer(simulate())
    assert result.pileup.groups >= 100
    for answer in (result.q2, result.q3):
        assert answer.status is Status.RESOLVED
        assert answer.value.technical_length == 0
        assert answer.value.nta_length == 0
        assert 1 in contradicted(answer)


def test_case2_five_prime_umi():
    result = infer(simulate(five_prime=[random_bases(5)]))
    assert result.q2.status is Status.RESOLVED
    assert result.q2.value.technical_length == 5
    assert result.q2.value.blocks == (("random", 5),)
    assert {4, 6} <= contradicted(result.q2)
    assert result.q3.value.technical_length == 0


def test_case3_three_prime_random_block():
    result = infer(simulate(three_prime=[random_bases(4)]))
    assert result.q3.status is Status.RESOLVED
    assert result.q3.value.technical_length == 4
    assert result.q3.value.blocks == (("random", 4),)
    assert result.q2.value.technical_length == 0


def test_case4_random_blocks_in_both_frames():
    result = infer(
        simulate(five_prime=[random_bases(3)], three_prime=[random_bases(4)])
    )
    assert (result.q2.status, result.q3.status) == (Status.RESOLVED, Status.RESOLVED)
    assert result.q2.value.technical_length == 3
    assert result.q3.value.technical_length == 4
    assert result.first_pass.consensus_trim == (0, 0)
    assert result.pileup.consensus_trim == (3, 4)


def test_source_degenerate_barcode_requires_position_by_position_support():
    pattern = DEGENERATE_PREFIX[0][:-3]

    def degenerate(rng):
        return "".join(rng.choice("CGT" if b == "B" else "ACGT") for b in pattern)

    library = simulate(five_prime=[degenerate, fixed("GGG")])
    ordinary = infer_junctions(library.reads, library.anchors, window=24)
    assert ordinary.q2.value.technical_length == 4
    result = infer_junctions(
        library.reads, library.anchors, window=24, prefix_patterns=[DEGENERATE_PREFIX]
    )
    assert result.q2.status is Status.RESOLVED
    assert result.q2.value.blocks == (("random", 13), ("fixed", 3))
    assert result.pileup.consensus_trim == (16, 0)
    assert any(e.metric == "corroborated_degenerate_prefix" for e in result.q2.evidence)


@pytest.mark.parametrize(
    "gap", ["unscored", "biology", "intermediate", "wrong_alphabet"]
)
def test_source_pattern_cannot_bridge_unsupported_position(gap):
    pattern = DEGENERATE_PREFIX[0]
    positions = []
    for i, base in enumerate(pattern + "NN"):
        allowed = "CGT" if base == "B" else (base if base in "ACGT" else "ACGT")
        composition = {b: (1 / len(allowed) if b in allowed else 0) for b in "ACGT"}
        agreement = 0.99 if i >= 13 else 0.3
        entropy = 0 if 13 <= i < 16 else (1.585 if base == "B" else 2.0)
        if i == 4:
            if gap == "wrong_alphabet":
                composition = {b: 0.25 for b in "ACGT"}
            else:
                agreement = {"unscored": None, "biology": 0.99, "intermediate": 0.65}[
                    gap
                ]
        positions.append(
            PositionStats(
                i + 1,
                1000,
                agreement,
                composition,
                entropy,
                max(composition.values()),
                {},
            )
        )
    profile = FrameProfile("read_start", tuple(positions))
    pileup = Pileup(100, 1000, 1000, (0, 0), profile, profile)
    answer = call_junction(profile, pileup, [], InferenceConfig(), [DEGENERATE_PREFIX])
    assert answer.value.technical_length == 4
    assert not any(
        e.metric == "corroborated_degenerate_prefix" for e in answer.evidence
    )


def test_case6_five_prime_nta_is_an_interval_not_a_trim():
    skewed_g = {"G": 0.85, "A": 0.05, "C": 0.05, "T": 0.05}
    result = infer(simulate(five_prime=[nta({0: 0.3, 1: 0.5, 2: 0.2}, skewed_g)]))
    call = result.q2.value
    assert result.q2.status is Status.INTERVAL
    assert call.technical_length == 0
    assert 1 <= call.nta_length <= 2
    assert max(call.nta_bases, key=call.nta_bases.get) == "G"


def test_case7_three_prime_nta():
    skewed_a = {"A": 0.7, "C": 0.1, "G": 0.1, "T": 0.1}
    result = infer(simulate(three_prime=[nta({1: 1.0}, skewed_a)]))
    call = result.q3.value
    assert result.q3.status is Status.INTERVAL
    assert call.technical_length == 0
    assert call.nta_length == 1


def test_case8_random_linker_then_single_barcode():
    result = infer(simulate(three_prime=[random_bases(5), fixed("TGCAT")]))
    assert result.q3.status is Status.RESOLVED
    assert result.q3.value.technical_length == 10
    assert result.q3.value.blocks == (("fixed", 5), ("random", 5))


def test_case9_random_linker_then_multiplexed_barcodes():
    four = barcode(["ACGTA", "CGTAC", "GTACG", "TACGT"])
    result = infer(simulate(three_prime=[random_bases(5), four]))
    assert result.q3.status is Status.RESOLVED
    assert result.q3.value.technical_length == 10
    assert result.q3.value.blocks == (("barcode", 5), ("random", 5))


def test_case10_trimmed_reads_use_the_read_end_as_anchor():
    result = infer(
        simulate(five_prime=[random_bases(4)], read_length=None), trimmed=True
    )
    assert result.q2.value.technical_length == 4
    assert result.q3.value.technical_length == 0


def test_case13_low_duplication_is_underpowered_not_absent():
    library = simulate(
        five_prime=[random_bases(5)], n_reads=20_000, n_transcripts=5_000, zipf_s=0.0
    )
    result = infer(library)
    for answer in (result.q2, result.q3):
        assert answer.status is Status.UNDERPOWERED
        assert answer.value is None
        assert "absent" not in answer.explanation


def test_five_prime_profile_uses_reads_without_a_located_three_prime_anchor():
    library = simulate(five_prime=[random_bases(5)])
    config = InferenceConfig(
        min_groups=3, min_group_distinct=2, min_scored_per_position=3
    )
    result = infer_junctions(library.reads, [None] * len(library.reads), config)
    assert result.first_pass.reads_used == len(library.reads)
    assert result.first_pass.anchor_reads_used == 0
    assert result.q2.evidence[0].value > 0
    assert result.q3.status is Status.NOT_OBSERVABLE


def test_powered_anchored_cohort_excludes_unlocated_adapter_seed_contamination():
    library = simulate(
        five_prime=[random_bases(3)], three_prime=[random_bases(4)], n_reads=10000
    )
    baseline = infer(library)
    # These reads have unknown insert ends. Their common technical suffix
    # must not group unrelated biology into the powered anchored cohort.
    unlocated = [read[:35] + "CTGTAGGCACCATCAAT" for read in library.reads]
    result = infer_junctions(
        library.reads + unlocated, library.anchors + [None] * len(unlocated)
    )
    assert result.q2 == baseline.q2
    assert result.q3 == baseline.q3
    assert result.pileup.reads_used == len(library.reads)
    assert result.q2.value.blocks == (("random", 3),)
    assert result.q3.value.blocks == (("random", 4),)


def test_every_answer_carries_provenance():
    result = infer(simulate(five_prime=[random_bases(5)]))
    for answer in (result.q2, result.q3):
        assert answer.evidence and answer.alternatives
        assert all(alt.reason for alt in answer.alternatives)
        assert "groups" in answer.explanation
    assert (
        "5 technical bases from the read start (5 nt random)" in result.q2.explanation
    )


def test_tied_leave_one_out_consensus_gets_fractional_credit():
    tally = _Tally()
    _score(Counter({"A": 2, "C": 2}), "A", False, tally, min_others=3)
    assert tally.scored == 1
    assert tally.agree == 0.5


def test_four_way_tied_consensus_does_not_pass_random_cutoff():
    tally = _Tally()
    _score(Counter({"A": 1, "C": 1, "G": 1, "T": 1}), "A", False, tally, min_others=3)
    assert tally.scored == 1
    assert tally.agree == 0.25


@pytest.mark.parametrize("frame", ["read_start", "anchor"])
@pytest.mark.parametrize("gap", ["intermediate", "biology", "unscored"])
def test_later_fixed_position_cannot_extend_trim_across_unsupported_gap(frame, gap):
    def position(index, kind):
        agreement = {
            "random": 0.25,
            "fixed": 0.99,
            "intermediate": 0.65,
            "biology": 0.99,
            "unscored": None,
        }[kind]
        return PositionStats(
            index,
            1000 if agreement is not None else 0,
            agreement,
            {"A": 1.0} if kind == "fixed" else {b: 0.25 for b in "ACGT"},
            0.0 if kind == "fixed" else 2.0,
            1.0 if kind == "fixed" else 0.25,
            {},
        )

    profile = FrameProfile(
        frame,
        tuple(
            position(index + 1, kind)
            for index, kind in enumerate(["random", gap, "fixed", "biology", "biology"])
        ),
    )
    pileup = Pileup(
        100,
        1000,
        1000,
        (0, 0),
        profile,
        profile,
        anchor_groups=100,
        anchor_reads_grouped=1000,
        anchor_reads_used=1000,
    )
    answer = call_junction(profile, pileup, ["ACGT" * 4] * 200, InferenceConfig())
    assert answer.value.technical_length == 1
    assert sum(length for _, length in answer.value.blocks) == 1
    if gap != "biology":
        assert answer.status is Status.AMBIGUOUS
        assert any(
            e.metric == "retained_technical_after_unsupported_gap"
            for e in answer.evidence
        )
