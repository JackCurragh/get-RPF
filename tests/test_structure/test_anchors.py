"""Step 2 behaviours that real data cannot isolate (spec §10.1 cases 11, 12,
15, 16 and tails). Real-library validation is in test_real_panel.py."""

import random
from dataclasses import replace

import pytest

from getRPF.core.structure import Status
from getRPF.core.structure.anchors import (
    Adapter,
    _extend,
    find_anchor,
    locate,
    observed_catalogue,
    probe_short_end,
)
from getRPF.core.structure.config import InferenceConfig
from getRPF.core.structure.observe import observe

from .sim import nta, simulate


def anchor(reads):
    return find_anchor(reads, observe(reads))


def truth_agreement(call, truth):
    pairs = [
        (got, want) for got, want in zip(call.insert_ends, truth) if want is not None
    ]
    return sum(got == want for got, want in pairs) / len(pairs)


def test_adapter_mid_read_is_found_and_p7_is_never_the_anchor():
    library = simulate(read_length=100, n_reads=10_000)
    answer = anchor(library.reads)
    assert answer.status is Status.RESOLVED
    assert answer.value.adapter.name == "truseq_3p"
    assert answer.value.downstream_consistency >= 0.95
    assert truth_agreement(answer.value, library.anchors) >= 0.98
    assert any(
        alt.value == "illumina_p7" and alt.verdict == "contradicted"
        for alt in answer.alternatives
    )


def test_unknown_adapter_is_discovered_de_novo():
    library = simulate(adapter="TCGTACGGAGTTCAGCATGCACTGA", n_reads=10_000)
    answer = anchor(library.reads)
    assert answer.status is Status.RESOLVED
    assert answer.value.source == "de_novo"
    assert answer.value.adapter.sequence.startswith("TCGTACGGAG")
    assert truth_agreement(answer.value, library.anchors) >= 0.95


def test_observed_architecture_adapters_are_available_to_anchor_inference():
    assert any(
        adapter.sequence == "ACTGTAGGCACCATCAATC"
        and adapter.name.startswith("observed:")
        for adapter in observed_catalogue()
    )

    reads = ["C" * 30 + "ACTGTAGGCACCATCAATC" for _ in range(300)]
    answer = anchor(reads)
    assert answer.value.adapter.sequence == "ACTGTAGGCACCATCAATC"


def test_two_adapters_make_q1_ambiguous():
    first = simulate(n_reads=6_000, seed=1)
    second = simulate(n_reads=4_000, seed=2, adapter="TGGAATTCTCGGGTGCCAAGG")
    answer = anchor(first.reads + second.reads)
    assert answer.status is Status.AMBIGUOUS


def test_reads_shorter_than_the_insert_have_no_anchor():
    answer = anchor(simulate(read_length=26, n_reads=5_000).reads)
    assert answer.status is Status.NOT_OBSERVABLE
    assert answer.value is None


def test_trimmed_reads_have_no_anchor():
    answer = anchor(simulate(read_length=None, n_reads=5_000).reads)
    assert answer.status is Status.NOT_OBSERVABLE


def test_fixed_length_35nt_is_a_recovery_candidate_not_raw_structure():
    reads = ["C" * 28 + "AGATCGG"] * 100
    observed = observe(reads)
    assert observed.input_state == "fixed_length_footprint_candidate"
    # Five-to-nine bases are evidence for recovery only; Q1 remains closed.
    assert find_anchor(reads, observed).status is Status.NOT_OBSERVABLE
    candidates = probe_short_end(reads)
    assert candidates[0].adapter.name == "truseq_3p"
    assert candidates[0].overlap == 7
    assert candidates[0].support == 1.0


def test_poly_a_tail_places_the_insert_end_at_the_run_start():
    tail = nta({n: 1.0 for n in range(8, 25)}, {"A": 1.0})
    library = simulate(three_prime=[tail], read_length=100, n_reads=10_000)
    answer = anchor(library.reads)
    assert answer.status is Status.INTERVAL
    assert answer.value.tail_base == "A"
    ends = [end for _, end in library.inserts]
    pairs = [
        (got, want)
        for got, want, located in zip(answer.value.insert_ends, ends, library.anchors)
        if got is not None and located is not None
    ]
    # The convention cuts early where an insert ends in A. It cuts late only
    # when a sequencing error hits the run's first base, which is rare.
    assert sum(got > want for got, want in pairs) / len(pairs) <= 0.005
    assert sum(got == want for got, want in pairs) / len(pairs) >= 0.7


def test_tail_padded_alias_uses_full_adapter_boundary_and_tail_error_budget():
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    padded = Adapter("tail_padded", "A" + adapter[:21])
    canonical = Adapter("canonical", adapter)
    # Two tail interruptions expose a one-base-dependent error budget if
    # the padded alias supplies the tail endpoint.
    read = (
        "TCGTATGCACATGGGGTAACACTACATGAAAGCCATATACAATAAATAAAAAAAAAAAAAACAAAA" + adapter
    )
    reads = [read] * 300
    config = InferenceConfig()
    baseline = find_anchor(reads, observe(reads), config, [canonical])
    result = find_anchor(reads, observe(reads), config, [padded, canonical])
    assert result.status is Status.INTERVAL
    assert result.value.adapter == canonical
    assert result.value.insert_ends == baseline.value.insert_ends


def test_prefixed_adapter_without_tail_keeps_its_distinct_boundary():
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    padded = Adapter("prefixed", "A" + adapter[:21])
    canonical = Adapter("canonical", adapter)
    reads = ["CGTC" * 7 + "A" + adapter] * 300
    result = find_anchor(reads, observe(reads), InferenceConfig(), [padded, canonical])
    assert result.status is Status.AMBIGUOUS
    assert {call.adapter.name for call in result.value.candidates} == {
        "prefixed",
        "canonical",
    }


def test_adapter_edge_allows_supported_substitutions_without_selecting_suffix():
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    reads = ["CGTC" * 7 + adapter] * 800
    reads += ["CGTC" * 7 + "G" + adapter[1:]] * 200
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[Adapter("full", adapter), Adapter("suffix", adapter[1:12])],
    )
    assert answer.status is Status.RESOLVED
    assert answer.value.adapter.name == "full"
    assert answer.value.insert_ends == (28,) * len(reads)


def _exhaustive_locate(read, adapter, config):
    for start in range(len(read)):
        overlap = min(len(adapter), len(read) - start)
        if overlap < config.min_partial_overlap:
            continue
        mismatches = sum(a != b for a, b in zip(read[start:], adapter))
        if mismatches * 10 <= config.max_mismatch_per_10nt * overlap:
            return start, overlap, mismatches, overlap == len(adapter)
    return None


@pytest.mark.parametrize("overlap", [10, 12, 19, 20, 29, 34])
def test_locator_finds_permitted_errors_inside_former_exact_seeds(overlap):
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    suffix = list(adapter[:overlap])
    for offset in range(overlap // 10):
        position = 1 + offset * 10
        suffix[position] = "C" if suffix[position] != "C" else "A"
    read = "T" * 28 + "".join(suffix)
    hit = locate(read, adapter, InferenceConfig())
    assert hit is not None
    assert hit.start == 28
    assert hit.mismatches == overlap // 10


def test_locator_matches_exhaustive_substitution_oracle():
    rng = random.Random(1827)
    for _ in range(400):
        adapter = "".join(rng.choices("ACGT", k=rng.randint(10, 38)))
        overlap = rng.randint(10, len(adapter))
        suffix = list(adapter[:overlap])
        for position in rng.sample(range(overlap), rng.randint(0, 5)):
            suffix[position] = rng.choice([b for b in "ACGT" if b != suffix[position]])
        read = "".join(rng.choices("ACGT", k=rng.randint(0, 30))) + "".join(suffix)
        config = replace(
            InferenceConfig(), max_mismatch_per_10nt=rng.choice([0.0, 0.5, 1.0, 2.0])
        )
        expected = _exhaustive_locate(read, adapter, config)
        hit = locate(read, adapter, config)
        assert (
            (hit.start, hit.overlap, hit.mismatches, hit.full)
            if hit is not None
            else None
        ) == expected


def test_adapter_identity_ambiguity_does_not_withhold_identical_boundaries():
    adapter = "TGCACTAGTCGATCAGTACG"
    reads = ["ACGT" * 7 + adapter] * 200
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[
            Adapter("first_identity", adapter),
            Adapter("second_identity", adapter),
        ],
    )
    assert answer.status is Status.RESOLVED
    assert len(answer.value.candidates) == 2
    assert not answer.value.conflicting_reads
    assert all(
        candidate.insert_ends == (28,) * 200 for candidate in answer.value.candidates
    )


def test_nondominated_overlapping_adapters_with_different_starts_remain_ambiguous():
    adapter = "ACTGTAGGCACCATCAATC"
    reads = ["ACGT" * 7 + adapter + "T"] * 200
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[Adapter("first", adapter), Adapter("shifted", adapter[1:] + "T")],
    )
    assert answer.status is Status.AMBIGUOUS
    assert answer.value.conflicting_reads == tuple(range(200))
    assert {candidate.insert_ends[0] for candidate in answer.value.candidates} == {
        28,
        29,
    }


def test_shorter_suffix_is_reported_as_shadowed_by_full_adapter_evidence():
    adapter = "ACTGTAGGCACCATCAATC"
    reads = ["ACGT" * 7 + adapter] * 200
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[Adapter("full", adapter), Adapter("suffix", adapter[1:])],
    )
    assert answer.status is Status.RESOLVED
    assert [candidate.adapter.name for candidate in answer.value.candidates] == ["full"]
    assert any(
        item.metric == "shadowed_adapter_aliases" and "suffix" in item.value
        for item in answer.evidence
    )


def test_short_suffix_support_advantage_does_not_override_long_adapter():
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    reads = []
    for index in range(500):
        sequence = list(adapter)
        if index < 10:
            for position in (15, 18, 20, 25):
                sequence[position] = "C" if sequence[position] != "C" else "A"
        reads.append("ACGT" * 7 + "".join(sequence))
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[Adapter("full", adapter), Adapter("suffix", adapter[1:13])],
    )
    assert answer.status is Status.RESOLVED
    assert answer.value.adapter.name == "full"
    assert answer.value.support == 0.98
    assert [candidate.adapter.name for candidate in answer.value.candidates] == ["full"]


def test_padded_adapter_cannot_consume_random_umi_to_manufacture_overlap():
    rng = random.Random(612)
    adapter = "CTGTAGGCACCATCAAT"
    reads = []
    for index in range(1000):
        prefix = "".join(rng.choices("ACGT", k=35))
        reads.append((prefix + adapter)[: 45 if index % 2 else 44])
    answer = find_anchor(
        reads,
        observe(reads),
        catalogue=[Adapter("core", adapter), Adapter("padded", "A" + adapter)],
    )
    assert answer.status is Status.RESOLVED
    assert answer.value.adapter.name == "core"
    assert answer.value.support >= 0.49
    assert any(
        alternative.value == "padded"
        and alternative.verdict == "contradicted"
        and "insert-facing motif" in alternative.reason
        for alternative in answer.alternatives
    )


def test_known_adapter_does_not_suppress_residual_unknown_discovery():
    novel = "TCGTACGGAGTTCAGCATGCACTGA"
    assert all(novel not in adapter.sequence for adapter in observed_catalogue())
    first = simulate(n_reads=3500, seed=12, error_rate=0)
    second = simulate(n_reads=1500, seed=19, error_rate=0, adapter=novel)
    reads = first.reads + second.reads
    answer = find_anchor(reads, observe(reads))
    assert answer.status is Status.AMBIGUOUS
    novel_calls = [
        candidate
        for candidate in answer.value.candidates
        if candidate.source == "de_novo"
        and candidate.adapter.sequence.startswith(novel)
    ]
    assert len(novel_calls) == 1
    call = novel_calls[0]
    assert len(call.insert_ends) == len(reads)
    assert call.insert_ends[:3500] == (None,) * 3500
    assert call.insert_ends[3500:] == tuple(second.anchors)
    assert len([c for c in answer.value.candidates if c.source == "de_novo"]) <= 4


def test_denovo_extension_budget_cannot_create_an_internal_adapter_boundary():
    adapter = (
        "TCGTACGGAGTTCAGCATGCACTGAGATCAGTCATCTCGTATGCCGTCTTCTGCTTG" "ACGTACGTACGTACGT"
    )
    reads = ["CGTC" * 6 + base + adapter for base in "ACGT"]
    config = InferenceConfig()
    assert _extend(adapter[40:52], [(r, 65) for r in reads], config) is None
    assert _extend(adapter[:12], [(r, 25) for r in reads], config) == adapter[:34]


def test_repeated_biological_decoy_does_not_become_an_adapter():
    reads = ["ACGT" * 12] * 300
    answer = find_anchor(
        reads, observe(reads), catalogue=[Adapter("absent", "TGCACTAGTCGATCAGTACG")]
    )
    assert answer.value is None
