"""Step 2: locate the 3' anchor in each read (spec §5.2, Q1).

An adapter is accepted wherever it lies in the read, provided the read agrees
with it over the whole overlap: the full adapter when the read extends past
it, or the adapter's prefix up to the read end. A short internal resemblance
therefore cannot cut an insert, while an adapter in the middle of a long read
is still found. Platform sequence that follows the adapter (P7) is never an
anchor.

A homopolymer run directly before the adapter in most reads is a tail
(tailing-based libraries). The insert-side anchor is then the start of that
run, under the spec §6 convention.
"""

from __future__ import annotations

import statistics
from collections import Counter
from dataclasses import dataclass, replace
from functools import lru_cache
from heapq import nsmallest
from pathlib import Path
from typing import Dict, List, Literal, Optional, Sequence, Tuple

import yaml

from .config import InferenceConfig
from .model import Alternative, Answer, Evidence, Status
from .observe import Observation


@dataclass(frozen=True)
class Adapter:
    name: str
    sequence: str
    role: Literal["insert_3p", "downstream"] = "insert_3p"


CATALOGUE: Tuple[Adapter, ...] = (
    Adapter("truseq_3p", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
    Adapter("truseq_small_rna_3p", "TGGAATTCTCGGGTGCCAAGG"),
    Adapter("ingolia_linker_3p", "CTGTAGGCACCATCAAT"),
    Adapter("nextera_3p", "CTGTCTCTTATACACATCT"),
)
"""Insert-proximal 3' adapters: the first constant sequence after the insert."""

DOWNSTREAM: Tuple[Adapter, ...] = (
    Adapter("illumina_p7", "ATCTCGTATGCCGTCTTCTGCTTG", "downstream"),
)
"""Platform sequence that follows the adapter and index. Never an anchor."""


@lru_cache(maxsize=1)
def observed_catalogue() -> Tuple[Adapter, ...]:
    """Load validated observed 3' adapters shipped as architecture YAML.

    Only adapters occurring after an RPF/CDNA region are eligible here. This
    deliberately excludes 5' ligation adapters and ambiguous sequence
    templates; the latter need a protocol-specific transform rather than an
    exact anchor.
    """
    directory = Path(__file__).resolve().parents[2] / "architectures"
    loaded: List[Adapter] = []
    seen = {adapter.sequence for adapter in CATALOGUE}
    for path in sorted((*directory.glob("*.yaml"), *directory.glob("*.yml"))):
        try:
            data = yaml.safe_load(path.read_text()) or {}
        except (OSError, yaml.YAMLError):
            continue
        # This file is a broad diagnostic list, not one observed library
        # architecture. Treating every entry as a competing anchor creates
        # false mixed-library calls when a longer adapter contains one of its
        # short motifs.
        if data.get("assay_id") == "comprehensive_adapter_check":
            continue
        after_rpf = False
        for region in data.get("sequence_spec", ()):
            if not isinstance(region, dict):
                continue
            region_type = str(region.get("region_type", "")).lower()
            region_id = str(region.get("region_id", "")).lower()
            if "rpf" in region_type or "rpf" in region_id or "cdna" in region_type:
                after_rpf = True
                continue
            if not after_rpf or "adapter" not in f"{region_type} {region_id}":
                continue
            sequences = []
            if region.get("sequence"):
                sequences.append(region["sequence"])
            sequences.extend(region.get("sequences", ()) or ())
            for raw in sequences:
                sequence = str(raw).upper().replace("U", "T")
                if not sequence or "N" in sequence or set(sequence) - set("ACGT"):
                    continue
                if _low_complexity(sequence):
                    continue
                if sequence in seen or any(
                    _related(sequence, downstream.sequence) for downstream in DOWNSTREAM
                ):
                    continue
                seen.add(sequence)
                loaded.append(
                    Adapter(
                        f"observed:{data.get('assay_id', path.stem)}:{region_id}",
                        sequence,
                    )
                )
    return tuple(CATALOGUE) + tuple(loaded)


@dataclass(frozen=True)
class Hit:
    start: int
    overlap: int
    mismatches: int
    full: bool


@dataclass(frozen=True)
class ShortAdapterProbe:
    """Audit-only evidence for an exact adapter prefix at the read end."""

    adapter: Adapter
    overlap: int
    support: float
    mismatches: int
    competing: Tuple[Tuple[str, int, float], ...] = ()


def probe_short_end(
    reads: Sequence[str],
    config: Optional[InferenceConfig] = None,
    catalogue: Optional[Sequence[Adapter]] = None,
) -> Tuple[ShortAdapterProbe, ...]:
    """Record 5--9 nt end-anchored adapter candidates without resolving Q1.

    The normal ``locate`` path intentionally keeps its 10 nt threshold.  This
    probe is used by recovery reports only and requires an exact prefix at the
    3' read end, so an internal biological motif cannot become a boundary.
    """
    config = config or InferenceConfig()
    catalogue = catalogue or observed_catalogue()
    if not reads:
        return ()
    candidates = []
    for adapter in catalogue:
        best = None
        for overlap in range(
            config.short_adapter_max_overlap, config.short_adapter_min_overlap - 1, -1
        ):
            if (
                sum(read.endswith(adapter.sequence[:overlap]) for read in reads)
                / len(reads)
                >= config.short_adapter_min_support
            ):
                support = sum(
                    read.endswith(adapter.sequence[:overlap]) for read in reads
                ) / len(reads)
                best = ShortAdapterProbe(adapter, overlap, support, 0)
                break
        if best is not None:
            candidates.append(best)
    return tuple(
        sorted(
            candidates,
            key=lambda item: (
                -item.support,
                -item.overlap,
                item.adapter.name.startswith("observed:"),
                item.adapter.name,
            ),
        )
    )


@dataclass(frozen=True)
class AnchorCall:
    """The value of Q1."""

    adapter: Adapter
    source: Literal["catalogue", "de_novo"]
    support: float
    """Fraction of sampled reads with the adapter located after ``min_insert``."""
    dimer_fraction: float
    full_fraction: float
    """Of located reads, the fraction containing the whole adapter."""
    start_mode: int
    start_range: Tuple[int, int]
    """5th-95th percentile adapter start among located reads."""
    tail_base: Optional[str]
    tail_fraction: float
    downstream_consistency: Optional[float]
    """Of reads long enough to show it, the fraction where P7 follows the
    adapter within an index length. None when too few reads extend that far."""
    adapter_starts: Tuple[Optional[int], ...]
    insert_ends: Tuple[Optional[int], ...]
    """Per read: the insert-side anchor (tail start when there is a tail,
    otherwise the adapter start); None for unlocated reads and dimers."""
    candidates: Tuple["AnchorCall", ...] = ()
    """Supported leaf calls, with coordinates in the original sample order."""
    conflicting_reads: Tuple[int, ...] = ()
    """Sample indices where supported candidates imply different insert ends."""


@lru_cache(maxsize=1024)
def _locator_probes(
    adapter: str, minimum: int, maximum: int, mismatch_rate: float
) -> Tuple[Tuple[int, str], ...]:
    """Exact seeds sufficient to find every permitted substitution match.

    For each mismatch budget, partition its shortest permitted overlap into
    budget + 1 disjoint pieces. At least one piece must match exactly. The
    same pieces cover longer overlaps until the mismatch budget increases.
    """
    probes = set()
    previous = -1
    for overlap in range(minimum, maximum + 1):
        budget = int(mismatch_rate * overlap / 10)
        if budget == previous:
            continue
        previous = budget
        pieces = budget + 1
        if pieces > overlap:
            # An all-mismatch overlap has no guaranteed exact seed.
            return ()
        for part in range(pieces):
            start = part * overlap // pieces
            end = (part + 1) * overlap // pieces
            probes.add((start, adapter[start:end]))
    return tuple(sorted(probes))


def locate(read: str, adapter: str, config: InferenceConfig) -> Optional[Hit]:
    """The leftmost acceptable match of ``adapter`` in ``read``."""
    n, length = len(read), len(adapter)
    maximum = min(n, length)
    if maximum < config.min_partial_overlap:
        return None
    starts: set[int] = set()
    probes = _locator_probes(
        adapter,
        config.min_partial_overlap,
        maximum,
        config.max_mismatch_per_10nt,
    )
    if not probes:
        starts.update(range(n - config.min_partial_overlap + 1))
    for offset, probe in probes:
        i = read.find(probe)
        while i != -1:
            if i >= offset and n - (i - offset) >= config.min_partial_overlap:
                starts.add(i - offset)
            i = read.find(probe, i + 1)
    for start in sorted(starts):
        overlap = min(length, n - start)
        if overlap < config.min_partial_overlap:
            continue
        mismatches = 0
        for base, expected in zip(read[start : start + overlap], adapter):
            mismatches += base != expected
            if mismatches * 10 > config.max_mismatch_per_10nt * overlap:
                break
        if mismatches * 10 <= config.max_mismatch_per_10nt * overlap:
            return Hit(start, overlap, mismatches, overlap == length)
    return None


def _shadowed_adapter(
    candidate: Tuple[Adapter, Literal["catalogue", "de_novo"], List[Optional[Hit]]],
    dominant: Tuple[Adapter, Literal["catalogue", "de_novo"], List[Optional[Hit]]],
    config: InferenceConfig,
    reads: Sequence[str],
) -> bool:
    """A shorter motif is not an independent boundary hypothesis by itself.

    Require the dominant adapter to explain the overwhelming matching population, with
    compatible overlapping sequence in the overwhelming majority. Occasional
    earlier biological lookalikes of a short motif are not independent library
    evidence. A candidate extending outside the dominant adapter remains
    independent unless its overall mismatch rate is worse or its extension
    merely absorbs an established homopolymer tail.
    """
    adapter, _, hits = candidate
    longer, _, longer_hits = dominant
    if len(longer.sequence) <= len(adapter.sequence):
        return False
    matched = [
        (hit, dominant_hit)
        for hit, dominant_hit in zip(hits, longer_hits)
        if hit is not None and hit.start >= config.min_insert
    ]
    if not matched:
        return False
    covered = [
        (hit, dominant_hit)
        for hit, dominant_hit in matched
        if dominant_hit is not None and dominant_hit.start >= config.min_insert
    ]
    if len(covered) / len(matched) < config.fixed_base_fraction:
        return False
    contained = True
    compatible = 0
    candidate_errors = dominant_errors = candidate_bases = dominant_bases = 0
    for hit, dominant_hit in covered:
        assert hit is not None and dominant_hit is not None
        left = max(hit.start, dominant_hit.start)
        right = min(
            hit.start + len(adapter.sequence),
            dominant_hit.start + len(longer.sequence),
        )
        if right - left < config.min_partial_overlap:
            continue
        if (
            adapter.sequence[left - hit.start : right - hit.start]
            != longer.sequence[left - dominant_hit.start : right - dominant_hit.start]
        ):
            continue
        compatible += 1
        contained &= hit.start >= dominant_hit.start and hit.start + len(
            adapter.sequence
        ) <= dominant_hit.start + len(longer.sequence)
        candidate_errors += hit.mismatches
        dominant_errors += dominant_hit.mismatches
        candidate_bases += hit.overlap
        dominant_bases += dominant_hit.overlap
    if compatible / len(matched) < config.fixed_base_fraction:
        return False
    # A shorter alias can absorb the last base(s) of an established tail.
    # Use the longer downstream motif as the adapter boundary: otherwise
    # moving the boundary changes the error budget of tail-run detection.
    tail_padding = False
    for offset in range(1, len(adapter.sequence) - config.min_partial_overlap + 1):
        prefix = adapter.sequence[:offset]
        if len(set(prefix)) != 1 or not longer.sequence.startswith(
            adapter.sequence[offset:]
        ):
            continue
        located = [
            (read, hit)
            for read, hit in zip(reads, longer_hits)
            if hit is not None and hit.start >= config.min_insert
        ]
        tail_padding = (
            bool(located)
            and sum(
                _run_before(read, hit.start, prefix[0]) >= config.tail_min_run
                for read, hit in located
            )
            / len(located)
            >= config.tail_min_fraction
        )
        if tail_padding:
            break
    return (
        contained
        or tail_padding
        or (candidate_errors * dominant_bases > dominant_errors * candidate_bases)
    )


def _anchor_edge_agreement(
    reads: Sequence[str],
    adapter: Adapter,
    hits: Sequence[Optional[Hit]],
    config: InferenceConfig,
) -> float:
    """Measure base agreement in the insert-facing motif across the library.

    Per-read mismatches are permitted, but must not manufacture support for
    a padded adapter by consuming random pre-adapter bases.
    """
    prefix = adapter.sequence[: min(5, len(adapter.sequence))]
    observed = matching = 0
    for read, hit in zip(reads, hits):
        if hit is not None and hit.start >= config.min_insert:
            for base, expected in zip(
                read[hit.start : hit.start + len(prefix)], prefix
            ):
                observed += 1
                matching += base == expected
    return matching / observed if observed else 0.0


def find_anchor(
    reads: Sequence[str],
    observation: Observation,
    config: Optional[InferenceConfig] = None,
    catalogue: Optional[Sequence[Adapter]] = None,
) -> Answer:
    """Answer Q1: which adapter anchors the reads, and where, per read."""
    config = config or InferenceConfig()
    catalogue = tuple(catalogue or observed_catalogue())
    total = len(reads)
    scans: List[Tuple[Adapter, Literal["catalogue", "de_novo"], List[Optional[Hit]]]]
    scans = [(a, "catalogue", _scan(reads, a.sequence, config)) for a in catalogue]
    edge_agreements = {
        adapter.sequence: _anchor_edge_agreement(reads, adapter, hits, config)
        for adapter, _, hits in scans
    }
    weak_edges = [
        Alternative(
            adapter.name,
            "contradicted",
            f"only {edge_agreements[adapter.sequence]:.1%} base agreement in "
            f"the insert-facing motif (need {config.fixed_base_fraction:.0%}); "
            "per-read mismatches do not establish a constant adapter edge",
        )
        for adapter, _, hits in scans
        if _support(hits, config) >= config.min_anchor_support
        and edge_agreements[adapter.sequence] < config.fixed_base_fraction
    ]
    scans = [
        scan
        for scan in scans
        if edge_agreements[scan[0].sequence] >= config.fixed_base_fraction
    ]
    strong_known = [
        hits
        for _, _, hits in scans
        if _support(hits, config) >= config.min_anchor_support
    ]
    unexplained = [
        read
        for index, read in enumerate(reads)
        if not any(
            (hit := hits[index]) is not None and hit.start >= config.min_insert
            for hits in strong_known
        )
    ]
    # Discovery is bounded, including when a known adapter already explains
    # most reads. Validate each discovered sequence on the full source sample
    # before retaining it; library-wide support remains visible separately.
    supported_denovo = set()
    seen = {adapter.sequence for adapter, _, _ in scans}
    if len(unexplained) >= config.denovo_min_support * total:
        for number in range(4):
            if not unexplained:
                break
            found = discover(unexplained, config)
            if found is None:
                break
            source_hits = _scan(unexplained, found.sequence, config)
            if _support(source_hits, config) < config.min_anchor_support:
                break
            if found.sequence not in seen:
                found = replace(found, name=f"de_novo:{number + 1}")
                hits = _scan(reads, found.sequence, config)
                minimum = (
                    config.denovo_min_support
                    if strong_known
                    else config.min_anchor_support
                )
                if (
                    _support(hits, config) >= minimum
                    and _anchor_edge_agreement(reads, found, hits, config)
                    >= config.fixed_base_fraction
                ):
                    scans.append((found, "de_novo", hits))
                    supported_denovo.add(found.sequence)
                    seen.add(found.sequence)
            unexplained = [
                read
                for read, hit in zip(unexplained, source_hits)
                if hit is None or hit.start < config.min_insert
            ]
    scans.sort(
        key=lambda scan: (
            _support(scan[2], config),
            _full_support(scan[2], config),
            len(scan[0].sequence),
        ),
        reverse=True,
    )
    shadowed = []
    support_by_sequence = {
        adapter.sequence: _support(hits, config) for adapter, _, hits in scans
    }
    retained: List[
        Tuple[Adapter, Literal["catalogue", "de_novo"], List[Optional[Hit]]]
    ] = []
    for scan in scans:
        if any(
            _shadowed_adapter(scan, dominant, config, reads)
            for dominant in scans
            if dominant is not scan
            and (
                support_by_sequence[dominant[0].sequence] >= config.min_anchor_support
                or dominant[0].sequence in supported_denovo
            )
        ):
            shadowed.append(scan[0].name)
        else:
            retained.append(scan)
    scans = retained

    downstream_alternatives = tuple(
        Alternative(
            element.name,
            "contradicted",
            f"{element.name} ({element.sequence[:12]}...) is platform sequence "
            "after the adapter and index; never an anchor (located in "
            f"{_support(_scan(reads, element.sequence, config), config):.1%} "
            "of reads)",
        )
        for element in DOWNSTREAM
    )
    observation_evidence = Evidence(
        "profile",
        "input_state",
        observation.input_state,
        observation.reads,
        note=f"modal length {observation.modal_length} nt "
        f"({observation.modal_fraction:.0%} of reads)",
    )
    short_candidates = probe_short_end(reads, config)

    best_adapter, best_source, best_hits = scans[0] if scans else (None, None, [])
    best_support = _support(best_hits, config)
    other_alternatives = tuple(
        Alternative(
            adapter.name,
            "contradicted",
            f"located in only {_support(hits, config):.1%} of reads "
            f"(need {config.min_anchor_support:.0%})",
        )
        for adapter, _, hits in scans[1:]
        if _support(hits, config) < config.min_anchor_support
        and adapter.sequence not in supported_denovo
    )

    if best_adapter is None or best_support < config.min_anchor_support:
        reads_too_short = (
            observation.modal_length
            < config.typical_footprint + config.min_partial_overlap
        )
        if observation.input_state == "trimmed":
            status = Status.NOT_OBSERVABLE
            reason = "the reads are already trimmed, so no adapter remains"
        elif reads_too_short:
            status = Status.NOT_OBSERVABLE
            reason = (
                f"reads ({observation.modal_length} nt) end before the adapter "
                "would start in most molecules"
            )
        else:
            status = Status.UNDERPOWERED
            reason = (
                "no known or de novo adapter reaches "
                f"{config.min_anchor_support:.0%} support"
            )
        support_text = (
            f"best candidate {best_adapter.name} in {best_support:.1%} of reads"
            if best_adapter is not None
            else "no candidate"
        )
        return Answer(
            "Q1",
            None,
            status,
            (
                observation_evidence,
                Evidence("anchor", "best_support", round(best_support, 4), total),
            ),
            other_alternatives
            + tuple(weak_edges)
            + tuple(
                Alternative(
                    f"{item.adapter.name}:{item.overlap}nt",
                    "untested",
                    f"short exact 3' prefix in {item.support:.1%} of reads; audit evidence only",
                )
                for item in short_candidates
            )
            + downstream_alternatives,
            f"No 3' anchor: {reason} ({support_text}).",
        )

    supported = [
        (adapter, source, hits)
        for adapter, source, hits in scans
        if _support(hits, config) >= config.min_anchor_support
        or adapter.sequence in supported_denovo
    ]
    assert best_source is not None
    call = _anchor_call(reads, best_adapter, best_source, best_hits, config)
    candidates = tuple(
        _anchor_call(reads, adapter, source, hits, config)
        for adapter, source, hits in supported
    )
    conflicts = tuple(
        index
        for index in range(total)
        if len(
            {
                candidate.insert_ends[index]
                for candidate in candidates
                if candidate.insert_ends[index] is not None
            }
        )
        > 1
    )
    call = replace(call, candidates=candidates, conflicting_reads=conflicts)
    evidence = [observation_evidence, *_anchor_evidence(call, best_hits, config)]
    if shadowed:
        evidence.append(
            Evidence(
                "anchor",
                "shadowed_adapter_aliases",
                shadowed,
                total,
                note="longer compatible evidence explains at least "
                f"{config.fixed_base_fraction:.0%} of each alias matching-read population",
            )
        )
    evidence.extend(
        Evidence(
            "anchor_audit",
            "short_end_adapter_candidate",
            (item.adapter.name, item.overlap, round(item.support, 4)),
            len(reads),
            note="candidate only; not used to resolve ordinary Q1",
        )
        for item in short_candidates
    )
    alternatives = list(
        other_alternatives + tuple(weak_edges) + downstream_alternatives
    )
    competing = [
        candidate
        for candidate in candidates
        if candidate.adapter.sequence != call.adapter.sequence
    ]
    for candidate in competing:
        alternatives.append(
            Alternative(
                candidate.adapter.name,
                "weakly_compatible",
                f"also located in {candidate.support:.1%} of reads; "
                + (
                    "the same per-read insert boundaries"
                    if candidate.insert_ends == call.insert_ends
                    else "a distinct boundary or matching-read population"
                ),
            )
        )
    evidence.append(
        Evidence(
            "anchor",
            "conflicting_boundary_reads",
            len(conflicts),
            total,
            note="candidate identities alone do not establish boundary disagreement",
        )
    )
    if any(candidate.insert_ends != call.insert_ends for candidate in competing):
        status = Status.AMBIGUOUS
    elif call.tail_base is not None:
        status = Status.INTERVAL
    else:
        status = Status.RESOLVED
    return Answer(
        "Q1", call, status, tuple(evidence), tuple(alternatives), _explain(call)
    )


def search_window(
    call: Optional[AnchorCall], observation: Observation, config: InferenceConfig
) -> int:
    """Spec §2 rule 3: how far to look for technical sequence.

    The insert-side anchor mode minus a typical footprint estimates the total
    technical length. This sizes the window only; it never places a boundary.
    """
    if call is None:
        reach = observation.modal_length
    else:
        ends = [end for end in call.insert_ends if end is not None]
        reach = Counter(ends).most_common(1)[0][0] if ends else observation.modal_length
    technical = max(0, reach - config.typical_footprint)
    return min(config.max_window, max(config.window, technical + 4))


def discover(reads: Sequence[str], config: InferenceConfig) -> Optional[Adapter]:
    """De novo adapter discovery.

    An adapter is a constant element at a variable position, preceded by
    diverse sequence (many different inserts) and followed by consistent
    sequence. A biological fragment fails the first test: its upstream bases
    are the same molecule, so extension runs back to the read start.
    """
    sample = list(reads[: config.denovo_sample])
    k = config.denovo_k
    counts: Counter[str] = Counter()
    for read in sample:
        counts.update({read[p : p + k] for p in range(len(read) - k + 1)})
    minimum = config.denovo_min_support * len(sample)
    candidates = [
        kmer
        for kmer, count in nsmallest(
            50, counts.items(), key=lambda item: (-item[1], item[0])
        )
        if count >= minimum
        and not _low_complexity(kmer)
        and not any(_related(kmer, element.sequence) for element in DOWNSTREAM)
    ]
    for kmer in candidates:
        occurrences = [(read, read.find(kmer)) for read in sample if kmer in read]
        positions = [p for _, p in occurrences]
        if len(positions) < 2 or statistics.pstdev(positions) < (
            config.denovo_min_position_sd
        ):
            continue
        element = _extend(kmer, occurrences, config)
        if element is not None:
            return Adapter("de_novo", element)
    return None


def _extend(
    kmer: str, occurrences: Sequence[Tuple[str, int]], config: InferenceConfig
) -> Optional[str]:
    sequence = kmer
    left = 0
    while True:
        bases = Counter(
            read[p - left - 1] for read, p in occurrences if p - left - 1 >= 0
        )
        covered = sum(bases.values())
        if covered < 0.5 * len(occurrences):
            return None  # runs back to the read start: a 5' element or biology
        base, count = bases.most_common(1)[0]
        if count / covered < config.denovo_extend_dominance:
            break  # diverse upstream: this is where the adapter starts
        if sequence[:2] == base * 2:
            break  # a growing homopolymer is a tail, not the adapter
        if len(sequence) >= config.denovo_max_length:
            # Exhausting the extension budget does not establish an edge.
            # Try another seed nearer the insert-facing boundary instead of
            # reporting an arbitrary window inside the adapter/construct.
            return None
        sequence = base + sequence
        left += 1
    right = 0
    while len(sequence) < config.denovo_max_length:
        bases = Counter(
            read[p + len(kmer) + right]
            for read, p in occurrences
            if p + len(kmer) + right < len(read)
        )
        covered = sum(bases.values())
        if covered < 0.5 * len(occurrences):
            break
        base, count = bases.most_common(1)[0]
        if count / covered < config.denovo_extend_dominance:
            break
        sequence = sequence + base
        right += 1
    return sequence


def _scan(
    reads: Sequence[str], adapter: str, config: InferenceConfig
) -> List[Optional[Hit]]:
    return [locate(read, adapter, config) for read in reads]


def _support(hits: Sequence[Optional[Hit]], config: InferenceConfig) -> float:
    if not hits:
        return 0.0
    located = sum(
        1 for hit in hits if hit is not None and hit.start >= config.min_insert
    )
    return located / len(hits)


def _full_support(hits: Sequence[Optional[Hit]], config: InferenceConfig) -> float:
    """Fraction of reads with a full, non-dimer adapter match.

    This tie-breaker matters for nested catalogue entries: a shorter known
    adapter may be a suffix of a longer observed construct and otherwise win
    solely because it appears earlier in the catalogue.
    """
    if not hits:
        return 0.0
    return sum(
        1
        for hit in hits
        if hit is not None and hit.full and hit.start >= config.min_insert
    ) / len(hits)


def _related(a: str, b: str, k: int = 10) -> bool:
    """Do two sequences share a k-mer (nested catalogue variants, or P7)?"""
    kmers = {a[i : i + k] for i in range(len(a) - k + 1)}
    return any(b[i : i + k] in kmers for i in range(len(b) - k + 1))


def _low_complexity(kmer: str) -> bool:
    if max(Counter(kmer).values()) / len(kmer) > 0.5:
        return True
    run = 1
    for previous, current in zip(kmer, kmer[1:]):
        run = run + 1 if current == previous else 1
        if run >= 5:
            return True
    return False


def _run_before(read: str, end: int, base: str) -> int:
    """Length of the ``base`` run ending at ``end``, read backwards.

    An isolated mismatch is stepped over when the run resumes for at least
    three bases beyond it (a sequencing error inside a tail). The first one is
    always allowed; further ones at most one per ten bases. The run always
    starts on a ``base``.
    """
    run = 0
    mismatches = 0
    i = end - 1
    while i >= 0:
        if read[i] == base:
            run = end - i
        elif (
            i >= 3
            and read[i - 3 : i] == base * 3
            and (mismatches == 0 or (mismatches + 1) * 10 <= end - i)
        ):
            mismatches += 1
        else:
            break
        i -= 1
    return run


def _anchor_call(
    reads: Sequence[str],
    adapter: Adapter,
    source: Literal["catalogue", "de_novo"],
    hits: Sequence[Optional[Hit]],
    config: InferenceConfig,
) -> AnchorCall:
    total = len(reads)
    starts: List[Optional[int]] = [
        hit.start if hit is not None and hit.start >= config.min_insert else None
        for hit in hits
    ]
    located = [s for s in starts if s is not None]
    dimers = sum(1 for hit in hits if hit is not None and hit.start < config.min_insert)
    full = sum(
        1
        for hit in hits
        if hit is not None and hit.start >= config.min_insert and hit.full
    )
    ordered = sorted(located)

    tail_base: Optional[str] = None
    tail_fraction = 0.0
    run_fractions: Dict[str, float] = {}
    for base in "ACGT":
        long_runs = sum(
            1
            for read, start in zip(reads, starts)
            if start is not None
            and _run_before(read, start, base) >= config.tail_min_run
        )
        run_fractions[base] = long_runs / len(located) if located else 0.0
    best_base = max(run_fractions, key=lambda base: run_fractions[base])
    if run_fractions[best_base] >= config.tail_min_fraction:
        tail_base, tail_fraction = best_base, run_fractions[best_base]
    insert_ends: List[Optional[int]] = [
        (
            None
            if start is None
            else start - (_run_before(read, start, tail_base) if tail_base else 0)
        )
        for read, start in zip(reads, starts)
    ]

    return AnchorCall(
        adapter=adapter,
        source=source,
        support=len(located) / total,
        dimer_fraction=dimers / total,
        full_fraction=full / len(located) if located else 0.0,
        start_mode=Counter(located).most_common(1)[0][0],
        start_range=(
            ordered[int(0.05 * (len(ordered) - 1))],
            ordered[int(0.95 * (len(ordered) - 1))],
        ),
        tail_base=tail_base,
        tail_fraction=tail_fraction,
        downstream_consistency=_downstream_consistency(reads, hits, adapter, config),
        adapter_starts=tuple(starts),
        insert_ends=tuple(insert_ends),
    )


def _downstream_consistency(
    reads: Sequence[str],
    hits: Sequence[Optional[Hit]],
    adapter: Adapter,
    config: InferenceConfig,
) -> Optional[float]:
    probe = DOWNSTREAM[0].sequence[: config.anchor_seed]
    reach = config.max_index_length + config.anchor_seed
    eligible = consistent = 0
    for read, hit in zip(reads, hits):
        if hit is None or not hit.full or hit.start < config.min_insert:
            continue
        after = read[hit.start + len(adapter.sequence) :]
        if len(after) < reach:
            continue
        eligible += 1
        if probe in after[:reach]:
            consistent += 1
    if eligible < config.min_scored_per_position:
        return None
    return consistent / eligible


def _anchor_evidence(
    call: AnchorCall, hits: Sequence[Optional[Hit]], config: InferenceConfig
) -> List[Evidence]:
    located = [h for h in hits if h is not None and h.start >= config.min_insert]
    mismatch_rate = (
        sum(h.mismatches for h in located) / sum(h.overlap for h in located)
        if located
        else 0.0
    )
    evidence = [
        Evidence(
            "anchor",
            "support",
            round(call.support, 4),
            len(hits),
            note=f"{call.adapter.name} ({call.source}): {call.adapter.sequence}",
        ),
        Evidence(
            "anchor",
            "start_distribution",
            (call.start_mode, call.start_range),
            len(located),
            note="mode and 5-95% range of the adapter start",
        ),
        Evidence(
            "anchor",
            "full_adapter_fraction",
            round(call.full_fraction, 4),
            len(located),
        ),
        Evidence("anchor", "dimer_fraction", round(call.dimer_fraction, 4), len(hits)),
        Evidence(
            "anchor",
            "mismatch_rate",
            round(mismatch_rate, 4),
            len(located),
            note="mismatches per adapter base over the matched overlap",
        ),
    ]
    if call.downstream_consistency is not None:
        evidence.append(
            Evidence(
                "anchor",
                "downstream_p7_consistency",
                round(call.downstream_consistency, 4),
                len(located),
                note="reads where P7 follows the adapter within an index length",
            )
        )
    if call.tail_base is not None:
        runs = [
            start - end
            for start, end in zip(call.adapter_starts, call.insert_ends)
            if start is not None and end is not None
        ]
        evidence.append(
            Evidence(
                "anchor",
                "tail",
                (call.tail_base, round(call.tail_fraction, 4), statistics.median(runs)),
                len(runs),
                note="tail base, fraction of anchored reads with a run of "
                f">= {config.tail_min_run}, median run length; insert end is "
                "placed at the first base of the run (spec §6)",
            )
        )
    return evidence


def _explain(call: AnchorCall) -> str:
    parts = [
        f"{call.adapter.name} ({call.source}) located in {call.support:.0%} of "
        f"reads, starting at position {call.start_mode + 1} "
        f"(5-95%: {call.start_range[0] + 1}-{call.start_range[1] + 1})",
        f"{call.full_fraction:.0%} of those contain the whole adapter",
    ]
    if call.downstream_consistency is not None:
        parts.append(
            f"P7 follows it in {call.downstream_consistency:.0%} of reads long "
            "enough to show it"
        )
    if call.dimer_fraction:
        parts.append(f"{call.dimer_fraction:.1%} of reads are adapter dimers")
    if call.tail_base is not None:
        parts.append(
            f"a poly({call.tail_base}) tail precedes the adapter in "
            f"{call.tail_fraction:.0%} of anchored reads; the insert end is "
            "placed at the first base of the run (interval by convention)"
        )
    return "; ".join(parts) + "."
