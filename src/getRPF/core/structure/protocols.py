"""Complete read-layout candidates, kept separate from biological identity.

A catalogue entry is a hypothesis, not a label-to-trim lookup. Observable
motifs nominate candidates; agreement of their insert coordinates earns a
cut. Random-block lengths are never identified by an adapter name alone.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .anchors import Adapter, locate, observed_catalogue
from .config import InferenceConfig
from .model import Status
from .seqspec_io import load_yaml
from .transform import Prepared

_IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}
_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


@dataclass(frozen=True)
class Region:
    kind: str
    low: int
    high: int
    sequences: Tuple[str, ...] = ()

    def patterns(self) -> Tuple[str, ...]:
        if self.sequences:
            return self.sequences
        return tuple("N" * size for size in range(self.low, self.high + 1))


@dataclass(frozen=True)
class Protocol:
    identifier: str
    name: str
    regions: Tuple[Region, ...]
    source: Dict[str, Any]
    explicit: bool = False

    @property
    def insert_at(self) -> int:
        return next(
            i for i, region in enumerate(self.regions) if region.kind == "insert"
        )

    @property
    def constant_bases(self) -> int:
        return sum(
            max(
                (sum(base in "ACGT" for base in seq) for seq in region.sequences),
                default=0,
            )
            for region in self.regions
            if region.kind != "insert"
        )

    def intervals(
        self, read: str, config: InferenceConfig, allow_partial: bool = False
    ) -> List[Tuple[int, int, bool, bool]]:
        """All supported intervals; length policy never selects a boundary."""
        at = self.insert_at
        prefix = self.regions[:at]
        after = self.regions[at + 1 :]
        starts = _edge_spans(read, prefix, config)
        if not starts:
            return []
        anchor_at = next((i for i, r in enumerate(after) if r.kind == "adapter"), None)
        ends: List[Tuple[int, bool]] = []
        if anchor_at is not None:
            adapter = after[anchor_at]
            for sequence in adapter.sequences:
                anchor = _anchor(read, sequence, config)
                if anchor is None:
                    continue
                # Blocks before the adapter run from the insert towards it.
                before = after[:anchor_at]
                for cut in _edge_spans(
                    read[:anchor][::-1],
                    tuple(_reverse_region(r) for r in reversed(before)),
                    config,
                ):
                    ends.append(
                        (anchor - cut, not any(r.kind == "tail" for r in before))
                    )
        elif self.explicit:
            for cut in _edge_spans(
                read[::-1], tuple(_reverse_region(r) for r in reversed(after)), config
            ):
                ends.append((len(read) - cut, True))
        if not ends and allow_partial:
            return [(start, len(read), True, False) for start in starts]
        return sorted(
            set(
                (start, end, True, certain)
                for start in starts
                for end, certain in ends
                if start <= end
            )
        )


def _reverse_region(region: Region) -> Region:
    return Region(
        region.kind, region.low, region.high, tuple(s[::-1] for s in region.sequences)
    )


def _matches(read: str, pattern: str, max_errors: int) -> bool:
    if len(read) != len(pattern):
        return False
    # N in the read is missing evidence, not a match to a constrained motif.
    return (
        sum(base not in _IUPAC[expected] for base, expected in zip(read, pattern))
        <= max_errors
    )


def _edge_spans(
    read: str, regions: Sequence[Region], config: InferenceConfig
) -> List[int]:
    spans = [0]
    for region in regions:
        next_spans: List[int] = []
        for pos in spans:
            if region.kind == "tail":
                base = (region.sequences or ("A",))[0][0]
                run = 0
                while (
                    pos + run < len(read)
                    and read[pos + run] == base
                    and run < region.high
                ):
                    run += 1
                if run >= region.low:
                    next_spans.append(pos + run)
                continue
            for pattern in region.patterns():
                errors = (
                    config.fixed_max_mismatches if any(b != "N" for b in pattern) else 0
                )
                # Tiny fixed motifs require exact evidence; a one-base motif
                # with one permitted mismatch would provide no evidence at all.
                errors = min(errors, max(0, sum(b != "N" for b in pattern) // 10))
                if _matches(read[pos : pos + len(pattern)], pattern, errors):
                    next_spans.append(pos + len(pattern))
        spans = sorted(set(next_spans))
        if not spans:
            break
    return spans


def _anchor(read: str, sequence: str, config: InferenceConfig) -> Optional[int]:
    if set(sequence) <= set("ACGT"):
        hit = locate(read, sequence, config)
        if hit is not None:
            return hit.start
        # Once a layout has independent library support, short exact terminal
        # matches may locate this read. assess() never nominates on these.
        for size in range(
            min(len(sequence), config.min_partial_overlap - 1),
            config.transform_min_overlap - 1,
            -1,
        ):
            if read.endswith(sequence[:size]):
                return len(read) - size
        return None
    for start in range(len(read)):
        size = min(len(sequence), len(read) - start)
        pattern = sequence[:size]
        known = sum(base != "N" for base in pattern)
        if known < config.min_partial_overlap:
            continue
        errors = int(config.max_mismatch_per_10nt * known / 10)
        if _matches(read[start : start + size], pattern, errors):
            return start
    return None


@dataclass
class ProtocolSelection:
    protocols: Tuple[Protocol, ...]
    config: InferenceConfig
    evidence: List[Dict[str, Any]]
    explicit: bool = False
    endpoint_support: Optional[Dict[str, Tuple[bool, bool]]] = None

    def prepare(self, read: str, quality: str) -> Optional[Prepared]:
        matches = []
        uncertain_3p = False
        for protocol in self.protocols:
            supported = (self.endpoint_support or {}).get(
                protocol.identifier, (self.explicit, True)
            )
            for start, end, certain5, certain3 in protocol.intervals(
                read, self.config, allow_partial=self.explicit
            ):
                uncertain_3p |= (
                    bool(protocol.source.get("uncertain_3p")) and not supported[1]
                )
                # An adapter identifies its own start, not the length of an
                # adjacent unobserved random block. Preserve those bases until
                # an independent junction call or explicit layout supports it.
                if not supported[0]:
                    start, certain5 = 0, False
                if not supported[1]:
                    after = protocol.regions[protocol.insert_at + 1 :]
                    anchors = [
                        pos
                        for region in after
                        if region.kind == "adapter"
                        for seq in region.sequences
                        if (pos := _anchor(read, seq, self.config)) is not None
                    ]
                    end, certain3 = (max(anchors) if anchors else len(read)), False
                matches.append((start, end, certain5, certain3))
        if not matches:
            return None
        starts = {match[0] for match in matches}
        ends = {match[1] for match in matches}
        # Retain the union of plausible inserts. Intersection would delete
        # bases which one supported hypothesis considers biological.
        start, end = min(starts), max(ends)
        status5 = (
            "protocol"
            if len(starts) == 1 and all(m[2] for m in matches)
            else "unresolved"
        )
        status3 = (
            "protocol"
            if len(ends) == 1 and all(m[3] for m in matches) and not uncertain_3p
            else "unresolved"
        )
        if end <= start:
            return Prepared(
                "", "", start, len(read) - end, status5, status3, "adapter_dimer"
            )
        return Prepared(
            read[start:end],
            quality[start:end],
            start,
            len(read) - end,
            status5,
            status3,
        )

    def to_dict(self) -> Dict[str, Any]:
        return {
            "selected": [p.identifier for p in self.protocols],
            "explicit": self.explicit,
            "endpoint_support": {
                identifier: {"5p": ends[0], "3p": ends[1]}
                for identifier, ends in sorted((self.endpoint_support or {}).items())
            },
            "candidates": self.evidence,
        }


@dataclass
class ProtocolLibrary:
    protocols: Tuple[Protocol, ...]
    unavailable: Tuple[Dict[str, Any], ...] = ()

    def degenerate_prefixes(
        self, adapter: str, tail: Optional[str]
    ) -> Tuple[Tuple[str, str], ...]:
        """Source-backed restricted alphabets, conditional on independent anchors."""
        patterns = []
        for protocol in self.protocols:
            if not protocol.source.get("source_url") or protocol.source.get(
                "evidence_tier"
            ) not in ("published", "vendor"):
                continue
            before = protocol.regions[: protocol.insert_at]
            after = protocol.regions[protocol.insert_at + 1 :]
            if not before or any(
                r.kind not in ("random", "fixed")
                or r.low != r.high
                or len(r.patterns()) != 1
                for r in before
            ):
                continue
            pattern = "".join(r.patterns()[0] for r in before)
            # Pure N blocks supply no independent positional signature.
            if not any(base not in "ACGTN" for base in pattern):
                continue
            if not any(r.kind == "adapter" and adapter in r.sequences for r in after):
                continue
            tails = [r for r in after if r.kind == "tail"]
            if tails and not any(tail in r.sequences for r in tails):
                continue
            patterns.append((pattern, str(protocol.source["source_url"])))
        return tuple(patterns)

    def adapter_catalogue(self) -> Tuple[Adapter, ...]:
        """Exact insert-facing motifs for reference-free anchor inference.

        A whole layout may include downstream platform adapters and 5′
        ligation motifs; neither can substitute for the insert's 3′ anchor.
        Ambiguous motifs remain constraints in the full-layout engine rather
        than becoming falsely exact strings in the ordinary locator.
        """
        catalogue = list(observed_catalogue())
        seen = {adapter.sequence for adapter in catalogue}
        for protocol in self.protocols:
            adapter = next(
                (
                    r
                    for r in protocol.regions[protocol.insert_at + 1 :]
                    if r.kind == "adapter"
                ),
                None,
            )
            if adapter is None:
                continue
            for index, sequence in enumerate(adapter.sequences):
                if not sequence or set(sequence) - set("ACGT") or sequence in seen:
                    continue
                catalogue.append(
                    Adapter(f"protocol:{protocol.identifier}:{index}", sequence)
                )
                seen.add(sequence)
        return tuple(catalogue)

    def assess(
        self,
        reads: Sequence[str],
        config: Optional[InferenceConfig] = None,
        inferred: Any = None,
    ) -> ProtocolSelection:
        config = config or InferenceConfig()
        selected: List[Protocol] = []
        evidence: List[Dict[str, Any]] = list(self.unavailable)
        endpoint_support: Dict[str, Tuple[bool, bool]] = {}
        # Catalogue assessment is bounded independently of inference depth.
        sample = reads[: min(config.denovo_sample, len(reads))]
        for protocol in self.protocols:
            if protocol.source.get("inference_prefix_only") and not protocol.explicit:
                evidence.append(
                    {
                        "id": protocol.identifier,
                        "source": protocol.source,
                        "selected": False,
                        "reason": "source constrains prefix inference; downstream "
                        "boundaries require independent sequence evidence",
                    }
                )
                continue
            hit_count = long_hit_count = 0
            corroborated = True
            supported_ends = [protocol.explicit, protocol.explicit]
            endpoint_evidence: Dict[str, List[str]] = {"5p": [], "3p": []}
            if protocol.explicit:
                endpoint_evidence["5p"].append("explicit_supplied_architecture")
                endpoint_evidence["3p"].append("explicit_supplied_architecture")
            at = protocol.insert_at
            before = protocol.regions[:at]
            after = protocol.regions[at + 1 :]
            anchor = next(
                (i for i, r in enumerate(after) if r.kind == "adapter"), len(after)
            )
            # Locating a constant adapter directly establishes its boundary
            # when no unobserved blocks intervene on the insert-facing side.
            direct_adapter = anchor < len(after) and all(
                region.high == 0 for region in after[:anchor]
            )
            supported_ends[1] |= direct_adapter
            if direct_adapter:
                endpoint_evidence["3p"].append("adapter_at_insert_edge")
            prefix_information = sum(
                max(
                    (
                        sum(base != "N" for base in sequence)
                        for sequence in region.sequences
                    ),
                    default=0,
                )
                for region in before
            )
            if prefix_information >= config.min_partial_overlap:
                supported_ends[0] = True
                endpoint_evidence["5p"].append("observable_constant_prefix")
            if inferred is not None and not protocol.explicit:
                for end_index, (regions, answer) in enumerate(
                    ((before, inferred.q2), (after[:anchor], inferred.q3))
                ):
                    technical = getattr(answer.value, "technical_length", None)
                    if (
                        answer.status in (Status.RESOLVED, Status.INTERVAL)
                        and technical is not None
                        and not any(r.kind == "tail" for r in regions)
                    ):
                        if (
                            not sum(r.low for r in regions)
                            <= technical
                            <= sum(r.high for r in regions)
                        ):
                            corroborated = False
                            endpoint_evidence["5p" if end_index == 0 else "3p"].append(
                                f"Q{2 + end_index}_technical_length_conflicts:{technical}"
                            )
                        else:
                            supported_ends[end_index] = True
                            endpoint_evidence["5p" if end_index == 0 else "3p"].append(
                                f"Q{2 + end_index}_confirmed_technical_length:{technical}"
                            )
            for end_index, end_name in enumerate(("5p", "3p")):
                if not supported_ends[end_index]:
                    endpoint_evidence[end_name].append(
                        "no_independent_junction_or_constant_edge_evidence"
                    )
            for read in sample:
                matches = protocol.intervals(read, config)
                hit_count += bool(matches)
                # Nomination requires a long motif. Short read-end matches
                # are useful only once some other reads identify the layout.
                at = protocol.insert_at
                adapters = [
                    r for r in protocol.regions[at + 1 :] if r.kind == "adapter"
                ]
                long_hit_count += bool(matches) and any(
                    (
                        locate(read, seq, config) is not None
                        if set(seq) <= set("ACGT")
                        else _anchor(read, seq, config) is not None
                    )
                    for region in adapters
                    for seq in region.sequences
                )
            support = long_hit_count / len(sample) if sample else 0.0
            accepted = protocol.explicit or (
                corroborated
                and protocol.constant_bases >= config.min_partial_overlap
                and support >= config.min_anchor_support
            )
            if accepted:
                selected.append(protocol)
                endpoint_support[protocol.identifier] = (
                    supported_ends[0],
                    supported_ends[1],
                )
            evidence.append(
                {
                    "id": protocol.identifier,
                    "source": protocol.source,
                    "support": round(support, 4),
                    "matched_reads": hit_count,
                    "sample_reads": len(sample),
                    "selected": accepted,
                    "supported_ends": {
                        "5p": supported_ends[0],
                        "3p": supported_ends[1],
                    },
                    "endpoint_evidence": endpoint_evidence,
                    "reason": (
                        "explicit supplied architecture"
                        if protocol.explicit
                        else (
                            "compatible observable layout"
                            if accepted
                            else "insufficient or conflicting observable layout"
                        )
                    ),
                }
            )
        return ProtocolSelection(
            tuple(selected),
            config,
            evidence,
            any(p.explicit for p in selected),
            endpoint_support,
        )


def _flatten(regions: Iterable[Any]) -> Iterable[Dict[str, Any]]:
    for region in regions:
        if not isinstance(region, dict):
            raise ValueError("protocol region must be a mapping")
        if region.get("regions"):
            yield from _flatten(region["regions"])
        else:
            yield region


def parse_protocol(spec: Dict[str, Any], explicit: bool = False) -> Protocol:
    identifier = str(spec.get("assay_id") or "")
    if not identifier:
        raise ValueError("protocol requires assay_id")
    source = dict(spec.get("getrpf_protocol") or {})
    regions: List[Region] = []
    for raw in _flatten(spec.get("sequence_spec") or spec.get("library_spec") or []):
        kind = str(raw.get("region_type", "")).lower()
        meta = raw.get("getrpf") or {}
        # Inferred seqspecs can explicitly retain uncertain junction blocks.
        # Their bases belong to the output interval, not removable flanks.
        if meta.get("remove") is False and kind not in ("cdna", "rpf"):
            continue
        if kind in ("cdna", "rpf"):
            kind = "insert"
        elif kind.startswith("poly_"):
            raw = dict(raw, sequence=kind.removeprefix("poly_").upper())
            kind = "tail"
        elif kind in ("umi", "barcode", "linker"):
            kind = (
                "random"
                if str(raw.get("sequence_type", "")).lower() == "random"
                or kind == "umi"
                or not (raw.get("sequence") or raw.get("sequences"))
                else "fixed"
            )
        elif kind != "adapter":
            kind = str(meta.get("type", ""))
            if kind in ("umi", "nta"):
                kind = "random"
        if kind not in ("insert", "random", "fixed", "adapter", "tail"):
            raise ValueError(f"{identifier}: unsupported region type {kind!r}")
        sequences = tuple(
            dict.fromkeys(
                str(s).upper().replace("U", "T")
                for s in ([raw["sequence"]] if raw.get("sequence") else [])
                + list(raw.get("sequences") or [])
            )
        )
        if any(set(s) - set(_IUPAC) for s in sequences):
            raise ValueError(f"{identifier}: invalid IUPAC sequence")
        low = int(raw.get("min_len", len(sequences[0]) if sequences else 0))
        high = int(raw.get("max_len", low))
        if low < 0 or high < low or (kind != "insert" and high > 256):
            raise ValueError(f"{identifier}: invalid block length")
        if kind in ("fixed", "adapter") and not sequences:
            raise ValueError(f"{identifier}: fixed region needs sequence or sequences")
        if kind not in ("insert", "tail") and any(
            not low <= len(s) <= high for s in sequences
        ):
            raise ValueError(f"{identifier}: motif length contradicts region bounds")
        regions.append(Region(kind, low, high, sequences))
    if sum(r.kind == "insert" for r in regions) != 1:
        raise ValueError(f"{identifier}: exactly one insert region is required")
    orientation = source.get("read_orientation", "as_sequenced")
    if orientation == "reverse_complement":
        regions = [
            Region(
                r.kind,
                r.low,
                r.high,
                tuple(s.translate(_COMPLEMENT)[::-1] for s in r.sequences),
            )
            for r in reversed(regions)
        ]
    elif orientation != "as_sequenced":
        raise ValueError(f"{identifier}: unsupported read orientation {orientation!r}")
    combinations = 1
    for region in regions:
        if region.kind not in ("insert", "tail"):
            combinations *= len(region.patterns())
    if combinations > 4096:
        raise ValueError(f"{identifier}: more than 4096 layout alternatives")
    return Protocol(
        identifier,
        str(spec.get("name") or identifier),
        tuple(regions),
        source,
        explicit,
    )


def load_protocols(
    seqspec_dir: Optional[Path] = None,
    architecture_path: Optional[Path] = None,
) -> ProtocolLibrary:
    """Verified bundled layouts plus explicitly supplied custom hypotheses.

    Old observed templates remain adapter evidence in anchors.py. They do
    not automatically become fully trusted molecular layouts here.
    """
    if architecture_path is not None:
        return ProtocolLibrary(
            (parse_protocol(load_yaml(architecture_path.read_text()), explicit=True),)
        )
    directory = Path(__file__).resolve().parents[2] / "architectures"
    selected: List[Protocol] = []
    unavailable: List[Dict[str, Any]] = []
    seen: set[str] = set()
    for location, custom in ((directory, False), (seqspec_dir, True)):
        if location is None:
            continue
        for path in sorted((*location.glob("*.yaml"), *location.glob("*.yml"))):
            spec = load_yaml(path.read_text())
            metadata = spec.get("getrpf_protocol") or {}
            if not custom and not metadata.get("automatic", False):
                continue
            protocol = parse_protocol(spec)
            if protocol.identifier in seen:
                raise ValueError(f"duplicate protocol id: {protocol.identifier}")
            seen.add(protocol.identifier)
            if not custom and (
                not metadata.get("source_url")
                or metadata.get("evidence_tier") not in ("published", "vendor")
            ):
                unavailable.append(
                    {
                        "id": protocol.identifier,
                        "selected": False,
                        "reason": "unverified catalogue provenance",
                    }
                )
                continue
            selected.append(protocol)
    return ProtocolLibrary(tuple(selected), tuple(unavailable))
