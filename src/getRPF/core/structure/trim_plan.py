"""Length-specific residual trimming after protocol/sequence-supported cuts.

Clipping is operational evidence, not a molecular annotation.  A plan always
has a retain rule when evidence is missing; it never withholds a library.
Coordinates throughout refer to the original, unmodified input read.
"""

from __future__ import annotations

import random
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

from .config import InferenceConfig
from .transform import Prepared

Prepare = Callable[[str, str], Prepared]
Group = Tuple[int, bool, bool, int, int]
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_UNRESOLVED = {"unresolved", "adapter_unmatched", "boundary_ambiguous", "retained"}


def unresolved(endpoint: str) -> bool:
    return endpoint in _UNRESOLVED


def preparation_group(length: int, prepared: Prepared) -> Group:
    five, three = unresolved(prepared.endpoint_5p), unresolved(prepared.endpoint_3p)
    # Residual cuts must share the same original-coordinate baseline.
    return (
        length,
        five,
        three,
        prepared.cut_5p if five else 0,
        prepared.cut_3p if three else 0,
    )


@dataclass(frozen=True)
class ProbeRead:
    original_length: int
    original_sequence: str
    prepared: Prepared

    @property
    def group(self) -> Group:
        return preparation_group(self.original_length, self.prepared)


@dataclass(frozen=True)
class Clip:
    index: int
    five_prime: int
    three_prime: int


def parse_probe_sam(lines: Iterable[str], min_matched: int = 15) -> List[Clip]:
    """Unique primary contiguous matches only; clips are in read orientation."""
    clips: List[Clip] = []
    seen: set[int] = set()
    for line in lines:
        if line.startswith("@"):
            continue
        fields = line.rstrip().split("\t")
        if len(fields) < 11:
            continue
        flag = int(fields[1])
        if flag & (0x4 | 0x100 | 0x800):
            continue
        if "NH:i:1" not in fields[11:]:
            continue
        ops = [(int(n), op) for n, op in _CIGAR.findall(fields[5])]
        if not ops or "".join(f"{n}{op}" for n, op in ops) != fields[5]:
            continue
        if any(op not in "SM=X" for _, op in ops):
            continue
        if any(op == "S" for _, op in ops[1:-1]):
            continue
        if sum(n for n, op in ops if op in "M=X") < min_matched:
            continue
        try:
            index = int(fields[0].removeprefix("probe_"))
        except ValueError:
            continue
        if index in seen:
            continue
        left = ops[0][0] if ops[0][1] == "S" else 0
        right = ops[-1][0] if ops[-1][1] == "S" else 0
        if flag & 0x10:
            left, right = right, left
        clips.append(Clip(index, left, right))
        seen.add(index)
    return clips


def run_probe(
    reads: Sequence[ProbeRead], star_index: Path, config: InferenceConfig
) -> List[Clip]:
    """One bounded diagnostic; the full production alignment is separate."""
    star = shutil.which("STAR")
    if star is None:
        raise RuntimeError("STAR not found on PATH")
    with tempfile.TemporaryDirectory(prefix="getrpf_probe_") as directory:
        work = Path(directory)
        fastq = work / "probe.fastq"
        with fastq.open("w") as out:
            for i, read in enumerate(reads):
                p = read.prepared
                out.write(f"@probe_{i}\n{p.sequence}\n+\n{p.quality}\n")
        subprocess.run(
            [
                star,
                "--genomeDir",
                str(star_index),
                "--readFilesIn",
                str(fastq),
                "--outFileNamePrefix",
                f"{work}/",
                "--outSAMtype",
                "SAM",
                "--outSAMattributes",
                "NH",
                "MD",
                "--outSAMunmapped",
                "None",
                "--alignEndsType",
                "Local",
                "--alignIntronMax",
                "1",
                "--outFilterMultimapNmax",
                "1",
                "--outFilterMismatchNmax",
                "3",
                "--outFilterScoreMinOverLread",
                "0",
                "--outFilterMatchNminOverLread",
                "0",
                "--outFilterMatchNmin",
                str(config.align_min_matched),
                "--runThreadN",
                str(config.align_threads),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        from .align import _star_input_reads

        if _star_input_reads(work / "Log.final.out") == 0:
            raise RuntimeError("STAR read zero diagnostic input reads")
        with (work / "Aligned.out.sam").open() as sam:
            return parse_probe_sam(sam, config.align_min_matched)


@dataclass
class LengthRule:
    input_length: int
    needs_5p: bool
    needs_3p: bool
    baseline_5p: int = 0
    baseline_3p: int = 0
    trim_5p: int = 0
    trim_3p: int = 0
    source: str = "retain"
    decision: str = "not_needed"
    support: int = 0
    distinct_sequences: int = 0
    modal_fraction: float = 0.0
    candidate: Tuple[int, int] = (0, 0)
    histogram: Counter[Tuple[int, int]] = field(default_factory=Counter)

    def to_dict(self) -> Dict[str, object]:
        return {
            "input_length": self.input_length,
            "unresolved_endpoints": {"5p": self.needs_5p, "3p": self.needs_3p},
            "unresolved_endpoint_baseline": {
                "5p": self.baseline_5p,
                "3p": self.baseline_3p,
            },
            "additional_trim": {"5p": self.trim_5p, "3p": self.trim_3p},
            "source": self.source,
            "decision": self.decision,
            "supporting_alignments": self.support,
            "distinct_sequences": self.distinct_sequences,
            "modal_fraction": round(self.modal_fraction, 4),
            "candidate": list(self.candidate),
            "clip_pairs": {
                f"{a},{b}": n for (a, b), n in sorted(self.histogram.items())
            },
        }


@dataclass
class TrimPlan:
    base_prepare: Prepare
    rules: Dict[Group, LengthRule] = field(default_factory=dict)
    diagnostic: Dict[str, object] = field(default_factory=dict)
    observed_lengths: Counter[int] = field(default_factory=Counter)
    applied_cuts: Dict[int, Counter[Tuple[int, int]]] = field(default_factory=dict)

    def prepare(self, read: str, quality: str) -> Prepared:
        prepared = self.base_prepare(read, quality)
        self.observed_lengths[len(read)] += 1
        if prepared.rejection:
            return prepared
        key = preparation_group(len(read), prepared)
        rule = self.rules.setdefault(
            key,
            LengthRule(
                *key,
                source="retain" if any(key[1:3]) else "supported",
                decision="unseen_length_retained" if any(key[1:3]) else "not_needed",
            ),
        )
        if rule.source != "alignment":
            self.applied_cuts.setdefault(len(read), Counter())[
                (prepared.cut_5p, prepared.cut_3p)
            ] += 1
            return prepared
        five, three = rule.trim_5p, rule.trim_3p
        if five + three >= len(prepared.sequence):
            # A cohort-derived correction cannot establish an adapter dimer.
            self.applied_cuts.setdefault(len(read), Counter())[
                (prepared.cut_5p, prepared.cut_3p)
            ] += 1
            return prepared
        end = len(prepared.sequence) - three
        result = replace(
            prepared,
            sequence=prepared.sequence[five:end],
            quality=prepared.quality[five:end],
            cut_5p=prepared.cut_5p + five,
            cut_3p=prepared.cut_3p + three,
            endpoint_5p="alignment_guess" if key[1] else prepared.endpoint_5p,
            endpoint_3p="alignment_guess" if key[2] else prepared.endpoint_3p,
        )
        self.applied_cuts.setdefault(len(read), Counter())[
            (result.cut_5p, result.cut_3p)
        ] += 1
        return result

    def to_dict(self) -> Dict[str, object]:
        return {
            "schema": "getrpf.trim_plan/1",
            "coordinate_frame": "original_input_read",
            "lengths": {str(k): n for k, n in sorted(self.observed_lengths.items())},
            "rules": [r.to_dict() for _, r in sorted(self.rules.items())],
            "applied_cut_pairs_by_input_length": {
                str(length): {
                    f"{five},{three}": count
                    for (five, three), count in sorted(cuts.items())
                }
                for length, cuts in sorted(self.applied_cuts.items())
            },
            "alignment_recovery": self.diagnostic,
        }


def build_trim_plan(
    reads: Sequence[str],
    prepare: Prepare,
    config: InferenceConfig,
    star_index: Optional[Path] = None,
    enabled: bool = True,
    runner: Optional[
        Callable[[Sequence[ProbeRead], Path, InferenceConfig], List[Clip]]
    ] = None,
) -> TrimPlan:
    plan = TrimPlan(prepare)
    bins: Dict[Group, List[ProbeRead]] = defaultdict(list)
    for sequence in reads:
        prepared = prepare(sequence, "I" * len(sequence))
        if prepared.rejection:
            continue
        probe = ProbeRead(len(sequence), sequence, prepared)
        key = probe.group
        plan.rules.setdefault(
            key,
            LengthRule(
                *key,
                source="retain" if any(key[1:3]) else "supported",
                decision="pending_alignment" if any(key[1:3]) else "not_needed",
            ),
        )
        if any(key[1:3]):
            bins[key].append(probe)
    plan.diagnostic = {"status": "not_needed", "sampled_reads": 0}
    if not bins:
        return plan
    if not enabled or star_index is None:
        plan.diagnostic["status"] = (
            "disabled" if not enabled else "reference_unavailable"
        )
        for rule in plan.rules.values():
            if rule.decision == "pending_alignment":
                rule.decision = str(plan.diagnostic["status"])
        return plan
    rng = random.Random(1729)
    for bucket in bins.values():
        rng.shuffle(bucket)
    selected: List[ProbeRead] = []
    groups = sorted(bins)
    while groups and len(selected) < config.align_reads:
        remaining = []
        for key in groups:
            selected.append(bins[key].pop())
            if bins[key]:
                remaining.append(key)
            if len(selected) == config.align_reads:
                break
        groups = remaining
    plan.diagnostic = {
        "status": "underpowered",
        "sampled_reads": len(selected),
        "sampling": "deterministic_length_stratified",
        "seed": 1729,
        "reference": str(star_index.resolve()),
        "min_support": config.alignment_length_min_support,
        "min_modal_fraction": config.alignment_length_mode_fraction,
    }
    if not selected:
        return plan
    try:
        clips = (runner or run_probe)(selected, star_index, config)
    except (RuntimeError, OSError, subprocess.CalledProcessError) as error:
        detail = str(error)
        if isinstance(error, subprocess.CalledProcessError) and error.stderr:
            detail = str(error.stderr).strip()[-500:]
        plan.diagnostic.update(status="unavailable", error=detail)
        for rule in plan.rules.values():
            if rule.decision == "pending_alignment":
                rule.decision = "unavailable"
        return plan
    distinct: Dict[Group, set[str]] = defaultdict(set)
    seen: set[int] = set()
    for clip in clips:
        if clip.index < 0 or clip.index >= len(selected) or clip.index in seen:
            continue
        seen.add(clip.index)
        probe = selected[clip.index]
        key = probe.group
        pair = (clip.five_prime if key[1] else 0, clip.three_prime if key[2] else 0)
        rule = plan.rules[key]
        rule.histogram[pair] += 1
        distinct[key].add(probe.original_sequence)
    applied = zero_supported = conflicting = underpowered = invalid = 0
    for key, rule in plan.rules.items():
        rule.support = sum(rule.histogram.values())
        rule.distinct_sequences = len(distinct[key])
        if not rule.support:
            if any(key[1:3]):
                rule.decision = "insufficient_alignments"
                underpowered += 1
            continue
        pair = min(
            rule.histogram, key=lambda p: (-rule.histogram[p], sum(p), p[0], p[1])
        )
        rule.candidate = pair
        rule.modal_fraction = rule.histogram[pair] / rule.support
        if rule.support < config.alignment_length_min_support:
            rule.decision = "insufficient_alignments"
            underpowered += 1
        elif rule.modal_fraction < config.alignment_length_mode_fraction:
            rule.decision = "conflicting_clip_lengths"
            conflicting += 1
        elif pair == (0, 0):
            rule.decision = "zero_clip_supported"
            rule.source = "alignment_zero"
            zero_supported += 1
        elif sum(pair) >= key[0] - key[3] - key[4]:
            rule.decision = "rejected_nonpositive_insert"
            invalid += 1
        else:
            rule.trim_5p, rule.trim_3p = pair
            rule.source = "alignment"
            rule.decision = "positive_cut_applied"
            applied += 1
    plan.diagnostic.update(
        status=(
            "applied"
            if applied
            else (
                "zero_clip_supported"
                if zero_supported
                else (
                    "conflicting_clip_lengths"
                    if conflicting
                    else (
                        "rejected_nonpositive_insert"
                        if invalid
                        else "insufficient_alignments"
                    )
                )
            )
        ),
        usable_alignments=len(seen),
        applied_rules=applied,
        zero_clip_rules=zero_supported,
        conflicting_rules=conflicting,
        insufficient_alignment_rules=underpowered,
        rejected_nonpositive_insert_rules=invalid,
    )
    return plan
