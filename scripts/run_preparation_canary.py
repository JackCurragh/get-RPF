#!/usr/bin/env python3
"""Exact-truth integration canary for length-specific alignment preparation.

This is constructed correctness evidence, not a biological benchmark. Run with
an installed getrpf package and a working STAR executable. All inputs, reports,
truth and the final alignment remain in the requested output directory.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import re
import shutil
import subprocess
from collections import Counter
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

from getRPF.core.structure.align import build_star_index
from getRPF.core.structure.config import InferenceConfig
from getRPF.core.structure.workflow import infer_and_extract


@dataclass(frozen=True)
class TruthRead:
    name: str
    sequence: str
    insert: str
    reference_start: int
    trim_5p: int
    trim_3p: int


def constructed_reads(
    reads_per_length: int = 250, seed: int = 41721
) -> Tuple[str, List[TruthRead]]:
    """Make distinct loci with no repeated fragments and unambiguous ends."""
    if reads_per_length < 100 or reads_per_length > 800:
        raise ValueError("reads_per_length must be between 100 and 800")
    rng = random.Random(seed)
    genome = "".join(rng.choices("ACGT", k=100_000))
    records: List[TruthRead] = []
    for group, (five, body, three) in enumerate(((2, 28, 5), (4, 29, 7))):
        for index in range(reads_per_length):
            start = 100 + (group * reads_per_length + index) * 55
            insert = genome[start : start + body]
            # Prevent STAR from absorbing adjacent technical sequence into
            # a perfect continuation of the insert at either reference end.
            left = "".join(rng.choices("ACGT", k=five - 1)) + rng.choice(
                [base for base in "ACGT" if base != genome[start - 1]]
            )
            right = rng.choice(
                [base for base in "ACGT" if base != genome[start + body]]
            ) + "".join(rng.choices("ACGT", k=three - 1))
            records.append(
                TruthRead(
                    f"length{five + body + three}_{index}",
                    left + insert + right,
                    insert,
                    start,
                    five,
                    three,
                )
            )
    assert len({record.insert for record in records}) == len(records)
    rng.shuffle(records)
    return genome, records


def write_fastq(path: Path, records: Sequence[TruthRead]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write(
                f"@{record.name}\n{record.sequence}\n+\n{'I' * len(record.sequence)}\n"
            )


def read_collapsed(path: Path) -> Counter[str]:
    counts: Counter[str] = Counter()
    header = ""
    parts: List[str] = []

    def finish() -> None:
        if not header:
            return
        match = re.search(r"_x(\d+)(?:\s|$)", header)
        if match is None:
            raise AssertionError(f"missing multiplicity in {header}")
        counts["".join(parts)] += int(match.group(1))

    for line in path.read_text().splitlines():
        if line.startswith(">"):
            finish()
            header, parts = line[1:], []
        else:
            parts.append(line.strip())
    finish()
    return counts


@contextmanager
def selected_star(star_bin: Optional[Path], output_dir: Path) -> Iterator[str]:
    executable = str(star_bin.resolve()) if star_bin else shutil.which("STAR")
    if executable is None or not Path(executable).is_file():
        raise RuntimeError("STAR not found; supply --star-bin /absolute/path/to/STAR")
    binary_dir = output_dir / "bin"
    binary_dir.mkdir(exist_ok=True)
    target = binary_dir / "STAR"
    if target.is_symlink():
        target.unlink()
    if target.exists():
        raise ValueError(f"refusing to replace existing {target}")
    # Conda STAR can be a wrapper locating STAR-plain relative to $0.
    # Execute its original path rather than relocating that wrapper.
    import shlex

    target.write_text(
        "#!/bin/sh\nexec " + shlex.quote(str(Path(executable).resolve())) + ' "$@"\n'
    )
    target.chmod(0o755)
    original = os.environ.get("PATH", "")
    os.environ["PATH"] = f"{binary_dir}{os.pathsep}{original}"
    try:
        yield str(target)
    finally:
        os.environ["PATH"] = original


def _run_preparation(
    directory: Path,
    input_path: Path,
    config: InferenceConfig,
    **kwargs: Any,
) -> Tuple[Dict[str, Any], Counter[str]]:
    directory.mkdir(exist_ok=True)
    result = infer_and_extract(
        input_path,
        directory / "prepared.fastq",
        config,
        collapsed=True,
        prepare_for_alignment=True,
        **kwargs,
    )
    report = json.loads(result.report_path.read_text())
    assert result.reads_path is not None, report
    counts = read_collapsed(result.reads_path)
    assert report["status"] == "prepared", report
    assert sum(counts.values()) == report["extraction"]["input_reads"], report
    return report, counts


def _final_alignment(
    star: str,
    index: Path,
    directory: Path,
    counts: Counter[str],
    truth: Sequence[TruthRead],
    threads: int,
) -> Dict[str, Any]:
    directory.mkdir(exist_ok=True)
    input_path = directory / "inserts.fastq"
    keys: Dict[str, str] = {}
    with input_path.open("w") as handle:
        for number, sequence in enumerate(counts):
            name = f"extracted_{number}"
            keys[name] = sequence
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    command = [
        star,
        "--genomeDir",
        str(index),
        "--readFilesIn",
        str(input_path),
        "--outFileNamePrefix",
        f"{directory}/",
        "--outSAMtype",
        "SAM",
        "--outSAMattributes",
        "NH",
        "MD",
        "--alignEndsType",
        "EndToEnd",
        "--alignIntronMax",
        "1",
        "--outFilterMultimapNmax",
        "1",
        "--outFilterMismatchNmax",
        "0",
        "--outFilterScoreMinOverLread",
        "0",
        "--outFilterMatchNminOverLread",
        "0",
        "--outFilterMatchNmin",
        "15",
        "--runThreadN",
        str(threads),
    ]
    subprocess.run(command, check=True, capture_output=True, text=True)
    expected = {record.insert: record.reference_start + 1 for record in truth}
    placed = 0
    seen = set()
    for line in (directory / "Aligned.out.sam").read_text().splitlines():
        if line.startswith("@"):
            continue
        fields = line.split("\t")
        flag = int(fields[1])
        if flag & (0x4 | 0x10 | 0x100 | 0x800) or fields[0] in seen:
            continue
        sequence = keys[fields[0]]
        if (
            sequence in expected
            and fields[2] == "canary"
            and int(fields[3]) == expected[sequence]
            and fields[5] == f"{len(sequence)}M"
            and "NH:i:1" in fields[11:]
        ):
            placed += counts[sequence]
            seen.add(fields[0])
    fraction = placed / len(truth)
    assert fraction >= 0.95, f"only {placed}/{len(truth)} correct final placements"
    return {"correct_placements": placed, "fraction": fraction, "command": command}


def run_canary(
    output_dir: Path,
    star_bin: Optional[Path] = None,
    reads_per_length: int = 250,
    threads: int = 2,
) -> Dict[str, Any]:
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    genome, records = constructed_reads(reads_per_length)
    genome_path = output_dir / "genome.fa"
    genome_path.write_text(
        ">canary\n"
        + "\n".join(genome[i : i + 80] for i in range(0, len(genome), 80))
        + "\n"
    )
    input_path = output_dir / "reads.fastq"
    write_fastq(input_path, records)
    (output_dir / "truth.json").write_text(
        json.dumps([asdict(record) for record in records], indent=2) + "\n"
    )
    config = InferenceConfig(sample_reads=len(records), align_threads=threads)
    if reads_per_length < config.alignment_length_min_support:
        raise ValueError(
            "reads_per_length must meet the configured alignment support floor "
            f"({config.alignment_length_min_support})"
        )

    no_reference, unchanged = _run_preparation(
        output_dir / "no_reference", input_path, config
    )
    assert unchanged == Counter(record.sequence for record in records)
    assert (
        no_reference["preparation"]["trim_plan"]["alignment_recovery"]["status"]
        == "reference_unavailable"
    )

    known_records = [record for record in records if len(record.sequence) == 35]
    known_input = output_dir / "known.fastq"
    write_fastq(known_input, known_records)
    architecture = output_dir / "known.seqspec.yaml"
    architecture.write_text(
        json.dumps(
            {
                "assay_id": "canary_explicit",
                "name": "Explicit constructed prefix2/insert/suffix5",
                "sequence_spec": [
                    {
                        "region_id": "prefix",
                        "region_type": "umi",
                        "sequence_type": "random",
                        "min_len": 2,
                        "max_len": 2,
                    },
                    {
                        "region_id": "insert",
                        "region_type": "cdna",
                        "min_len": 1,
                        "max_len": 100,
                    },
                    {
                        "region_id": "suffix",
                        "region_type": "umi",
                        "sequence_type": "random",
                        "min_len": 5,
                        "max_len": 5,
                    },
                ],
            },
            indent=2,
        )
        + "\n"
    )

    with selected_star(star_bin, output_dir) as star:
        version = subprocess.run(
            [star, "--version"], check=True, capture_output=True, text=True
        ).stdout.strip()
        index = build_star_index(genome_path, output_dir / "index", threads)
        known_report, known = _run_preparation(
            output_dir / "known_layout",
            known_input,
            config,
            architecture_path=architecture,
            star_index=index,
        )
        assert known == Counter(record.insert for record in known_records)
        assert (
            known_report["preparation"]["trim_plan"]["alignment_recovery"]["status"]
            == "not_needed"
        )
        report, recovered = _run_preparation(
            output_dir / "clipping", input_path, config, star_index=index
        )
        exact = sum(recovered[record.insert] for record in records)
        assert (
            exact / len(records) >= 0.95
        ), f"only {exact}/{len(records)} exact inserts"
        plan = report["preparation"]["trim_plan"]
        assert plan["alignment_recovery"]["status"] == "applied", plan
        for length, five, three in ((35, 2, 5), (40, 4, 7)):
            assert any(
                rule["input_length"] == length
                and rule["source"] == "alignment"
                and rule["additional_trim"] == {"5p": five, "3p": three}
                for rule in plan["rules"]
            ), plan
        placement = _final_alignment(
            star, index, output_dir / "final_alignment", recovered, records, threads
        )
    summary = {
        "status": "passed",
        "star_version": version,
        "input_reads": len(records),
        "exact_inserts": exact,
        "exact_fraction": exact / len(records),
        "no_reference_retained": sum(unchanged.values()),
        "known_layout_exact": sum(known.values()),
        "known_layout_probe": "not_needed",
        "trim_plan": plan,
        "final_alignment": placement,
        "output_dir": str(output_dir),
        "evidence_scope": "constructed correctness canary; not biological validation",
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--star-bin", type=Path)
    parser.add_argument("--reads-per-length", type=int, default=250)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    try:
        summary = run_canary(
            args.output_dir, args.star_bin, args.reads_per_length, args.threads
        )
    except (
        AssertionError,
        OSError,
        RuntimeError,
        ValueError,
        subprocess.CalledProcessError,
    ) as error:
        detail = str(error)
        if isinstance(error, subprocess.CalledProcessError) and error.stderr:
            detail += "\n" + str(error.stderr)[-2000:]
        args.output_dir.mkdir(parents=True, exist_ok=True)
        (args.output_dir / "summary.json").write_text(
            json.dumps({"status": "failed", "error": detail}, indent=2) + "\n"
        )
        print(f"Canary failed: {detail}")
        return 1
    print(
        json.dumps(
            {
                key: summary[key]
                for key in ("status", "input_reads", "exact_fraction", "output_dir")
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
