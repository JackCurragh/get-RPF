# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Releases before 0.4.0 predate this file. Five tags (v0.2.1 through v0.3.1) were
cut, none of which published to PyPI, and none of which had a test gate in front
of them.

## [0.6.1] - 2026-12-02

### Added
- Complete, sourced read-layout candidates with sequence alternatives, IUPAC
  constraints, explicit architectures and custom seqspec directories in
  preparation; custom adapters also participate in structure inference.
- Per-input-length trimming plans with bounded, strand-aware local STAR
  fallback for unresolved endpoints. Sparse, conflicting and unavailable
  evidence retains reads instead of withholding the sample.
- Source-backed NEXTflex, QIAseq, OTTR, Ingolia 2012, NEBNext and explicit
  SMARTer definitions, plus a protocol coverage and limitations inventory.
- An executable exact-insert canary with reference-free, supplied-layout,
  clipping-recovery and final-placement controls.

### Fixed
- Published degenerate-barcode alphabets can corroborate otherwise unresolved
  prefix positions using alphabet-relative entropy and composition-relative
  agreement, with per-position support and independently located anchors.
  Diagenode's NNNNBBNNNBBB + NGGG construct supplies such a hypothesis.
- Adapter matching now finds substitution matches permitted by its declared
  mismatch and overlap rules even when an original exact seed contains errors.
- Technical spans cannot extend through unsupported or biological positions.
- Powered anchored cohorts supply the read-start pileup, avoiding unrelated
  fragments grouped on residual adapter sequence; unanchored inference remains
  available when that cohort is underpowered.
- Tail-padded adapter aliases defer to longer downstream evidence, and adapter
  edge support measures base agreement while tolerating supported substitutions.
- De novo seed ties are deterministic; exhausting the upstream extension budget
  cannot create an internal adapter boundary.
- Residual adapter discovery works alongside known adapters; supported adapter
  alternatives are retained and compared by insert coordinates.
- Correct the McGlincy 2017 layout's missing 5' random bases and duplicate
  barcode accounting from the primary protocol.
- Failed per-read fixed-block checks remain unresolved; residual clipping
  rules cannot mix different previously applied cuts or undo recipe limits.
- Strict seqspec replay rejects ambiguous alternatives and variable removable
  spans rather than silently choosing their first or maximum value.
- Preparation audit mode no longer writes collapsed reads.

The new preparation report is `getrpf.preparation/2`, with original-coordinate
trim rules and actual applied cuts by input length. Operational clipping
support is not a calibrated probability or a biological QC verdict.

## [0.6.0] - 2026-11-23

### Added
- Alignment preparation that applies independently supported terminal cuts,
  preserves unresolved reads, validates optional trim recipes, and reports
  preparation and input-accounting metrics.
- Deterministic streaming reservoir retries for unresolved structure calls.

### Changed
- Tied leave-one-out consensus bases receive fractional agreement credit.
- Five-prime pileup evidence is retained when reads lack a located three-prime
  anchor.

## [0.5.0] - 2026-10-11

### Added
- Alignment-backed best-guess structure recovery for stable modal technical
  clips, emitted as an interval result with an explicit review flag.
- Observed 3' adapter catalogue discovery from the bundled architecture
  definitions, including longer-overlap matching for legacy adapter detection.

### Changed
- Adapter and structure inference now covers the observed architecture set more
  broadly while retaining conservative withholding for incompatible evidence.
- Best-guess recovery is enabled by default; strict workflows should continue to
  use the existing `--fail-on review` policy when review-flagged output is not
  acceptable.

## [0.4.1] - 2026-09-16

### Added
- Audit-only fixed-length recovery evidence, including a distinct 35-cycle
  footprint-candidate state, short 3' adapter-prefix probes, and a complete
  0–12 nt candidate grid. These reports never approve a production transform.

### Fixed
- Preserve the closed-fail result for unobservable reads while exposing
  recovery evidence; short adapter thresholds remain out of ordinary anchor
  inference.

## [0.4.0] - 2026-09-14

### Added
- `getRPF infer-structure` and `getRPF extract --architecture`: read-structure
  inference from the library itself (library-as-reference pileup, 3' anchor,
  UMI and junction calls), emitted as a seqspec and applied by one per-read
  transform (`docs/read_structure_inference_spec.md`).
- `getRPF extract --infer-structure`: inference and extraction in one call, the
  pipeline entry point. Outputs share the legacy naming (`<prefix>.collapsed.fa`
  with `--collapsed-only`, `<prefix>.seqspec.yaml`,
  `<prefix>.extraction_report.json`) plus `<prefix>.structure.{json,txt}`. A
  withheld transform writes the reports and no reads, and exits 0 unless
  `--fail-on` asks otherwise. `--star-index` adds the alignment check.
- Transform **flags**: findings a reviewer should see that never change the
  emitted bases or withhold the transform.
- `ci.yml`, the single definition of the project gate: ruff + black, mypy,
  tests on Python 3.10 and 3.12, and a build job that asserts both the
  normalised artefact filenames and the presence of the architecture YAMLs in
  the wheel. Until now the test suite ran nowhere in CI.
- `release.yml`, which calls that gate on a `v*` tag and then publishes to
  PyPI via Trusted Publishing, pushes the release container tags, and creates
  a GitHub Release from the artefacts the gate built.
- `.bumpversion.cfg` covering `pyproject.toml`, `src/getRPF/__init__.py` and
  `CITATION.cff`; the version was previously duplicated with nothing syncing
  the copies.
- `CITATION.cff`, `CHANGELOG.md`, `Makefile` and `mypy.ini`.

### Changed
- Build backend is setuptools rather than hatchling, and the distribution name
  is `getrpf` rather than `getRPF`. The import package, the console script and
  the container entrypoint are unchanged.
- Container tags now have one owner each: `:latest`, `:vX.Y.Z` and `:X.Y` come
  from a release, `:main` and `:sha-<short>` from the tip of `main`. The
  workflow that wrote both, with no test gate, is deleted.
- `isort` and flake8-era configuration removed; ruff covers import order.

### Fixed
- Soft-clip analysis raised `TypeError` on an aligned record with no SEQ
  (`query_sequence` is `Optional`); such records are now skipped with the
  other unusable ones.
- `seqspec_loader` could derive an RPF length range of `(None, None)` when a
  seqspec region omitted `min_len`/`max_len`. Unbounded regions are skipped
  and the documented `(20, 40)` default applies.
- `_find_best_match` call sites narrowed on the match position alone and then
  indexed the partial-match histogram with a possibly-`None` match length.
- `handle_cleanliness_check` and `handle_adapter_check` forwarded `None`
  through to processor parameters typed as `int`; they now fall back to the
  defaults those processors declare.
- `MIN_MODE_FREQUENCY` in the soft-clip analyser was defined and then ignored
  in favour of an inline literal.
