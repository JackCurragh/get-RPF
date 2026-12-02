# getRPF 0.6.1 implementation snapshot — 2 December 2026

This records state before release preparation. See `RELEASE_0.6.1.md` and
GitHub Actions for subsequent release state.

## Project objective

Recover correct bulk Ribo-seq insert intervals across supported protocols and
real libraries, compile per-original-length preparation rules, and preserve
unresolved reads for downstream biological QC. Complete all available local
validation while respecting the user's instruction that STAR cannot run here.
Deployment remains gated on a tested Linux runtime; no deployment pins changed.

## Current model and decisions

- Complete source-backed layouts, independent sequence inference and bounded
  alignment fallback complement each other. Protocol labels do not place cuts.
- SRR3945930 needs a powered anchored cohort for its read-start pileup: residual
  adapters in unlocated reads otherwise group unrelated inserts and suppress
  biological agreement. Unanchored inference remains when that cohort is weak.
- Tail-padded aliases can change the tail-error budget; longer compatible
  downstream evidence takes precedence when padding absorbs an established tail.
- Adapter-edge support measures base agreement, preserving permitted
  substitutions. Exact five-base identity rejected canonical TruSeq in
  SRR23242345 because about 18% substitute its first A with G.
- De novo seed ties are deterministic and bounded. Exhausting upstream extension
  cannot manufacture an internal adapter boundary. Hash seeds 1 and 3 exposed
  this previous failure; both pass after correction.
- **D-Plex is now resolved by independently corroborated source constraints.**
  Diagenode patent EP3798319A1, claims 4 and 7, specifies `NNNNBBNNNBBB` followed
  by `NGGG` (B = C/G/T). This explains the missing A at positions 5-6 and 10-12.
  The measured span is 13 variable bases plus fixed GGG; it is not uniformly
  random. Three-letter entropy is normalized to its declared alphabet maximum;
  the existing excess-agreement allowance is applied above observed modal-base
  background. Every position must pass. Ordinary reference-free thresholds and
  contiguous support remain unchanged. No bridging unscored or biological gaps.
- The Diagenode definition is prefix evidence only, conditional on independently
  located TruSeq and poly(A). It cannot select a full layout or replace per-read
  tail inference. Other kit variants are not assumed equivalent.

Primary source: https://patents.google.com/patent/EP3798319A1/en
Supporting kit geometry: https://pmc.ncbi.nlm.nih.gov/articles/PMC10833567/

## Invariants and non-goals

Keep dynamic insert coordinates separate from protocol/UMI names. Never force
one insert length, cross an unsupported position, double-apply residual cuts,
lose multiplicities, or silently change QC thresholds. Retain uncertain junction
bases. Fixed-block mismatches remain unresolved per read. Do not weaken real
boundary tests to accommodate a method. Do not infer proprietary oligos or
claim that every D-Plex library has this published variant. Correctness fixtures
do not establish SOTA or real-study improvement. No local STAR execution,
publication, deployment-pin changes or deletion of user data is authorized here.

## Completed milestone and evidence

- Source suite: **224 passed, 32 skipped**, 143.77s; STAR integrations remain
  skipped. New tests cover restricted-alphabet recovery and rejection of
  unscored, biological, intermediate and incompatible positions.
- Final real-panel/held-out extraction result: **22 passed, 1 existing xfailed**, 468.12s; all three former D-Plex failures pass unchanged.
- Pipeline: **40 passed**, 17.29s. RiboMetric geometry: **4 passed** earlier in
  this chat; its code was untouched. Ruff, Black and Mypy pass.
- Wheel and sdist rebuilt. Twine checks pass; core implementation and new YAML
  bytes match current source in both archives. Wheel contains 35 architecture
  YAMLs. Artifacts remain unpublished.
- SRR3945930 full no-reference production path: 1,000,000 records = 996,680
  emitted + 3,320 adapter dimers. Collapsed multiplicities reconcile. Of emitted
  reads, 16,997 retain unmatched 3′ ends; local alignment is requested.
- SRR12693498 full no-reference production path: expected historical architecture
  recovered, including 16-base prefix. 1,000,000 records = 998,801 emitted + 11
  adapter dimers + 1,188 empty intervals. Collapsed multiplicities reconcile.
  90,375 unmatched adapters and 7,756 unresolved 5′ ends remain reported, with
  no-reference retention and local alignment routing. No complete protocol was
  selected: the inference fallback supplied the supported cuts.
- Historical native STAR canary was 500/500 before this continuation. It is not
  current Linux-image verification. No STAR was run during this chat.

Logs: `/private/tmp/getrpf-degenerate-{source,real,quality,pipeline,build}.log`.
Production reports:
`/private/tmp/getrpf-srr3945930-prep-dec2/prepared.extraction_report.json` and
`/private/tmp/getrpf-dplex-prep-dec2/prepared.extraction_report.json`.
Production D-Plex log: `/private/tmp/getrpf-dplex-production.log`.
Earlier failing D-Plex profiles, retained for comparison:
`/private/tmp/getrpf-dplex-profile-dec2.json`.

## Files and workspace

Repo: `/Users/jackt/projects/all-RiboSeq/get-RPF`, branch `main`, uncommitted
0.6.1 candidate. No commits, tags or publication. Many candidate files predate
this chat; use `git status --short` for the full inventory.

This chat edited `src/getRPF/core/structure/{anchors,assemble,pileup,protocols}.py`,
added `src/getRPF/architectures/diagenode_degenerate_tso.yaml`, edited
`tests/test_structure/{test_anchors,test_pileup,test_protocols,test_real_extraction}.py`,
and updated `CHANGELOG.md`, `docs/{production_trimming_0.6.1,protocol_coverage,IMPLEMENTATION_HANDOFF_0.6.1}.md`.
Earlier work includes the expanded protocol catalogue, per-length trim planner,
CLI/pipeline integration, packaging and Dockerfile changes.

Pipeline: `/Users/jackt/projects/all-RiboSeq/ensembl-genes-nf`, branch
`riboseq_unique_reads`, with substantial pre-existing edits: preserve them.
No pipeline edits in this chat. `/Users/jackt/projects/all-RiboSeq/RiboMetric`
has a pre-existing modified `pixi.lock`, untouched. Disk space is limited
(about 1.2 GiB at last check); avoid large image pulls or deleting user data.

## Remaining work and acceptance

1. Validate the **current** Linux image on a suitable CPU outside this Mac.
   Rebuild from current source; the previous local `getrpf:0.6.1` image is stale.
   Acceptance: exact-insert canary, final genomic placements and multiplicities
   pass inside the actual runtime. ARM-Mac amd64 emulation previously crashed
   STAR with illegal instructions; do not repeat or count that as a pass.
2. Complete full pinned RiboMetric image integration after storage/runtime
   availability is resolved. Historical geometry inspection succeeded; its full
   image canary was blocked by storage errors.
3. Only after tested runtime artifacts exist, update deployment pins and verify
   the pipeline uses those exact artifacts. Source changes do not update an
   existing container tag. Release review/publication remains separate.

## Exact commands

From `/Users/jackt/projects/all-RiboSeq/get-RPF`, without STAR environment flags:

```bash
PATH=/private/tmp/getrpf-implementation-venv/bin:$PATH python -m pytest -o addopts='' -q
GETRPF_PANEL_DATA="$PWD/validation/panel_v1/data" /private/tmp/getrpf-implementation-venv/bin/python -m pytest -o addopts='' -q -rs tests/test_structure/test_real_panel.py tests/test_structure/test_real_extraction.py
make lint typecheck PYTHON=/private/tmp/getrpf-implementation-venv/bin/python
/private/tmp/getrpf-implementation-venv/bin/python -m build --no-isolation
/private/tmp/getrpf-implementation-venv/bin/python -m twine check dist/getrpf-0.6.1-py3-none-any.whl dist/getrpf-0.6.1.tar.gz
/private/tmp/getrpf-implementation-venv/bin/python -m getRPF.cli extract validation/panel_v1/data/SRR12693498.fastq.gz /private/tmp/getrpf-dplex-repeat/prepared.fastq --prepare-for-alignment --infer-reads 300000 --collapsed-only
```

Pipeline repo: `PATH=/private/tmp/getrpf-implementation-venv/bin:$PATH python -m pytest -q pipelines/riboseq/tests`.
RiboMetric repo: `/private/tmp/getrpf-implementation-venv/bin/python -m pytest -q tests/test_cigar_geometry.py`.

**On a compatible external Linux host only**, after building the candidate image:

```bash
python scripts/run_preparation_canary.py --output-dir /tmp/getrpf-canary --star-bin /path/to/STAR
```

The last command is an external acceptance gate, not permission to run STAR on
this Mac. See `docs/production_trimming_0.6.1.md` for report and fallback semantics.
