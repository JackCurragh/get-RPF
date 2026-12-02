# Production trimming in getRPF 0.6.1

## Contract

Prepare an alignment input for every valid, nonempty single-end bulk Ribo-seq
sample. Missing molecular annotation is not a reason to withhold otherwise
usable reads. Biological QC remains downstream; it cannot restore deleted
biological bases, so disputed boundaries preserve candidate biological bases.
Positive dimers and empty intervals are rejected and counted. Malformed or
truncated FASTQ is a technical error, not a successful preparation.

```bash
getRPF extract sample.fastq.gz sample_trimmed.fastq \
  --prepare-for-alignment --infer-reads 1000000 \
  --star-index /reference/star --collapsed-only
```

Add `--seqspec-dir /path/to/layouts` for custom hypotheses, or
`--architecture /path/to/layout.yaml` for an explicitly supplied structure.
Use `--no-alignment-recovery` to disable the bounded probe. Without a reference,
supported cuts still apply and unresolved reads survive. `--audit-only` writes
reports without reads. Strict `--infer-structure` retains its withholding
contract for callers that require complete structure inference.

## Decision order

1. Source-backed protocol candidates and independent sequence evidence supply
   endpoint rules. The whole layout is consumed, not just its adapter string.
   An adapter alone cannot identify adjacent random-block lengths.
2. Reference-free inference uses complete substitution matching, contiguous
   terminal support and bounded discovery in unexplained reads. Custom exact
   insert-facing adapter alternatives participate in both CLI inference paths.
3. Unresolved original read lengths receive one bounded diagnostic alignment
   of partially prepared reads. Confident endpoints bypass this step.
4. Remaining uncertainty receives a zero-additional-cut rule and Local
   alignment routing. This is retention, not a claim of exact recovery.

Different protocol labels can agree on one insert interval. Conflicting
intervals retain their union until further evidence resolves them. Adapter
positions stay dynamic per read; sequenced cycle length is not insert length.
Fixed-block mismatches remain unresolved even when their library-level block
was confidently called.

When enough repeated-fragment groups have located adapters, both junction
profiles use that anchored cohort. Residual adapters in unlocated reads can
otherwise group unrelated inserts and depress biological agreement. The read
start still uses unanchored reads when the anchored cohort is underpowered.
Report denominators describe the cohort actually measured. Upstream de novo
extension must reach a diverse boundary before its length budget runs out;
an arbitrary internal adapter window cannot establish that boundary.

Published degenerate-prefix signatures provide additional, position-specific
evidence. Diagenode's [published construct](https://patents.google.com/patent/EP3798319A1/en)
specifies `NNNNBBNNNBBB` followed by `NGGG`, where `B` excludes A. A three-base
alphabet has less than two bits of maximum entropy. Its corroboration uses
the same minimum entropy fraction relative to the declared alphabet and the
same excess-agreement allowance relative to the observed modal-base background.
Every prefix position must pass, including constant motifs. Unscored,
biological, incompatible and competing signatures remain unresolved.
The Diagenode hypothesis also requires the independently located TruSeq
adapter and poly(A) tail. It supplies prefix evidence only; per-read tail
boundaries continue to use independent sequence inference. The generic kit
name or adapter alone cannot establish this layout.

See [protocol coverage](protocol_coverage.md) for source URLs, kit scope,
corrections, verified definitions and unresolved families. RiboLace isolation
does not identify a universal library layout; undisclosed LACEseq oligos and
uncertain CATS/D-Plex boundaries are not invented.

## Alignment fallback

The diagnostic selects at most 10,000 reads from the bounded inference sample,
stratified over unresolved original lengths and endpoint geometries, with
deterministic seed 1729. When a reservoir retry was needed, its dispersed
sample supplies the diagnostic candidates. No strict extraction or 20–40 nt
filter precedes the diagnostic.

Only unique primary, ungapped alignments with at least 15 matched bases supply
cut evidence. Diagnostic splicing is disabled. Clips are oriented to the read,
including reverse-strand alignments. A rule requires 200 usable alignments and
70% agreement on the residual clip pair; zero clips count. Both unresolved
ends use an observed joint pair rather than independent modes that might
never occur together. Ties prefer fewer removed bases, then less 5' removal.

Rules distinguish already applied cuts at unresolved ends, preventing a
residual correction learned from one baseline from overcutting another.
Supported adapter cuts and unmatched-adapter fallback are separate groups.
Corrections are added once. Lengths encountered only during the full stream
receive applicable protocol evidence or explicit retention, not another
length's clipping rule.

Support is raw-record weighted; distinct sequence counts are reported to expose
PCR-dominated evidence. These operational defaults are not calibrated
confidence probabilities. Alignment-derived rules remain `alignment_guess`
and use Local production alignment. Sparse bins, heterogeneous modes, no
mapping and diagnostic failures do not stop preparation.

## Outputs and verification

The existing extraction report retains its outer schema. Its preparation
section uses `getrpf.preparation/2` and includes protocol candidates, recipe
decisions, the per-length plan, diagnostic status and actual original-coordinate
cut-pair counts by input length. Emitted FASTA multiplicities plus explicit
rejections must equal the input count. Collapsed sequence counts must not be
mislabelled as raw-read counts.

```bash
python -m pytest -q
make lint typecheck test PYTHON=python
GETRPF_PANEL_DATA="$PWD/validation/panel_v1/data" python -m pytest -q -rs \
  tests/test_structure/test_real_panel.py tests/test_structure/test_real_extraction.py
python scripts/run_preparation_canary.py --output-dir /tmp/getrpf-canary
```

The canary constructs a reference and known inserts. It checks explicit-layout
recovery without a probe, retention without a reference, clipping-derived
length-specific cuts, multiplicities and final genomic placements. This is a
correctness check, not a real-study accuracy estimate or a SOTA benchmark.

The per-sample Nextflow route must run this new runtime to acquire the behavior.
Local source changes do not modify an existing container tag or digest. Build,
run the canary in the image, then pin that tested image for production. Do not
silently replace the deployment pin with an untested runtime.
