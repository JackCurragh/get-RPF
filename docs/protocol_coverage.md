# Bulk Ribo-seq protocol coverage

Reviewed 2 December 2026. This inventory distinguishes a source-backed layout,
an observable adapter, and a complete molecular annotation. A protocol name is
not evidence that its layout applies to a particular sample or kit revision.

## How the catalogue now participates

`core/structure/protocols.py` loads complete ordered layouts, retaining all
sequence alternatives and IUPAC constraints. Supplied `--seqspec-dir` entries
participate in preparation as hypotheses. `--architecture` supplies an explicit
layout without requiring the random blocks to be independently rediscovered.
No fragment-length filter is used to choose a cut.

Verified bundled layouts set `getrpf_protocol.automatic: true`, with a source URL,
evidence tier (`published` or `vendor`), read orientation and scope. Existing
observed adapter clusters remain useful to anchor discovery but are not silently
promoted to complete, verified molecular layouts. User files remain explicitly
supplied hypotheses and cannot override conflicting observations by file order.

An adapter identifies its own boundary. It does not, by itself, prove adjacent
random-block lengths: those need independent junction support or an explicitly
supplied architecture. Candidates producing the same insert interval can agree
on extraction without agreeing on protocol identity. When intervals disagree,
the candidate preparation retains the union of possible biological bases and
marks the disputed endpoint unresolved for per-length alignment fallback.

## Source-backed definitions added or corrected

| Family / definition | Read-side structure and scope | Evidence / limitation |
| --- | --- | --- |
| McGlincy & Ingolia 2017 | `[2N][insert][5N][barcoded adapter]`; eight barcoded adapter alternatives | [Primary protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5582988/), §§4.2.2, 4.2.3 and 5.11. Corrects the old definition: the two RT-primer bases were missing, and the barcode appeared both as a block and within the adapter. Barcode is now counted once. |
| NEXTflex Small RNA v3 4N | `[4N][insert][4N][TGGAATTCTCGGGTGCCAAGG]` | [Manufacturer manual, institution-hosted copy](https://www.uusmb.unam.mx/assets/BibARN1.pdf), data analysis instructions: clip the constant adapter, then remove four bases at each end. Does not claim other kit versions share this layout. |
| QIAseq miRNA, Illumina | `[insert][AACTGTAGGCACCATCAAT][12N UMI]` | [Vendor adapter FAQ](https://www.qiagen.com/us/products/discovery-and-translational-research/next-generation-sequencing/rna-sequencing/mirna-small-rnaseq/qiaseq-mirna-ngs), FAQ3671, and [vendor analysis manual](https://resources.qiagenbioinformatics.com/manuals/biomedicalgenomicsanalysis/2600/index.php?manual=Create_UMI_Reads_miRNA.html). The UMI follows the common sequence; it must not be removed from the insert-facing side. Ion Torrent has a different 5′-adapter handling requirement and is not covered by this Illumina definition. |
| Ingolia 2012 | `[possible 0–1 nt junction][insert][CTGTAGGCACCATCAAT]` | [Primary protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC3535016/) specifies removing the first base because it *frequently* represents an untemplated addition. The catalogue represents that as an interval, not proof that every first base is technical. |
| Published OTTR-RP terminal span | `[7 technical positions][insert][TruSeq adapter]` | [Published-protocol document](https://karnateq.com/wp-content/uploads/2023/09/RIbosome-profiling-with-P1-nuclease-and-OTTR-Nature-Methods-2023.pdf) describes a degenerate template including biased positions, plus changes in v1.1; [a primary study's processing method](https://pmc.ncbi.nlm.nih.gov/articles/PMC10659435/) documents the seven-base read-side cut. This is not seven uniformly random UMI bases. The additional terminal-one-base convention is not imposed automatically. Custom adapters require separate definitions. |
| NEBNext Small RNA, Illumina Read 1 | `[insert][AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC]` | [Vendor trimming instructions](https://www.neb.com/en-us/faqs/how-should-my-nebnext-small-rna-library-be-trimmed) specify this adapter and no left trimming. The sequence is shared with other chemistries; the motif alone does not identify NEBNext. |
| SMARTer smRNA, Illumina | Nominal three-base template-switch prefix, A-tail trimming convention | [Vendor manual](https://www.takarabio.com/documents/User%20Manual/SMARTer%20smRNA/SMARTer%20smRNA-Seq%20Kit%20for%20Illumina%20User%20Manual.pdf), analysis section, specifies `-u 3 -a AAAAAAAAAA` and explicitly warns that exact termini may be ambiguous. The supplied definition is available for explicit application but disabled for automatic full-layout identification: an A-run cannot identify this kit or establish the exact biological A junction. |

Tests construct exact inserts for the identifiable definitions and variants.
They test boundary equivalence, ambiguous spans, nested layouts, IUPAC motifs,
reverse-complement layouts and custom/explicit definitions separately from UMI
identity. These establish executable correctness on constructed examples, not
new real-study accuracy estimates.

## Existing evidence and remaining families

| Family | Available evidence | Coverage decision |
| --- | --- | --- |
| TruSeq and TruSeq small RNA | Existing bundled constant-adapter definitions and observed variants | Continue adapter inference; a shared adapter is not a complete protocol assignment. NEXTflex and small-RNA layouts sharing TGGA remain distinguishable only with terminal evidence or an explicit layout. |
| Distributed 3N + 4N dual-ligation | Existing real panel SRR3945930 and its run-scoped chemistry in `validation/panel_v1/truth.yaml` | Retain existing inference/regression evidence. Do not relabel the whole study as one layout: another run uses a different ligation design. |
| Custom barcode/UMI layouts | Explicit seqspec and constructed fixtures | Complete definitions now participate. Sequence alternatives are retained, and ambiguous length ranges are not replaced by their maximum. |
| Poly(A)/CATS | [Vendor CATS description](https://diagenode.com/n/CATS.html) establishes tailing/template switching, not a unique sequenced layout | Existing tail inference remains available. No exact junction claim from homopolymer sequence alone. A source-confirmed variant or per-length alignment is required for additional cuts. |
| Diagenode degenerate template switching | [Diagenode patent EP3798319A1](https://patents.google.com/patent/EP3798319A1/en), claims 4 and 7: `NNNNBBNNNBBB` plus `NGGG`; [FindAdapt](https://pmc.ncbi.nlm.nih.gov/articles/PMC10833567/) independently describes D-Plex UMI-before-switch/tailing geometry | The restricted-alphabet prefix is a hypothesis corroborated at every position, conditional on independently detected adapter and tail. It does not automatically supply per-read tail boundaries. The observed 13-variable + GGG span is distinct from the named 12-base UMI. Other variants and the old generic RiboFlow template are not automatically trusted. |
| RiboLace | Isolation/enrichment and library preparation are separate choices | Do not map the RiboLace product label to a universal adapter/UMI layout. Resolve the library kit from run methods or use inference/alignment. |

## Additional families investigated

- **LACEseq:** [manufacturer datasheet](https://www.immaginabiotech.com/media/79/ce/eb/1713187413/laceseq-datasheet.pdf)
  establishes adapter ligation, circularisation and RT, and distinguishes this
  library preparation from RiboLace isolation. It does not disclose a complete
  sequenced oligonucleotide layout. No proprietary sequence is invented.
- **Ligation-free Ribo-seq:** [Hornstein et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4934013/)
  describes SMARTer-based polyadenylation/template switching. Its chemistry is a
  reason to support tail/template-switch inference, not evidence that every
  ligation-free kit shares the SMARTer trimming recipe.
- **NEBNext-derived Ribo-seq:** [Reid et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4684803/)
  explicitly uses the Small RNA kit. The source-backed vendor Read1 definition
  above is implemented; later Low-bias kit generations are not conflated with it.
- **Lexogen small-RNA and later NEXTflex versions:** source candidates were
  identified during discovery, but full version-specific read layouts were not
  established. They remain adapter/inference candidates pending exact methods.
- **Single-cell Ribo-seq, TCP-seq and disome-specific barcode/length policies:**
  recorded as separate assay work, outside this bulk production expansion.

The stopping rule for this implementation was a verified executable set plus
an explicit unresolved inventory, not a claim to enumerate every historical kit.
Further definitions should carry the same provenance, exact-insert fixture and
ambiguity tests before enabling automatic use.
