# DV-011 diagnostic review before execution

DV-011 was received on 27 November 2026. Written student approval remains pending. G2 remains open. The diagnostic may use existing Nibi data only and does not include Phase 8 tests.

## Verified from existing Phase 7 counts

| Site type | Callable positions | Introgressed disruptions L–U | Opposite disruptions L–U | Introgressed fraction | Opposite fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| CpG | 707,531 | 1,886–2,288 | 1,811–2,213 | 0.2666–0.3234% | 0.2560–0.3128% |
| Non-CpG | 7,049,627 | 3,556–4,177 | 3,550–4,171 | 0.05044–0.05925% | 0.05036–0.05917% |

The published numbers here are arithmetic checks of job 28852093. G1 job 28668670, block construction job 28771523, and source-phase audit job 28852436 supply the other existing evidence.

## Checks to settle before the diagnostic

- DV010_C3_autosomes.tsv is the archaic **CpG-pair** leave-one-out table. Its denominator is pairs intact in two archaic genomes, with the third callable. It contains no non-CpG estimate. A directly comparable non-CpG archaic baseline requires recoverable matched archaic calls and a definition of what constitutes a callable comparison at a single position. Keep the existing CpG table labelled as such.
- The catalogue's 7.3% is a modern-reference, per-pair fraction across its resolved chromosome 22 catalogue. The Phase 7 opposite-copy estimate is per callable nucleotide, in a modern cohort restricted to eligible tracts. Compare on the same coordinates and with the same unit before treating 5–7% as a quantitative expectation.
- The full phased panels and indexed combined archaic BCFs already exist on Nibi. The combined BCF can support an explicitly documented phase diagnostic once sample identity and allele matching are verified. Its provenance limits still apply. The Yoruba frequency needs observed allele counts and a nonzero called denominator. The five Yoruba pilot controls are a separate cohort and do not define the full Yoruba panel frequency.
- Tract metadata include original phase status, length, confidence, and reconciled haplotype. Retained regions can have multiple supporting tracts. The job should flag conflicting source attributes and report how many records they affect, so unrelated strata are not silently combined or positions counted twice. Probability bands need fixed edges before scoring to prevent a result-driven exclusion.
- The diagnostic's label thresholds are introgressed sharing ≥0.70 and opposite sharing ≤0.30 per person. Report marker denominators, missing and uninformative comparisons, and whether validation markers overlap the source phase-inference markers. An uninformative result cannot be scored as a label pass.

The disposition withdraws T3 as a headline while the cause is unresolved. No Phase 8 test has run.
