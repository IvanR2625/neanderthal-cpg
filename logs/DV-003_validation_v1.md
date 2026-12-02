# DV-003 validation plan v1 · 21 November 2026

Supervisor authorized read-only freezing, semantics and a chromosome 22 interval-transfer dry run. Original MPI-EVA data may be downloaded on the login node. Modern inputs are inventory only. Phase 2 and source adoption remain on HOLD. Student approval of adoption is pending. Igor confirms hg38, CrossMap lift from the combined hg19 release, insufficient sample-specific quality in the combined file, and the 52,380-pair benchmark.

## Fixed criteria before any transfer

Carry all 52,380 chr22 benchmark pairs. Use the same hg19-to-hg38 chain and both reference FASTAs as the original workflow. Since benchmark keys are hg38, identify the original two-base interval via the inverse correspondence of the same verified chain, then verify its forward transfer. Both bases must map uniquely, in one orientation, adjacent and unsplit. Check appropriate strand-complemented REF alleles against the reference in each assembly. Require at least 99.9% agreement separately in each assembly. Report denominators, unresolved checks and losses explicitly. Keep a per-pair outcome and report losses by cause and genome. Determine transfer outcomes without consulting retained/disrupted labels. Join labels afterward only for the differential-loss check. For each genome compare the disrupted fraction among lost pairs with the disrupted fraction among surviving pairs. Require the absolute difference to be at most 0.01. If a group is empty, report its size and the comparison as undefined; do not invent a percentage.

The lifted combined genotype file cannot supply counted positions. Recover genotype quality in each original sample VCF and verify the filter mask at both bases. Missing record, explicit missing GT and confident reference are distinct. If original per-sample quality is unrecoverable, STOP for separate D4 review. Any future adopted source requires G0 rerun and written student approval. Only then recompute G1 n and E_i and compare eligible-site changes by genome and cause.

## Q7 and pre-specified interpretation

Unless a singleton-inclusive modern input is obtained, report T1 as a lower bound and label DEFICIT uninterpretable. EXCESS and T3 remain informative under the disposition. The size of private-mutation loss is unknown. Ask Igor which exact full-panel singleton-inclusive phased BCF and per-person gVCFs match the pilot, or whether to proceed under the restricted interpretation. No modern-genome analysis is authorized here.
