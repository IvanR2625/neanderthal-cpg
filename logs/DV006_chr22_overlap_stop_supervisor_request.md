# Supervisor request: chromosome 22 overlap STOP

Date: 22 November 2026

## Decision requested

Please assess the Phase 3.5 STOP rule requiring at least 80% overlap in both directions with Igor's strict five-genome set, and determine what evidence or protocol amendment is needed before proceeding. The chromosome 22 result below is a preliminary pipeline test, not the prespecified genome-wide final gate. It is unvalidated and must not be treated as a biological result.

## What was compared

- Igor confirmed the chr22 retention table restricted to resolved calls in all five genomes as his pipeline benchmark. That set contains 52,380 positions (chr22 part of the 3,004,026 common-callable five-genome set). It includes sites that are disrupted in one or more genomes.
- A newly implemented, not yet independently verified chr22 D4 test used current-reference CpGs, original ancient per-sample VCFs and masks, unique adjacent mapping, reference-allele agreement, and primary GQ >=30. It found 289,839 candidate HCA sites.
- Intersection: 41,883 sites; 41,883/52,380 = 79.9599% of the benchmark; 41,883/289,839 = 14.4504% of HCA. Both are below the literal 80% threshold. These are chr22 pilot figures and do not establish the final genome-wide gate outcome.
- As a separate diagnostic only, the subset labelled retained in all five genomes contains 44,964 sites; 41,337 intersect the HCA test (91.93% of that subset and 14.26% of HCA). It is not assumed to be the protocol's strict set.

## Possible reason and checks

The sets have different selection criteria. The benchmark requires five resolved calls and includes altered sites; D4 requires a current-reference CpG and Vindija plus at least one other Neanderthal intact, with no confidently called non-intact third Neanderthal. An HCA set much larger than a five-genome common-callable set could make the HCA-to-benchmark fraction low even if every benchmark site were included. This is an inference, not proof of correctness. The code has not yet had a full independent validation, and denominators and strict-set identity require confirmation against Igor's source. Source-record gaps and the newly implemented filters may also contribute.

The reference audit showed source REF agreement 100% and target REF agreement ~99.9755% among assessable original records, with ~478,000/1,147,820 requested positions per genome lacking an assessable source record; missing calls were not treated as retained. All 46,491 benchmark sites that are reference-intact reproduced the previous coordinates and chain.

## Action taken

No downstream chr22 or autosomal biological analysis has been run beyond this preliminary HCA test. New gVCF download and dependent extraction jobs were cancelled when the STOP was identified; partial downloads remain and can be resumed. The original data are unchanged. Scripts and outputs remain available under scripts/dv005_chr22_hca.py, data_work/DV005_chr22_hca_test.tsv.gz, and logs/dv005_hca_28533187.out.

## Questions for supervisor

1. Does the 80%-in-both-directions condition apply as a hard gate to the chr22 test, or only after the complete autosomal build? Should the literal mismatch be treated as a STOP now?
2. Please confirm the exact strict-set denominator and specify whether a directional check appropriate for a larger D4 set is needed. If changing the gate, state the pre-specified replacement and whether written student approval under R3 is required.
3. What independent genotype, mapping, missingness and overlap checks should be completed before any revised gate is scored? Should Igor confirm the strict-set definition?
