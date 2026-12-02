# Supervisor request: ancestry labels and overlapping tracts

Date: 22 November 2026

## Decision requested

Please specify which ancestry labels enter the primary pooled T1/G1 analysis, and how to handle overlapping trimmed tracts when labels or haplotypes differ. These are source-metadata findings; no genome-wide disruption outcome or G1 has been computed.

## Why the choice matters

The original protocol frames the primary estimate around Neanderthal-derived haplotypes and a 47,000-year expectation. Igor requested Neanderthal and Denisovan comparisons for Papuans, while DV-003 directs pooling 15 French, Han and Papuan participants for T1 without explicitly specifying whether Denisova-labelled or `Both` tracts are included in that primary pool. A Denisovan-labelled tract may not share the same timing or donor-proxy interpretation. The `Both` label and tracts called on both haplotypes also affect interpretation of the opposite-haplotype comparison.

## Evidence

We audited the 15 frozen non-African participants in the existing autosomal reconciled-tract files, applying mean_prob >=0.95, pre-trim length >=50 kb, phase status AGREE/REVERSE and 10 kb trimmed from each end. These are interval counts before HCA, gVCF callability or mutation filtering. There are 849 resolved qualifying tracts:

| Population | Neanderthal | Denisova | Both |
|---|---:|---:|---:|
| French | 292 | 5 | 2 |
| Han | 267 | 7 | 0 |
| Papuan | 226 | 49 | 1 |

Among trimmed intervals for the same participant and chromosome, there are 74 overlapping interval pairs with the same haplotype and ancestry, three with the same haplotype but different ancestry labels, and one with opposite haplotypes and the same ancestry. These are interval-pair counts, not counts of distinct bases or HCA sites. The complete coordinates and labels are in `results/tables/DV008_tract_overlap_audit.tsv` and population totals in `results/tables/DV008_tract_ancestry_counts.tsv`.

The three same-haplotype/different-ancestry overlaps are in HGDP00543 chr1, HGDP00541 chr3 and HGDP00544 chr12. The opposite-haplotype overlap is HGDP00779 chr12, 1,000 bases after trimming. Each individual haplotype label is resolved by the source reconciliation; the ambiguity is how overlapping ancestry/haplotype calls enter this analysis, not proof the labels themselves are incorrect.

## Proposed resolution for consideration

1. Use Neanderthal-labelled tracts for the Neanderthal 47-kya primary T1/G1; report Denisova and `Both` separately, unless a pre-specified and justified rule says otherwise. Clarify the time expectation and donor proxy before any Denisovan quantitative interpretation.
2. Deduplicate positions covered by multiple same-haplotype/same-ancestry intervals, retaining the full auditable list of contributing tracts.
3. Exclude ambiguous ancestry-overlap bases from ancestry-specific primary analyses or specify a source-supported precedence rule. Decide separately whether `Both` is excluded or handled as its own stratum.
4. At positions where both haplotypes carry resolved introgressed tracts, specify whether to exclude the position from the opposite-haplotype control, the primary analysis, or both. Ensure paired denominators and uncertainty brackets are defined consistently.
5. Specify whether this is a protocol clarification or a deviation requiring renewed student approval and exactly what to log.

## Current progress and limits

Chromosome 22 CpG and matched non-CpG lower/upper-bound workflow tests ran, as did a chromosome 22 archaic leave-one-out test. Eleven DV-007 constructed tests and estimator simulations passed. These are pipeline tests, not genome-wide findings. All 15 non-African Sanger gVCFs downloaded and their chromosome 22 indexed extracts match the full-file extracts. The project allocation currently shows approximately 691/931 GiB used; a HEAD-only preflight estimates 183.5 GiB for all chr1–21 original ancient VCFs, masks and both references, before derived outputs. No large autosomal source download has started. G1, G2 and G3 have not been scored.
