# Supervisor decision request — feasibility of the frozen Neanderthal pilot

23 November 2026

The frozen 15-person cohort and DV-009 regions contain at most 1,287,938 candidate nucleotide positions across all 22 autosomes. The count starts from the full ancestral CpG catalogue, intersects both bases of each pair with the approved primary regions, and treats every remaining position as if it passed all later quality and callability filters.

At the protocol's per-position probability of about 0.00015755 over 1,621 generations, this gives an upper bound of **202.91 total expected changes** and **13.69 median expected changes per person**. Step 5.6 requires at least 500 total and a median of at least 20 for confirmatory GO. Further filters can only reduce these counts. This calculation used no observed modern disruptions.

The final callable counts are still pending. Under the existing protocol, they could warrant a population-pooled exploratory analysis or a STOP. The text specifies pooling for a median of 10 to under 20 and a STOP below 10 after pooling. If the median is below 10 across individuals but at least 10 across the three population totals, please specify how to apply the rule.

**Decision requested:** Should we finish the frozen pilot to determine whether its exploratory path is feasible, or should we prepare a deviation before committing to the remaining bulk transfers? If a deviation is preferred, please specify whether to evaluate cohort expansion or to plan the CpG-to-non-CpG enrichment analysis as the main question. Either would need the protocol's written approval before implementation.

The underlying table is results/tables/DV009_G1_catalogue_upper_bound.tsv, produced by Nibi job 28657349. A separate per-base intersection reproduced all 15 counts exactly (job 28658416). Chromosome 17 is the first autosome workflow check with an uncertain overlap (28656159). The separate mapping-and-mask-only ceiling check (28657396) can tighten the feasibility bound without looking at modern mutations.

## Mapping-and-mask follow-up

Job 28657396 required a valid two-base mapping and both bases inside the callable masks of Vindija and at least one other Neanderthal. This still treats every surviving position as if it passes all genotype and modern callability checks. The resulting upper bound is **124.80 total** and **8.55 median per person**. The original individual-level 10–20 branch therefore cannot be reached. The population-summed upper bounds are French 42.08, Han 41.25, Papuan 41.47. Because the true callable counts can be lower, the population-summed bounds cannot establish whether the median after pooling reaches 10. The next decision is whether the protocol allows pooling when the individual median is already below 10, or whether to consider a formal redesign now. No mutation counts were used for either ceiling.
