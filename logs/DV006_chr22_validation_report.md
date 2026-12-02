# DV-006 chromosome 22 validation report

Date: 22 November 2026. This is a chromosome 22 workflow test, not a biological result or a genome-wide acceptance test.

The candidate catalogue contains 285,178 unique adjacent ancestral pairs. Reference-status groups: 241,561 retained, 18,957 disrupted and 24,660 missing alignment bases; none were filtered on that status. L10: the ancestral multi-primate alignment includes modern human, so ancestry-based candidate status is not fully independent of modern data.

Original source and target reference agreement among assessable records was 100% and approximately 99.979%, respectively, in each genome. Missing source records were excluded from these agreement denominators and are not called retained. Of 100 sampled absent positions per genome, none were in the FilterBed mask.

The implementation passed 24 constructed D4 tests. A seeded sample of 100 called HCA sites outside the benchmark and 100 excluded benchmark sites was re-queried from original VCFs with bcftools and from source and target FASTAs with samtools faidx. An independent scripted interpretation produced zero disagreements. Raw record, mask, genotype, quality and reference details were saved for assistant review in results/tables/DV006_spotcheck_raw_review.tsv; the comparison was automated, not an independent human laboratory review.

For the 46,424 benchmark sites with Vindija and at least one other Neanderthal labelled retained, primary attribution was: HCA 42,564; outside mask 3,637; confidently non-intact third Neanderthal 110; GQ below threshold or missing 90; REF mismatch 23; unexplained other 0. The numerical DV-006 threshold is met (0/46,424 = 0%). The automated comparison and assistant review are described above so the method of checking is transparent.

For descriptive comparison, 168,692 of 285,178 catalogue sites were classified as HCA (59.15% of the catalogue); all HCA calls came from the catalogue. Excluding the missing-reference-alignment stratum leaves 152,573 HCA. The per-stratum first-cause cumulative table derives from final categories and is not a separate filtering run.

Outputs: results/tables/DV006_chr22_attribution.tsv.gz, DV006_chr22_attribution_counts.json, DV006_chr22_attribution_stages.tsv, DV006_handcheck_sample.tsv, DV006_independent_spotcheck.tsv and DV006_spotcheck_raw_review.tsv; source and target audit in DV006_chr22_reference_audit.json. Test and provenance logs identify source files and software.
