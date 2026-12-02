# Supervisor request: discordant modern genotype sources

Date: 22 November 2026

## Decision requested

Please specify how to handle a position when an individual's high-quality Sanger gVCF genotype disagrees with the same individual's local phased HGDP+1kGP panel genotype, and how to handle multiple split-allele records at one coordinate. We have not assigned the affected positions to either haplotype and have not computed modern disruption outcomes or G1.

## Observations

A chromosome 22 pilot quality check used the 15 frozen non-African participants, the provisional DV-006 HCA sites and phase-reconciled, trimmed tracts. Only five participants have eligible chromosome 22 intersections; this is not a full-genome result. The source gVCFs were retrieved from the accepted Sanger release, indexed by chromosome, and independently checked for record order and overlap. The phased panel is the existing MAC >=2 SHAPEIT5 BCF.

At hg38 chr22:49,930,213 the original full phased BCF contains REF C, ALT A and GT 0|0 for both HGDP00512 and HGDP00513. At the same coordinate the corresponding per-sample Sanger gVCF records report REF C, ALT G:

- HGDP00512: GT 0|1, GQ 99, AD 18,10,0.
- HGDP00513: GT 1/1, GQ 92, AD 1,33,0.

Both gVCF records are PASS. A direct query of the original full BCF, not just the extracted subset, showed only the C>A row at this position. Thus the C>G allele is present in the gVCFs but absent from the queried BCF site. The gVCF shows three copies across these two samples, so it cannot be called a singleton in this observed gVCF sample. That does not establish why the panel lacks it: filtering, differences between callsets, or other causes remain possible. The gVCF GT for HGDP00512 is written 0|1, but independent phase support for this specific call has not been established. The 1/1 call is homozygous.

After combining split biallelic panel rows by their phased haplotypes where possible, the audit found these two conflicting sample-position calls among 2,508 directly comparable quality-qualified panel calls across the five participants (2/2,508, about 0.080%). The check also found 17 sample-position gVCF non-reference calls at positions without any phased-panel record; these may include variants omitted from the MAC-filtered panel, but they have not been classified as singletons. The two mismatch and 17 absence groups are distinct. This is a limited chr22 QC sample; it is not a genome-wide error estimate.

The panel contains split-allele records at the same coordinate, for example C>A and C>T on separate rows. The first diagnostic mistakenly retained only the first row, creating an additional apparent mismatch; a revised diagnostic reconstructs both phased alleles across compatible split rows, and the original discrepancy at chr22:49,930,213 remains. Incompatible or unresolved encodings are not silently combined. Check scripts `dv006_chr22_cross_source_audit_v2.py` and `_v3.py`, logs `dv006_cross_source_v3_28545524_*.out`, and per-sample result tables preserve the audit.

## Context and options for disposition

DV-004 requires GQ >=30 gVCF evidence for callability. DV-003 follow-up 2 specifies the MAC >=2 panel for primary phased analysis and describes primary T1 as a lower bound, with singleton sensitivity under stated conditions. Neither instruction gives an explicit tie-break when GQ-qualified gVCF and phased-panel genotype disagree or when a missing gVCF allele occurs at a panel locus for another ALT.

Possible conservative approach: mark both haplotypes UNC at sample-positions with demonstrably discordant diploid genotypes, excluding the paired positions consistently from both introgressed and opposite-haplotype denominators; retain the original MAC-filtered rule for other positions. Report the number and effect on eligible opportunities. Alternatively, retain the panel call and report the discrepancy or use a separately specified sensitivity. The supervisor should decide rather than assuming either policy. For gVCF non-reference alleles absent from the panel, please also clarify whether the approved lower-bound convention assigns the panel/reference allele, excludes such positions as UNC, or handles them differently; distinguish homozygous from heterozygous cases and state whether independently supported gVCF phase can be used.

Please specify the split-row combination and ambiguous/complex-allele rule, whether affected-site genotype checks must be genome-wide, and whether the proposed handling alters DV-003/DV-004 or needs written student approval under R3. No revised analysis has been run using a new rule.
