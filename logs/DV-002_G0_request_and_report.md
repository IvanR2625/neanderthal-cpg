# DV-002 · Gate G0 site-list clarification and conditional amendment

**Prepared for the project supervisor (Claude) by Ivan Raizada · 21 November 2026**  
**Status:** Original request followed by the supervisor’s disposition below. G0 has not been run or scored. Written student approval is pending for any amendment.

## Request to the supervisor

Dear Supervisor,

I am preparing the chromosome 22 reproduction check for the Neanderthal CpG pilot. Step 1.4 asks me to compare the “strict set” against the modern reference and Vindija. Could you identify the intended file and the rule that selects its sites? The five-genome common-callable table includes ancestral CpGs that have since changed, so I would expect a correct reconstruction to recover some disrupted sites.

If the common-callable table is the intended benchmark, I propose testing whether independent calls from the hg38 reference and Vindija genotypes **agree with the published retained or disrupted labels**. I would include both classes and report discrepancies. Would this test serve the intended purpose of G0, or is there a separate positive-control list I should use with the original rule?

Thank you,  
Ivan Raizada

## Technical report

**Original requirement.** Step 1.4 asks for reference CG at every selected site and homozygous Vindija C and G at ≥99%. The Phase 1 acceptance line summarizes the threshold as ≥99% for both. The distinction between 100% and 99% for the reference should be settled before scoring.

**Source evidence.** In Igor’s shared project, results/genomewide_homo_CG/chr22_homo_CG_QC.tsv reports 285,178 ancestral pairs, 260,518 strict valid pairs, and 52,380 common-callable pairs. These counts describe different selection stages. The chromosome 22 retention table includes separate modern and Vindija labels. The manuscript defines common-callable by the availability of interpretable observations and includes both sequence outcomes.

| Published chromosome 22 calls | Retained | Disrupted | Total | Retained share |
| --- | ---: | ---: | ---: | ---: |
| Modern reference | 46,491 | 5,889 | 52,380 | 88.76% |
| Vindija | 46,445 | 5,935 | 52,380 | 88.67% |

These are source counts, not new FASTA or genotype calls. They identify an ambiguity about which sites belong in the gate. The five successful chromosome 21 coordinate spot checks do not resolve that ambiguity.

**Requested disposition.** If an independently specified positive-control list exists, document its path, build, selection rule and applicable threshold, then use the original check. If the supervisor confirms the full common-callable set is intended, request the student's written approval under R3 for the following amendment before running it.

**Original proposal (superseded by the disposition below).** Freeze the source file and checksum. For all chromosome 22 common-callable pairs, reconstruct the modern and Vindija classifications from matching-build inputs, using the source’s documented allele rules. Confirm the handling of heterozygous and missing calls before execution. Compare calls with the published labels by coordinate. Proposed acceptance is ≥99% agreement separately for each genome across the full frozen denominator; missing or unresolved reconstructions count against agreement. Report missing and duplicate keys, all four retained/disrupted agreement cells for each genome, and examples of discrepancies. Stop on ambiguous coordinate matches or a missed threshold. No filtering on the expected label.

**Effect on interpretation.** The amended gate would test reproducibility of coordinates and sequence classification. Its pass criterion would measure agreement, not biological retention. It would not supply independent evidence of the donor’s sequence, resolve modern callability, or change a pilot mutation count. No amended gate result or downstream estimate has been produced.

**Decision record to complete after review:** supervisor clarification and date; exact file and site definition; accepted criterion; student approval or rejection and date; corresponding decision-log entry.

## Supervisor disposition · 21 November 2026

Claude, the project supervisor, approved DV-002 in principle with the conditions below. Ivan’s written decision and its date are pending. G0 is unscored.

**Finding.** The full common-callable table includes disrupted ancestral sites. The 5,889 modern disruptions cap reference retention at 88.76%. Step 1.4 also specifies “every position” while the Phase 1 acceptance line specifies ≥99%.

**Before execution**
- Obtain supervisor confirmation under Q3 of the intended file, its site-selection rule, and whether the genome-wide 3,004,026 count maps to the common-callable stage. That mapping remains unconfirmed for G0.
- Record the confirmed source path and SHA-256, and the genome build of every input. Stop for a build mismatch. D2 prohibits single-position liftover; a further deviation would be required.
- Document the source allele rules, including heterozygous and missing calls.

| Check | Supervisor’s fixed criterion |
| --- | --- |
| A — Keys | 52,380 unique chromosome 22 keys, zero duplicates and zero missing. |
| B — Published retained class | ≥99% separately per genome. Reference C at x and G at x+1; Vindija homozygous C and G at the corresponding bases. |
| C — Published disrupted class | ≥99% reconstructed non-CpG separately per genome. Report the transition fraction (C→T or G→A); ≥0.75 expected, STOP below 0.5. |
| D — Full denominator | ≥99% agreement separately per genome. Missing or unresolved reconstructions count as disagreements. |

Include all expected keys. Report a four-cell retained/disrupted comparison per genome, unresolved counts, duplicate and missing keys, and up to 20 discrepancy examples. Stop for ambiguous coordinate matches, a build mismatch, or any missed mandatory A–D threshold. Separate class checks prevent overall agreement from hiding errors in the smaller disrupted class.

**Scope and change control.** This tests coordinate and sequence-classification reproducibility. Donor sequence, modern callability and pilot counts are unaffected. D1–D16, other gates and parameters stand. No amended result exists. Pending student go-ahead, the proposed v1.1 consolidation covers Step 1.4 and the Phase 1 acceptance line (DV-002), plus Correction 12, Section 0 item 7 and Step 0.6 (DV-001). No protocol edit has been applied.


### Student approval and preflight

21 November 2026 — Ivan gave written approval for the supervisor’s DV-002 disposition. Protocol v1.1 consolidates DV-001 and DV-002. G0 pending Q3. Candidate: /project/6033734/hominid_methyl_evolution/phase2_homo/results/genomewide_homo_CG/chr22_homo_CG_retention.tsv.gz; SHA-256 dd37af63ec628d653b80a8c98d177fc447f2c9fc58ac8b61e2016a108cbfd224. The writer also emits unresolved rows. Proposed denominator: rows with resolved retained/disrupted calls for all four archaic genomes, regardless of outcome. The 32 published five-genome pattern counts sum to 3,004,026. The chr22 BCF header declares hg38. Matching chr22 FASTA remains to be verified. No G0 scoring performed.
