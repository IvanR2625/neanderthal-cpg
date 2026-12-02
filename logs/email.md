# Email and questions for Dr. Kovalchuk

This record groups drafts, sent messages and replies by protocol step. Historical drafts reflect what was known when they were written. Current outstanding questions appear under Step 4.

## Step 0 — Project setup

### Progress update draft · historical

I finished setting up the hominin CpG pilot on Nibi in a separate project directory. I verified the Python and genome-analysis tools on the cluster, recorded their versions, and ran a compute-node test that confirmed the project settings, including the 1,621 generations used for the timing calculation. I also set up a checksum log so I can verify the input files as I bring them into the pilot. I documented the decision to write the real-data analysis scripts from scratch and exclude the numerical examples from the October prototype work. I have now started locating the chromosome 21 inputs for Step 1.

## Step 1 — Input inspection and G0

### Interim progress · 21 November · unsent historical draft

The chromosome 21 coordinate spot checks matched the hg38 reference. While preparing the chromosome 22 reproduction check, I found that the published comparison includes ancestral CpGs that have since changed. The project supervisor approved a revised comparison in principle. The gate remains pending while we confirm the inputs and document the allele rules.


### G0 benchmark question · 21 November · resolved by Igor

For the pilot, we are proceeding on the assumption that you intended the chromosome 22 common-callable pairs in `chr22_homo_CG_retention.tsv.gz` as the G0 benchmark. The source rule requires a resolved modern reference and retained or disrupted calls for all four archaic genomes. It reproduces 52,380 unique chromosome 22 pairs and all published pattern counts across the 22 autosomes. Could you confirm that this is the intended file and site rule, or identify the intended alternative? We will treat any gate result based on this choice as provisional until we hear from you.

### Provisional G0 result · historical draft

Using the provisional chromosome 22 benchmark, the independent reference/genotype reconstruction matched every published label in both genomes. The transition fraction was 89.0% in the modern reference and 89.2% in Vindija. For this diagnostic we counted each changed allele copy at either base of a disrupted pair (two copies for a homozygous change in Vindija). Could you confirm this counting convention as well as the benchmark definition in the preceding note?


## Step 2 — Archaic and modern reference sources

### Source clarification · historical draft

November 21 — Phase 2 source clarification (unsent). The two public MPI-EVA genotype releases specified in Step 2.1 use hg19, while the Homo tables use hg38. Could you identify the intended hg38 genotype source for Vindija, Altai, Denisova and Chagyrskaya, including how it was generated and where its per-genome quality fields are documented? For modern HGDP samples, which singleton-inclusive phased source and per-person callable regions should we use?


### DV-003 provenance · historical draft

November 21 — DV-003 provenance follow-up (unsent). Were the hg38 Vindija, Altai, Denisova and Chagyrskaya genotypes lifted from the MPI-EVA hg19 VCFs? All 22 headers identify CrossMap 0.6.3 and hg19ToHg38.over.chain. Could you confirm the original release, tool and chain, and identify an existing source with genotype quality and documented mappability? If hg19 is the only option, are compatible modern phased genotypes and segment tables available in hg19 without single-position liftover?


### Source and benchmark follow-up · sent

November 21 — Sent the follow-up to Igor in the existing Gmail thread. It covers archaic and modern genotype sources, the chromosome 22 benchmark, the mutation-rate unit and allele-copy counting. One separate question to keep for follow-up if his reply leaves it open (Q2): Does the rate 9.72 × 10⁻⁸ include all substitutions at CpG positions, or only C→T and G→A transitions? The sent question about counting homozygous changes does not settle that distinction.


### Igor’s reply and Nibi access request · historical status

November 21 · Igor replied at 12:11. Benchmark, rate unit, homozygous-site convention and the proposed sources are recorded in decision_log.md. Pending response to his access request: return the exact output of his five Bash commands after authenticating on Nibi. The outputs have not been obtained or sent. For a subsequent scientific update, mention Coll Macià et al. 2021 and the UK Biobank preprint from the novelty screen. Keep any additional scientific question distinct from the requested access output.


### Nibi access output · prepared, then sent

Nibi access follow-up prepared. All five requested commands completed; the exact output and ready-to-send reply are in private local files nibi_access_for_Igor.txt and access_reply_for_Igor.txt. Pending Ivan’s authorization to transmit these account and group details. Separate scientific follow-up: which singleton-inclusive BCF and per-sample gVCF/FilterBed paths should be used? The filtered local panels have an upstream MAC≥2 step. No second email sent.

21 November 2026 — With Ivan’s approval, replied to Dr. Kovalchuk in the existing Gmail conversation with the five requested lines of Nibi output. Verified the sent reply in the thread.


### Igor’s 12:11 reply · saved copy

The later 3:03 reply corrected the singleton statement and clarified the reference and quality rules.

Hi Ivan,
Your chromosome 22 reproduction is correct: chr22_homo_CG_retention.tsv.gz, restricted to resolved modern-reference and four-archaic calls, is the benchmark used by our current pipeline. However, those 52,380 pairs are a selected common-record set and not yet an unbiased callable denominator. The working archaic file is /project/def-vasilisa/hominid_methyl_evolution/phase2_homo/data/archaic_genomewide/individuals_highcov.22.bcf, derived from the hg19 combined release and lifted to hg38 with CrossMap. It does not retain sufficient per-genotype quality or per-sample callability documentation for an absolute-rate analysis. We should keep the project in hg38 but add the original MPI-EVA per-sample FilterBed masks, lifted and validated in hg38, and use original per-sample VCF information where necessary.

For modern genomes, use the SHAPEIT5 phased_haplotypes_v2 HGDP+1kGP BCF already under phase2_homo/data/HGDP_genotypes/genomewide/. It contains rare variants including singletons, although singleton phase should be treated cautiously. Individual reference callability should come from the Bergström HGDP per-sample gVCFs; absence from the phased BCF alone is not sufficient evidence for a confidently observed reference base.

Apply a per-nucleotide mutation rate to both positions of a CpG, using the sum of the two positional hazards; apply a rate only once if its source explicitly defines it per CpG pair. For the fraction of disrupted CpG sites attributable to C→T/G→A, count a homozygous change once at the site level. Counting it twice is appropriate only for a separately labelled allele-copy analysis.

For the access, can you please run this on Bash/Nibi under your account and send me the exact output?
whoami
id
groups
ls -ld /project/def-vasilisa
ls -ld /project/def-vasilisa/hominid_methyl_evolution

Regards,
Igor


### Reference and singleton questions · historical draft, subsequently answered in part

21 November — Questions prepared for the next provenance follow-up (unsent). Could you identify the exact source hg19 FASTA, the target hg38 FASTA, and the hg19-to-hg38 chain used for the original conversion, including checksums or release records that establish byte identity? We found a same-named chain in phase3_methylation/data/reference. The upstream header records a different filesystem path. Q7: Which singleton-inclusive phased input and paired HGDP per-person gVCFs should we use? All local phased file headers include upstream MAC≥2. If a singleton-inclusive panel cannot be obtained, the prespecified interpretation treats T1 as a lower bound and DEFICIT as uninterpretable.

## Step 4 — Cohort selection and callability

### Current follow-up to Igor · unsent

21 November — Proposed courtesy note to Igor, unsent: We froze the cohort using PLINK 2 KING-robust estimates on 3,527 common LD-pruned chr22 SNVs, excluding first- and second-degree relatives at kinship >0.0884; please let me know if you recommend a different rule or a genome-wide check. Nibi cannot currently connect directly to the Sanger gVCF host; is there a local mirror or preferred route for those files?


### Igor’s later reply · 21 November, 3:03 p.m.

Igor confirmed that the local phased files use a MAC ≥ 2 filter and exclude singletons. He directed the project to use the named phase3 chain, record its checksum, use standard documented hg19 and hg38 references, and validate the transfer. He recommended the phased files for the primary pilot, per-sample gVCFs for modern callability, and a separate sensitivity analysis for private variants. He also supplied archaic quality and cohort-selection guidance. The supervisor subsequently issued DV-003 and DV-004 decisions governing the current protocol.

### Current status

The 20-person cohort is frozen. The original Bergström gVCF release was located, but Nibi could not connect directly to its download host. The courtesy and access-route note above has not been sent. The requested Nibi access-command output was sent earlier; it no longer needs to be sent again.


### Igor reply — 22 November 2026

Igor confirmed UCSC chromosome 22 references and the preliminary cohort, including Yoruba selection. He requested genome-wide KING before final reported cohort, GQ >=30 plus masks for primary archaic calls with mask-only sensitivity, and DDBJ mirror before personal transfer if IGSR fails. He permits chromosome 22 workflow preparation while the relatedness check is performed. His GQ direction differs from the approved DV-003 rule and needs supervisor reconciliation.

### DV-005 — 22 November 2026

Supervisor accepted Igor’s primary GQ >=30 rule and requested genome-wide relatedness and full-candidate reselection. No additional question sent to Igor.

### Next Igor update: modern callset consistency

If helpful after supervisor review, ask Igor whether the Sanger gVCF and SHAPEIT5 HGDP+1kGP panel at chr22:49,930,213 have known source or filtering differences (HGDP00512/00513: gVCF C>G vs panel C>A and 0|0), and whether the 3,004,026 common-callable count uses the same selection across all autosomes. Draft question only; not sent.

### Question for Igor: filtered panel

At chr22:49,930,213, C>G appears in three gVCF allele copies across HGDP00512 and HGDP00513 but is absent from the MAC>=2 phased panel. Which additional filters or source differences in the file named filtered could explain this? Draft question for the next update; not sent.

### Next Igor update: DV-008 and storage

We are using Neanderthal-labelled tracts for the primary analysis and will report Denisovan tracts descriptively. The chr1–21 source inventory totals approximately 183.5 GiB; we plan to process one chromosome at a time in Nibi scratch, retain validated tables and checksums in project storage, and remove temporary raw autosomal copies afterward while keeping the original chromosome 22 files. We will report actual project-space use once measured. Draft note only; not sent.

### Phase 5.6 — DV-010 update for Igor (draft, 23 November 2026)

The frozen pilot's expected-event ceilings are 202.91 from the ancestral catalogue and 124.80 after mapping and callability masks. Under DV-010 we propose an exploratory, population-pooled G1 (median expected count ≥10, each population ≥5) and will use outcome-blind retention from the processed chromosomes to decide whether to complete the remaining scratch transfers. Please let me know if you would prefer a different scope before the rest of the transfers. Ivan approved DV-010. The completed chromosome 22 and 17 workflows retained 89.78% of mask-ceiling positions, projecting a median expected count of 37.24 and at least 37.03 in each population. The remaining transfers are queued on Nibi. This draft has not been sent.

### Phase 7.5 — DV-011 note for Dr. Kovalchuk (draft, 27 November 2026)

The non-CpG disruption rate was 30.4–35.7 times the model expectation, and the opposite copy had more disruptions in 8 of 15 participants. Before interpreting the results, I plan to check the counts by tract characteristics and test the phase labels with rare Vindija alleles. Could a known feature of the tract calls or phasing procedure explain a discrepancy of this size?

DV-011 was approved after this draft was prepared. The note remains a draft while the authorized diagnostic is pending.

### Draft reply to Igor — observed versus expected counts, 29 November 2026

Dear Dr. Kovalchuk,

Thank you for clarifying the marker check and the interpretation of the non-CpG comparison. I confirmed that the companion Skov SNP file is on Nibi and includes the DAV and ND10 annotations you suggested.

An observed non-CpG change is a callable modern nucleotide that differs from the homozygous Vindija base at the same site. We use the individual gVCF for the bases and the phased panel to assign them to chromosome copies. When only one base differs and its phase is unresolved, it contributes to the upper bound for either copy. The bounds use the same callable positions. The numerator counts all differences from Vindija. It does not distinguish changes that arose before and after introgression.

For each copy the expected count is n × [1 − (1 − μ)^g], where n is the number of callable nucleotide positions on that copy. For non-CpG positions, μ = 9.72 × 10⁻⁸ / 9.5 ≈ 1.023 × 10⁻⁸ per nucleotide per generation. We used g = 1,621 generations, based on 47,000 years and 29 years per generation. The 707,531 genome-wide CpG opportunities are individual callable nucleotide positions counted across participants. The CpG expectation uses μ = 9.72 × 10⁻⁸ per nucleotide per generation.

Here are the counts from the final archived chromosome 22 workflow, restricted to the Neanderthal tracts.

| Site type | Callable positions per copy | Labelled Neanderthal, observed | Opposite copy, observed | Expected per copy |
| --- | ---: | ---: | ---: | ---: |
| Non-CpG | 97,122 | 52–66 | 37–51 | 1.61 |
| CpG | 9,721 | 25–34 | 14–23 | 1.53 |

I also ran the orientation check you suggested. Across 3,832 informative comparisons in 246 tracts, 53.2% supported the original Skov label and 52.7% supported the label reconciled to the project BCF. The reconciled label had majority support in 9 of 15 participants. On chromosome 22 there were only ten informative comparisons, all on the opposite copy under both labels. Would you recommend comparing the phase directly against the source genotype set, and is that set already available on Nibi?

I will describe the paired counts as differences from Vindija. Thank you for pointing out why comparing them directly to a model of mutations since introgression needs care.

Best regards,
Ivan Raizada

Draft only. The chromosome 22 values were verified against the final archived DV-009 run on Nibi.

### Optional addition to Igor's follow-up draft

I verified that both companion files on Nibi match the checksums in your recommended Skov release. The existing reconciliation tables show that 99.5% of the markers used to choose the reconciled labels support those same labels. The separate ND10 check gave 52.7% support. Could you confirm the exact phased HGDP release and version that Skov used to call the tracts, or point me to a Nibi copy if one is available?

### Draft to Laurits Skov — chromosome 22 phased input

Dear Dr. Skov,

I am working with Dr. Igor Kovalchuk on a student research project using your hg38 HGDP introgression release. Thank you for making the tract and SNP tables available.

Could you tell me which phased HGDP genotype file was used to call the chromosome 22 tracts in Zenodo release 14136628? A release name and version, file name, or download link would be very helpful. I would like to compare its chromosome-copy assignments with the SHAPEIT5 panel in our project.

Thank you for your time and for sharing these resources.

Best regards,
Ivan Raizada

Draft only.
