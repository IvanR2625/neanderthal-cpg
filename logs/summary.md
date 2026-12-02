# Hominin CpG pilot — Step-by-step project summary

This project studies changes at CpG sites, where a C and a G sit next to each other in DNA, in regions inherited from archaic humans. Nibi is the computing cluster where the analysis runs. This record describes the work in protocol order. Within each step, earlier notes describe what was known at the time; later notes record decisions and findings that superseded them.

**Current status, 21 November 2026.** The chromosome 22 reference CpG inventory and benchmark checks have run, and the 20-person cohort is frozen. The ancient high-confidence site set and end-to-end pilot remain unfinished. No modern mutation-rate result has been produced. The first attempt to obtain modern callability files failed; an incomplete download is marked as such.

## Step 0 — Setup

The lab's existing files are under `hominid_methyl_evolution/phase2_homo`. Ivan's separate working project is `homo_pilot`.

- **0.1 · Workspace.** The later directory checks and job output confirm that the pilot has its own working directory at /project/6033734/homo_pilot, with places for inputs, scripts, results and logs. The original setup command is outside the visible transcript.
- **0.2 · Python tools.** The first installation stopped when Nibi's placeholder PyArrow package directed us to load the cluster's Arrow module. After an SSH disconnect, the new shell had no active environment to deactivate. We checked module compatibility and loaded StdEnv/2023, Python 3.11.5 and Arrow 25.0.0 before activating the project's Python environment. All seven requested packages imported, the dependency check passed, and the installed package list was saved in logs/requirements_frozen.txt.
- **0.2 · Genome tools.** The newest listed samtools needed a different software environment. We verified that bcftools 1.22 and samtools 1.22.1 both ran with HTSlib 1.22.1 and recorded the versions. SSH dropped several times during setup and discovery. Reconnecting restored access to the saved project.
- **0.3 · Shared settings.** scripts/config.py holds the project paths and analysis settings. The check confirmed the directories, the random seed 20261117 (for repeatable calculations), and 1,621 generations from 47,000 years divided by 29 years per generation, rounded.
- **0.4 · File fingerprints.** scripts/00_checksums.py produced logs/checksums.tsv. A checksum identifies the contents of a file so later changes can be detected. The pilot's raw-input directory was empty, so the first manifest contained only its header. Source files discovered later in the lab directory still need their own verification when staged.
- **0.5 · Compute-node test.** The first test was submitted as job 28170061. Repeating the setup hit overwrite protection because slurm/template.sh already existed. We inspected the saved template and submitted the check using it. Job 28170206 completed with exit code zero and printed PASS for the project environment, software imports and settings. The first job's outcome was not shown.
- **0.6 · Prototype decision.** Ivan recorded approval of deviation DV-001 in logs/decision_log.md. Four October scripts tested timing, mutation rates, dinucleotides and TpG enrichment on fake data. The real analysis will use newly written code and the approved protocol parameters. The October numerical examples, including the Table S8 values used in that session, are excluded. The change preceded real-data analysis.

## Step 1 — Inputs and G0

### Steps 1.1 and 1.2 — Locate and inspect input files

- **1.1 · Locate the lab data.** Directory listings identified phase2_homo, with separate data, metadata and results folders. Its docs directory was empty. The data folder contains archaic genomes, modern HGDP genotypes, introgression calls (estimates of inherited archaic DNA segments) and reference data.
- **1.1 · Locate introgression files.** The data directory contains hg38_HGDP_segments.txt (381 MB as displayed) and hg38_HGDP_SNPS.txt (34 MB). The metadata directory contains a chromosome 21 sample-ID list. The results directory holds nine existing tables. Their location matters because they were generated before this pilot.
- **1.1 · Inspect the nine tables.** We previewed each header and two rows and counted lines, decompressing the compressed table for the check. Subtracting one header gives 17,419 segment rows, 163,244 overlap rows and 389,764 position rows in the full CpG table. The other six tables summarize ancestry classes, CpG context, substitutions or quality checks.
- **What needs checking.** The segment audit reports 17,325 valid segments, 94 fewer than the segment table contains. The excerpt does not explain the difference. The full CpG table shows reference bases and counts of haplotypes (inherited chromosome copies) by ancestry. Those counts alone cannot tell us which base an individual carrier has. The first two positions are adjacent C and G bases, so row counts alone cannot establish the number of distinct CpG pairs.
- **Next checkpoint.** Inspect the haplotype_CG and genotype_validation directories for the files that connect individual haplotypes to observed alleles. At that point, Step 1 was open.

The shared chromosome 21 verified-CG table links a sample and CpG start position to the assigned introgressed haplotype and the states on the two chromosome copies. The reconciled segment table records phase support. Individual genotype examples also exist for HGDP00765. These observations establish that individual-level information exists. The meaning of the state codes, per-base genotype coverage for the full pilot, and callability still need verification before counting mutations. Some inputs were unreadable with the current Nibi permissions. The directory listings, three-line previews and counts for readable chromosome 21 text tables are saved in step1_1_nibi_inventory.txt. This was a chromosome-specific inventory checkpoint; At that point, Step 1 remained open.

The generating script starts each two-base sequence from the reference and applies phased variant calls. Zero means reconstructed CG, one means a resolved sequence other than CG, and two means at least one unresolved base. The paired output drops rows if either copy is unresolved. Thus one does not identify the substituted base, and zero can come from the reference default. The upstream BCF contains 697 samples, genotype and phasing-confidence fields, and a historical minor-allele-count filter of at least two. Absence of a variant row does not establish confident reference sequence; rare changes could have been filtered. The next input check is for independent callable regions or all-sites genotype evidence and the treatment of singletons. No eligible-position denominator or mutation count was calculated.

Both chromosome 21 modern-genotype source headers record a minor allele count threshold of two in the upstream dataset. The smaller SNP-only file also applied a 0.005 allele-frequency cutoff. Neither restores variants removed upstream. A variant seen once in a pilot subset may still survive if observed elsewhere in the source cohort. The original BCF declares genotype and phasing confidence, but no per-sample read depth or genotype quality. The sample coverage table counts matched people per population. No per-person callable-site file was identified by filename in the inspected shared inputs, and the old build paths recorded in the headers are absent here. Site callability and access to a singleton-inclusive callset remain open. Next consult the Homo draft Methods and confirm the input source with Igor if unresolved. No mutation totals or rate estimates were produced.

### Step 1.3 — Read the Homo manuscript

The handoff identifies the working draft as Homo_Ancestral_CpG_Manuscript_v08_Archaic_Inheritance_Updated.docx. The phase2_homo/docs folder is empty. The archive manifest and compact archive list earlier Phase 1 methods and figures. Those cannot establish how Phase 2 handled reliable reference calls or rare variants. The draft review remains pending; no manuscript-derived settings have been assigned.

The original manuscript supplied the paired-haplotype threshold and clarified the strict five-genome catalogue. Its explicit coverage rule concerns ancient genomes. Reliable reference calls for each modern person and a source retaining singletons remain unresolved. The five protocol notes are in paper_notes.md. At that point, Step 1 remained open.

### Step 1.2 — Coordinate inspection

Slurm job 28213138 read the nine introgression tables and compared five labeled CpG starts against hg38. All five gave CG under one-based indexing and zero gave CG under zero-based indexing. Segment endpoint conventions are a separate issue. The script and file_inspection.md are saved on both computers. Before G0, the chromosome 22 source QC revealed 52,380 five-genome common-callable pairs, including 5,889 disrupted in the modern reference and 5,935 disrupted in Vindija. The full common-callable set therefore cannot reasonably be expected to be ≥99% intact. This is a denominator-definition conflict, not a formal G0 run. The exact independently defined positive-control set needs clarification before scoring G0. No subset was chosen to force a pass.

### Step 1.4 — G0 and the DV-002 correction

Prepared DV-002 because the published chromosome 22 comparison intentionally includes changed CpGs. Asked which sites G0 should use and proposed a reproduction test if the full table is intended. At that point, Step 1 remained open.

[Request and report](DV-002_G0_request_and_report.md)

The supervisor approved the revised chromosome 22 check in principle. It will separately check sites reported as intact and changed, as well as overall agreement. The exact input list and rules must be confirmed before running it, and student written approval is pending. Dr. Kovalchuk receives progress updates. Deviation requests go to the project supervisor, Claude.

21 November 2026 — Ivan gave written approval for the supervisor’s DV-002 disposition. Protocol v1.1 consolidates DV-001 and DV-002. G0 pending Q3. Candidate: /project/6033734/hominid_methyl_evolution/phase2_homo/results/genomewide_homo_CG/chr22_homo_CG_retention.tsv.gz; SHA-256 dd37af63ec628d653b80a8c98d177fc447f2c9fc58ac8b61e2016a108cbfd224. The writer also emits unresolved rows. Proposed denominator: rows with resolved retained/disrupted calls for all four archaic genomes, regardless of outcome. The 32 published five-genome pattern counts sum to 3,004,026. The chr22 BCF header declares hg38. Matching chr22 FASTA remains to be verified. No G0 scoring performed.

All five DV-002 source checks passed. The modern reference is checked first, so the later four-genome test selects sites resolved in all five. All chromosome 22 counts and the genome-wide pattern total reproduced. This verifies which rows the source counted. Igor’s confirmation of the intended G0 input and the chr22 reference FASTA check are still pending.

The same rule applied directly to retention rows on all 22 autosomes reproduced every published five-genome pattern count. Job 28263646 used the shared archived chromosome 21 file. The hg38 chromosome 22 reference was obtained and checksum-verified. These checks identify the dataset; Igor’s intended G0 benchmark remains pending.

The student approved using the verified 52,380-pair chromosome 22 set as a working assumption. Its identity can be reproduced; its intended use still awaits Igor’s reply. The question is in email.md. Future justified assumptions will also be listed there for confirmation.

The chromosome 22 reference sequence and Vindija genotypes reproduced every published label on the assumed benchmark. This checks that the pipeline reads these coordinates and alleles correctly. It does not tell us whether rare changes were missed in modern people. G0 passed provisionally; Igor’s confirmation of the benchmark is pending.

We checked how the project assigns a stretch of ancient ancestry to one of a person's two chromosome copies. Of 4,808 chromosome 21 records, 268 kept the original assignment, 253 switched copies, 10 had mixed evidence and 4,277 had too few informative markers. Every recorded assignment matched the upstream rule. These are records in the phase-check input, not 4,808 accepted Neanderthal segments. We also checked that both letters of a CpG must fit inside a segment, including at its ends.

Igor confirmed the chromosome 22 reproduction and explained why we still need additional files. A table that only contains positions with existing records cannot tell us how many other positions could have been observed reliably. The new plan needs trustworthy per-person and per-ancient-genome coverage. Igor also clarified that a homozygous change counts once in the site diagnostic. The existing percentage counted allele copies; it must be recomputed from the original genotypes. Our preparation script passed six example tests. The Nibi login expired before it could run or we could collect the access commands. No mutation rate has been measured in the pilot.

G0 now passes for the confirmed chromosome 22 benchmark. We counted each disrupted DNA-letter pair once. Even counting only pairs whose changes were all transitions, about 89% qualified in both genomes. A few pairs contained both kinds of change. This verifies the reconstruction on the selected pairs. For the actual mutation analysis, we found a difference between the broad modern release and the local files: all 22 local headers describe removal of variants observed only once in the full panel. The spot check confirmed that the local file lacked full-panel singleton variants. This is expected from the recorded filter and does not quantify how many mutations are missing. The original per-person coverage and ancient quality evidence are still needed.

**Current status.** Igor confirmed the benchmark and G0 passed for that selected chromosome 22 set. Earlier notes in this section describe the process before confirmation.

## Step 2 — Reference and archaic data

### Steps 2.1–2.3 — Sources, quality and references

November 21 — Step 2.1. We opened both official ancient-genome data directories from Nibi. Their instructions say they give positions using an older human genome map (hg19). Our sites use a newer map (hg38), so the same chromosome and position can point to different DNA. We paused the download and recorded a request to verify a compatible source. The earlier chromosome 22 test used matching maps and its measured result still stands.

21 November 2026 — Sent DV-003 to the project supervisor (Claude) in the existing Neanderthal project conversation. Requested a provenance, coverage, allele and quality audit of the candidate hg38 archaic genotypes. Source adoption requires a separate disposition. Step 2.1 remains open.

The ancient-genome files already on Nibi were converted from the older genome map. All 22 chromosomes say so in their headers. We checked every recorded reference allele on chromosomes 21 and 22 and all matched the newer map, but many CpGs lacked a record for one or both letters. The files also omit the per-genotype confidence scores our protocol requires. We therefore kept them out of the pilot analysis. These checks describe the data, not the mutation rate.

November 21 — Ivan sent Igor the chromosome 22 reproduction result and asked which genotype files to use. One remaining interpretation question is whether the mutation rate covers every kind of DNA letter change at CpGs or just the two common transitions. That determines which observed changes can fairly be compared with the prediction.

The supervisor approved a chromosome 22 validation using original ancient-genome files. Before moving any coordinates, we wrote down how we will recognize a successful match and check whether the sites that drop out disproportionately contain disruptions. We also recorded how missing singleton variants could make the modern genomes look as though they accumulated too few mutations. Absolute-rate estimation and source adoption remain paused.

We downloaded the chromosome 22 files for all four ancient individuals and saved a digital fingerprint of each file. Each person has a map marking stretches where the sequencing data pass the source team's filters. We also found genotype-quality values in the original files, which the combined file lacks. One download uses compression that prevents jumping directly to a coordinate with its accompanying index, so we switched to reading it in order. The remaining obstacle is identifying the exact reference sequences and coordinate map behind the earlier conversion. Using a different version could put a pair of DNA letters at the wrong position. All 52,380 pairs have an entry in a pending worklist. We have not yet measured how many survive the transfer, or whether changed pairs are more likely to drop out.

The second read worked. In the same 100,000-letter stretch, each of the four original files had 71,193 genotype records. Every one had a quality score. Some scores were zero, so having a score does not automatically qualify a DNA letter for the study. This check tells us where to find the evidence once the coordinate conversion can be tested.

Igor identified the project's coordinate-conversion map and gave detailed quality and sample-selection rules. We recorded its fingerprint. He could not verify which reference genome files were used historically, and the reference directory contained no chromosome 22 FASTA. The approved validation plan had required the original reference files, so his instruction to use standard references needs to be reconciled with that plan. He also confirmed the current modern files exclude singletons and proposed a separate sensitivity analysis. The supervisor's earlier interpretation of results from those files remains in effect until reviewed.

Ivan approved the revised protocol. We obtained the chromosome 22 hg19 reference and recorded its fingerprint alongside the existing hg38 reference. We searched the accessible project directories for individual callability data, with some directories inaccessible. The chromosome 22 GQ removal measurement and pilot run still need to be carried out.

### Step 2.2 — Chromosome 22 quality measurement

We scanned the original chromosome 22 ancient-genome files to see how many DNA positions in confidently masked, intact CpG pairs had a quality score below 30. The initial figures were below 2% in each of the four individuals. Before treating this as the final decision about the quality filter, we need to verify how the counting script handles repeated records, complex alleles, and agreement with the reference. An initial job was cancelled because it unnecessarily restricted pairs to those still intact in the modern reference.

The chromosome 22 quality recount finished. We checked the original files for repeated or unordered positions and disagreement with the reference, and repeated the calculation while excluding complex genetic records. The four results matched the first calculation, with fewer than 2% of the positions falling below the quality threshold in each genome. Under the supervisor-approved rule, the primary analysis will use the ancient-genome quality masks without an additional GQ cutoff. Coordinate transfer and modern individual callability still need to be validated before the end-to-end run can produce an interpretable result.

### Steps 2.1–2.3 — Chromosome 22 coordinate checks

We performed an initial coordinate check on the 52,380 chromosome 22 benchmark pairs. Each pair mapped within one chromosome 22 chain block, and the two reference sequences matched at 104,718 of 104,760 compared DNA positions. This is an early diagnostic. It still needs checks for alternative mappings elsewhere in the genome, split mappings and agreement with the original genotype files before it can validate the transfer.

A second coordinate check searched the complete conversion map for alternative matches. Each benchmark pair had exactly one mapping for each DNA position, and the two mapped positions remained next to each other on the same chromosome and strand. The original ancient files agreed with the older reference at all 104,760 benchmark positions for each of the four genomes. This verifies the selected benchmark positions. It does not establish coverage and accuracy for all other sites in the chromosome or the modern participants' individual callability.

**Current status.** The revised supervisor disposition released the Phase 2 hold. The chromosome 22 GQ check and selected-benchmark transfer checks are complete. Whole-chromosome and genome-wide validation remain pending.

## Step 3 — High-confidence CpG set

### Step 3.1 — Reference CpG inventory

We started the main analysis pipeline with chromosome 22. The first step scanned the standard human reference genome for neighboring C and G letters, producing a list of 634,646 CpG pairs. About half, 314,536, overlap sequence marked as repetitive. They remain in the list with a flag, as the protocol specifies. The list is a starting inventory. We still need to check which pairs meet the ancient-genome quality and callability rules before studying changes in modern people.

## Step 4 — Cohort, tracts and callability

### Step 4.3 — Participant selection and individual callability

The supervisor revised the plan and released the Phase 2 hold. The project's map between the two reference genomes has been rechecked and its fingerprint matches. A practical question remains before choosing the modern participants: the plan requires proof that each person's DNA was readable at a site, but delays obtaining the previously identified files that provide that evidence until after a possible result. We need the source of that evidence before we can select the cohort and count reference bases reliably.

We checked which populations appear in the introgression-segment table. French and Han are present. The Papuan samples are divided into Highlands and Sepik groups, and Yoruba does not appear under that name. This does not mean Yoruba samples are absent from the whole dataset. It means the cohort-selection rules need to specify how to handle these table labels and the Yoruba controls before the sample list is frozen.

The supervisor resolved the cohort questions and authorized obtaining modern participants' callability data before analysis. We checked the project filesystem, which reports 264 GB free, though the project allocation's own quota may be smaller. One public HGDP collection directory contained an alignment rather than a gVCF. A separate public archive lists a 9.1 GB per-person autosomal gVCF, but its relationship to the release Igor specified still needs checking. We have not chosen the 20 participants yet because their relatedness and callability-file availability must first be verified.

Ivan approved DV-004. We located the original published HGDP sequence release, including its indexed individual gVCFs. One example is about 1.5 GB, and Nibi's allocation report shows about 263 GiB of space remaining at the time checked. The release metadata includes Yoruba participants even though the introgressed-segment table does not. We are locating a documented list of unrelated individuals before freezing the cohort.

We selected the 20-person cohort before looking at modern mutation results. For the candidates we compared inherited DNA using a standard relatedness estimator. We kept five people per group, alphabetically, after excluding pairs above the supervisor's close-relative threshold. All five selected Papuan individuals are from the Sepik label, because their identifiers came first. The check used 3,527 markers from chromosome 22, so its precision is more limited than a genome-wide check. The first software run stopped because of an incompatible window setting. We corrected it and the next run completed.

The participant list is frozen, but getting the callability files exposed a connection problem: Nibi could not reach the Sanger download host. The first download script also incorrectly reported failures as successes and tried to include the Yoruba files early because of a line-ending issue. Both problems were corrected, and the incomplete file is clearly marked. No callability file has been verified complete. We are seeking an accessible transfer route before the modern analysis.

**Current status.** DV-004 resolved the population-label and selection rules. The participant list is frozen, and acquisition of individual callability files remains incomplete.

## Additional project work

After each substep, record its purpose, what was done, the observed result, any failure and recovery, and any question still open. Add one paragraph to email.md when each major step finishes.

The week 1 novelty search is complete. One closely related team measured the frequencies of variants in Neanderthal-derived DNA and excluded CpGs from the part of its analysis that estimated population history. Another explicitly studied CpG mutation signatures and ancestry-tract lengths. The narrower question still worth testing is how often corroborated ancient CpGs changed among reliably observable positions on inherited tracts and matched controls. The literature screen found no exact duplicate among the studies reviewed. It will be repeated before submission.


### Follow-up: references, cohort and quality rules — 22 November 2026

Igor confirmed that the chromosome 22 reference genome files and the preliminary list of 20 people are suitable. He asked for a stronger family-relationship check using all chromosomes before the list is finalized for reported results: the earlier check used chromosome 22 alone. He also recommends requiring both a callable-region mask and a genotype confidence score of at least 30 for ancient samples, then repeating the analysis without the confidence filter as a comparison. This differs from our previously approved plan, so the supervisor must reconcile the protocol before that change is adopted. If the first download source fails, Igor suggests a Japanese data mirror, with file checksums checked. We can prepare the chromosome 22 workflow in the meantime. No new analysis has been run from this reply.

### Genome-wide relationship check — started 22 November 2026

We verified the fingerprints of both chromosome 22 reference files on Nibi. To check that the selected people are not close relatives, we started a stronger check using common genetic markers across all 22 autosomes. It is still running; the existing 20-person list remains preliminary until the results are reviewed. The conflict between Igor’s genotype-quality rule and the previously approved plan remains for the supervisor to resolve.

### DV-005: revised quality rules and relationship check — 22 November 2026

The supervisor adopted Igor's quality rule. For each ancient DNA sample, both DNA letters in a CpG must pass the callable-region mask and a confidence score of at least 30. Missing confidence is treated as unknown and excluded, never as a confident unchanged base. We will also check whether the results change at scores of 20 or 40 and using only the mask. The stronger relationship check is already running on all 85 eligible candidates; checking the broader selection rule found no additional candidates. The final list is not known yet.

The first piece of the revised ancient-DNA quality check is now written and checked on simple examples, including missing scores and a failed mask. It only evaluates evidence supplied to it: it does not yet read the original genome files, check coordinate transfers or calculate results. The full workflow and end-to-end test are still to be built.

Once the relationship calculation finishes successfully, a queued step will apply the same alphabetical selection rule and save a new cohort list alongside the original. It will also save why each candidate was selected or excluded. No final list exists yet.

The relationship check completed for 21 chromosomes. Chromosome 21 initially failed because its input file was stored in a different folder from the other chromosomes. We located the existing file and restarted that chromosome, followed by the combined check and cohort selection. No final result is available yet.

### Genome-wide relationship check completed — 22 November 2026

The corrected chromosome 21 job and the combined check finished. The check compared all 85 eligible candidates using 190,482 genetic markers across all 22 autosomes. Reapplying the selection rule chose exactly the same 20 people as before, so the stronger check did not change the cohort. Both lists and a record of selection decisions are saved. This finishes the relatedness check; it does not finish the main analysis.

### Modern callability files — download started

Nibi can now reach the original Sanger source again, so we started downloading the files for the 15 selected non-African people. These files help tell a confidently observed DNA base from missing information. Each download is set to record a checksum and check its compressed-file integrity. The Japanese DDBJ files appear to come from a separate reanalysis, so we have not treated them as identical copies. The downloads are still in progress.

A second queued step will extract chromosome 22 from each downloaded file after all downloads pass their integrity checks. A preliminary header inspection confirms the first file declares chromosome 22 and the fields needed for genotype quality, but we still need to check what its records mean and how missing and reference calls are represented.

### Preparing ancient chromosome 22 calls

We prepared a map connecting each reference CpG pair on the current genome assembly to its coordinates on the older assembly used by the ancient genomes. Some pairs cannot be transferred unambiguously and are explicitly flagged. For the 46,491 reference-intact sites shared with our earlier benchmark, every coordinate, orientation and chain matched the earlier mapping. This is a technical check, not a count of eligible sites or a project result. Jobs are now collecting ancient genotype and mask information and will check reference-letter agreement.

The source-data extraction and reference-letter checks finished for all four ancient genomes. Where source records could be assessed, more than 99.9% agreed with the target reference and all matched the source reference. Many positions lacked assessable source records; those are kept as missing rather than treated as unchanged. A chromosome 22 test of the ancient CpG selection rules has started; its results will need validation before use.

### Phase 3.5: preliminary overlap stop — 22 November 2026

The first chromosome 22-only test produced 289,839 candidate high-confidence sites. Of Igor’s 52,380 common-callable benchmark sites, 41,883 appeared in this candidate list: about 80.0% of his list, but only 14.5% of the larger candidate list. The protocol requires at least 80% in both directions, so we stopped for supervisor review. The two lists use different selection rules, which may explain part of the difference, but the new test still needs independent checking. This is not the final genome-wide result. We paused the modern-data downloads and saved the partial files; no main analysis was run.

### DV-006: correcting the candidate list and investigating missing calls

The supervisor withdrew the two-way 80% comparison and proposed a check that explains why benchmark sites do or do not enter our list. We found that the retention table is too small to contain all ancestral pairs, but a separate ancestral catalogue contains exactly the expected 285,178 chromosome 22 pairs, including every retention-table row. The disposition says to use a reference-based fallback when the retention table is incomplete, even though it also says the candidate list should not depend on a modern reference. We asked the supervisor which source to use before constructing the revised list. Separately, we sampled 100 missing source positions for each ancient genome; none of those samples fell inside that genome’s callable mask.

### DV-006 clarification: full ancestral catalogue

The supervisor confirmed that the separate ancestral catalogue is the intended source. All 285,178 pairs are included as candidates, including those with a changed or missing reference alignment. The ancient-genome coordinate map has been rebuilt for that list. During preparation we found that the first version of the extraction code would have marked missing VCF records as outside the mask without checking the mask; we stopped that run, corrected the code and restarted it. No attribution gate has been scored yet. One limitation remains: the ancestral reconstruction itself includes modern human in a multi-species alignment, so its candidate list is not fully independent of modern genomes.

The revised chromosome 22 test retained all ancestral-catalogue groups and checked 24 constructed rule examples. Its provisional attribution assigned a specific category to every relevant benchmark site, with none unexplained. The mandatory independent checks are still in progress. Their first attempt found that one ancient VCF is compressed in a form that cannot be randomly accessed by the checking tool, so a separate indexed copy is being prepared; the original remains unchanged. The provisional site counts are not yet a validated result.

An independent automated comparison queried the original ancient VCFs and both reference files at 200 randomly chosen sites; it found no disagreements with the test classification. This is not yet a claim that all 200 raw records received a manual hand-check. The provisional list contains 168,692 catalogue sites; excluding the missing-reference-status group leaves 152,573. These are chromosome 22 workflow-test counts, not the final genome-wide result. Downloads for the confirmed cohort have resumed.

The revised chromosome 22 attribution threshold was met: none of the 46,424 relevant benchmark sites were left in the unexplained category. The 200-site check used independent bcftools/samtools queries and automated comparison, with raw evidence retained for assistant review; it was not an independent human laboratory review. This checks the workflow, not the study hypothesis.

### Modern input and tract preparation

Using the original Sanger source’s index, we retrieved chromosome 22 for all 15 selected non-African participants without waiting for full-genome downloads. A check of the source’s phase labels found that only 5 of the 15 have any confidently reconciled qualifying tracts on chromosome 22; across all autosomes, all 15 have some, but only 849 of 7,106 qualifying tracts have resolved orientations. Unresolved tracts cannot safely be assigned to a haplotype. This may reduce the usable data and will be assessed at the planned feasibility gate; no mutation counts have been calculated.

All 15 chromosome 22 gVCF extracts were checked for record order and overlap. We also reproduced the original chromosome 22 phase-reconciliation labels and intersected the provisional ancient CpGs with trimmed, orientation-resolved tracts. Five of the 15 people have sites in that chromosome-only test; Neanderthal and Denisovan tracts are labelled separately. We are now extracting evidence about which of those DNA positions were observed confidently and preparing the phased genotype records. No mutation outcome or feasibility decision has been calculated.

### Modern genotype-source disagreement — supervisor decision needed

At one chromosome 22 DNA position, two participants have high-quality individual genome records showing a G allele, but the phased study panel reports two C reference alleles. A previous check also mishandled positions stored as multiple separate allele rows; we corrected the diagnostic before counting the remaining conflicts. The study plan does not say which source to trust, or whether to exclude a position when they conflict, so we have not assigned these sites or calculated mutation outcomes. A formal supervisor request presents the evidence and options. This concerns two sample-position calls in a small preliminary check, not an estimated error rate for the whole dataset.

### DV-007: resolving disagreements between modern genome sources

The supervisor chose a new rule: the person’s individual high-quality gVCF determines which DNA letters they carry, while the phased panel is used only to decide which chromosome copy carries each letter. When a change cannot be assigned to a copy, the analysis will report a lower and an upper bound rather than guess. Missing or unreliable evidence remains unknown. We wrote and tested the rule on the conflicting examples and other constructed cases; it has not yet produced project results.

### DV-007 chromosome 22 test submitted

We wrote the new lower/upper-bound rule and checked it on ten examples, including both conflicting participants and the split-allele case. A chromosome 22 test was submitted to Nibi, with checks for reference agreement, ambiguous DNA changes and arithmetic errors. The Nibi connection stopped responding after submission, so we do not yet know whether the job succeeded; no result or gate has been accepted. A fresh login is needed to inspect it.

The first chromosome 22 position test stopped because it encountered a reference block with a missing genotype; one such record had a high confidence number despite the missing genotype. The correct rule is to treat the missing genotype as unknown, not infer a DNA letter from the score. We corrected the test, added a specific example to the checks and restarted it. The incomplete first output is preserved and no result has been accepted.

The corrected position test ran, but a validation check found that its summary table counted some unassigned positions twice. The detailed position records and lower/upper totals were stored separately. We corrected the summary calculation, added a check that its categories sum to the total, and started a fresh test; the earlier output is retained for the record.

The corrected chromosome 22 test finished and the summary categories now add up. The detailed records are identical to the prior run, confirming the correction affected the summary calculation rather than the site-level assignments. The two originally conflicting sample calls behave as the supervisor specified. This is still only a partial workflow test: the non-CpG comparison, genome-wide inputs and feasibility gate remain unfinished. The full original files for the 15 selected non-African individuals have also downloaded, and a check is comparing them with the earlier indexed extracts.

The full individual files finished downloading and passed compressed-file integrity checks. For all 15 people, the chromosome 22 records extracted from those downloads matched the earlier indexed extracts. This confirms the two extraction routes agree; because they use the same source, it does not independently prove the source data are error-free. Five worked genotype/phase examples were saved for each of the five people with usable chromosome 22 sites. The full-genome requirement for examples from every participant is still pending.

For the chromosome 22 workflow test, we prepared the required non-CpG comparison sites within the same trimmed tracts, using a reproducible seed and ten comparison positions for each candidate CpG position. We required enough ancient-genome evidence to establish that a position is not in a CpG context; uncertain contexts were excluded. There were enough comparison positions in each tested group. A separate test of the new lower/upper-bound calculation on those controls is running; the project-wide feasibility gate is still pending.

The chromosome 22 non-CpG comparison completed as a workflow test. Its category totals and known/unknown position counts agree, and an independent 20-site check of the comparison-site selection found no errors. The ancient leave-one-out comparison also ran for chromosome 22. The results are saved in the tables folder, but the full-genome control analyses and G1/G2/G3 gates have not been completed.

### Testing the project’s mathematical tools

Before using the project data to test the hypothesis, we checked the formulas for expected mutation counts, uncertainty intervals, time estimates, multiple testing and shared-block resampling. Ten tests passed. In simulated data, the uncertainty intervals captured the true value about 95.8% and 96.0% of the time, within the protocol’s required range. Chromosome 22 expected-opportunity and event-type tables were saved as workflow tests; no genome-wide gate or conclusion has been scored.

### Genome-wide tract labels: supervisor decision needed

Before extending the analysis beyond chromosome 22, we checked the ancestry labels on the available high-confidence tracts. Some are labelled Denisovan or “Both,” and a few tracts overlap with different labels or appear on both chromosome copies. The project’s main question concerns Neanderthal ancestry, but the instructions also ask for Denisovan comparisons and do not state exactly how to handle these overlaps. This matters for which sites count and whether the other chromosome copy is a fair comparison. We have paused genome-wide allele assignment and prepared a supervisor request. The chromosome 22 calculations remain workflow tests, and no project-wide feasibility or hypothesis gate has been scored.

### DV-008: deciding which tracts count

The supervisor confirmed that the main test uses Neanderthal-labelled tracts from the three selected non-African populations. Denisovan tracts are a separate descriptive comparison, and tracts marked Both are excluded from the main test. Overlapping calls on the same chromosome copy and with the same ancestry are combined; overlapping different-ancestry calls and the one region where both copies are introgressed are excluded as specified. We prepared and tested the interval rules locally. The planned full-genome processing must use temporary scratch space and save validated outputs before removing any temporary raw inputs. Nibi needs a fresh login before work there can continue.

A draft scratch-job wrapper has been created, with a stop before downloading until the chromosome worker and output validator are ready. It is not yet a production workflow: output publication, safe cleanup and the actual per-chromosome analysis still need to be implemented and checked.

While Nibi was disconnected, we also prepared a local preflight that checks each chromosome’s input fingerprints, FASTA labels and ancestral-position uniqueness before analysis. Four small tests passed. This is only an input check: the main per-chromosome worker and safe output/cleanup steps are still unfinished, and no large downloads have started.

A draft of the per-chromosome ancient-DNA selection step now exists and passed two small made-up examples, including a lower-quality case. It is not yet validated against our real chromosome 22 test and does not include the modern callability or comparison-site work. It is therefore not ready for the full-genome run.

## DV-008 validation and unresolved-phase decision request — 22 Nov 2026
The tract partition passed 10,038 boundary/random probes with zero failures. A draft archaic D4 stage reproduced 285,178 chromosome 22 rows across nine columns with zero differences; it is not the complete worker. Audit jobs identified 30 merged overlaps with source tracts whose phase is unresolved, covering 3,053,000 sample-haplotype bases in 12 individuals and 13,198 ancestral candidate-pair occurrences. These numbers do not establish double introgression or count callable sites or mutations. The protocol does not specify their paired-control handling; see DV009_unresolved_phase_overlap_request.md. No decision, large autosome download, genome-wide analysis, or gate scoring was performed. The chromosome 22 parity scratch files remain retained.

## DV-009 — paired exclusion of uncertain ancestry overlaps (22 Nov 2026)
The supervisor clarified DV-008: where an accepted Neanderthal region overlaps a qualifying tract whose chromosome copy is unresolved, remove that person's overlapping bases from both the main region and its comparison copy. This does not assert both copies are introgressed. The new interval file preserves the earlier DV-008 file for the requested inclusion sensitivity. Thirty merged intervals account for 3,053,000 sample-haplotype bases across 12 people. Both primary and paired control decrease from 127,091,000 to 124,038,000 bases; an independent check verified equal exclusions. Individual totals are recorded in results/tables/DV009_partition_audit.json. The sensitivity remains to be calculated after the complete pipeline is ready. Equal exclusion does not mathematically guarantee an unchanged enrichment or T3; both results must be recalculated and reported. No project-wide biological result or gate has been scored.

### DV-009 chromosome 22 workflow test
The new interval intersection has four passing boundary and conflict tests and yielded 5,008 candidate pair occurrences on chromosome 22 across five individuals; these are not final callable sites or biological results. A first position-test submission was cancelled after discovering its panel extract might omit newly included sites. A second submission failed because the batch script named the program incorrectly; it was cancelled and corrected. Job 28579657 tests the corrected script against the full chromosome 22 panel and the individual files. Earlier outputs are retained, and no genome-wide run is authorized by these tests alone.

The corrected chromosome 22 position test (job 28579657) completed for all 15 selected non-African individuals. A first generic chromosome implementation was checked on HGDP00511 using the full individual file; its detailed and summary outputs exactly matched the chromosome 22 extract-based test (job 28579696). The input index predates its data file according to a software timestamp warning; this one-sample match is reassuring but does not establish index correctness for every chromosome or sample. These are workflow tests; the generic step is not the complete autosomal workflow, and no genome-wide gate was scored.

### DV-009: matching the chromosome 22 comparison to the updated regions
The reusable position-processing step was checked against the existing chromosome 22 outputs for all 15 selected non-African individuals; all detailed and summary files matched (job 28583232). This confirms agreement between two ways of reading these particular chromosome 22 inputs, not correctness for all chromosomes. We then started rebuilding the non-CpG comparison positions within the newly approved paired regions (job 28583229). A dependent job, 28583288, will test the selected comparison positions only if that preparation succeeds. These are workflow tests, and the full autosome pipeline and biological results remain unfinished.

The updated chromosome 22 comparison-site selection completed (job 28583229), with enough eligible sites in every group that had candidate CpGs. The follow-on comparison-position tests completed for all 15 individuals (job 28583288). The selected positions were saved separately; they are workflow checks, not a genome-wide result. Reusable versions of comparison-site preparation and testing are being checked against these chromosome 22 outputs (jobs 28583426 and 28583440). The earlier full-genome relatedness matrix and selected-cohort file are present on Nibi; the remaining worker and gates are not complete.

Reusable comparison-site selection reproduced the updated chromosome 22 selection exactly (job 28583426), and reusable comparison-position tests matched the earlier individual outputs for all 15 people (job 28583440). A staged worker now links the previously tested archaic selection, paired regions, comparison-site selection and individual records. Job 28584529 is testing the linked worker on chromosome 22; its scratch files are retained. The worker is not yet approved for autosomes: its scientific completeness, validation, and safe publication remain to be established. No large autosomal downloads or genome-wide conclusions have been made.

### Linked chromosome 22 test and preserving mutation evidence
The linked chromosome 22 computation finished, but its first comparison script failed because the cohort CSV has Windows-style line endings: a shell check accidentally included five Yoruba controls when looking for the 15 primary participants. The worker itself used a CSV reader and correctly selected 15. A corrected check (job 28590907) confirmed that the saved linked outputs match the earlier chromosome 22 tests and pass staging-integrity checks. The saved archaic leave-one-out calculation also matched the earlier test.

Review found that the original staged position tables retained disruption bounds but not all the actual DNA-letter evidence needed for the protocol's later transition and strand checks. New versions preserve the individual and phased-panel evidence alongside the existing fields; job 28591947 checks that the existing classifications are unchanged. These are still workflow checks. Whole-genome analysis, sensitivities, acceptance gates, and final publication remain incomplete.

The evidence-preserving position tables passed the chromosome 22 test for one participant (job 28591947): the existing classifications matched and the underlying individual and panel evidence could be read back. A small helper was also prepared for distinguishing transitions from other changes without guessing phase. An initial constructed test exposed a missing-data handling bug in that helper; it was fixed and all four constructed tests now pass. The helper has not yet been applied to genome-wide results, and broader integration and acceptance checks remain.

A fresh linked chromosome 22 test including saved allele evidence and the archaic comparison is running as job 28592114. Its scratch output will be retained; genome-wide jobs remain on hold until the full workflow is verified.

### Linked chromosome 22 test and mutation-type records — 23 Nov 2026
The second linked chromosome 22 test completed successfully (job 28592114): it reproduced the earlier position and comparison-site outputs and passed staging-integrity checks, while retaining the DNA-letter evidence needed later. The scratch output is saved on Nibi. A new annotation step labels the kind of DNA change where the evidence supports it and keeps uncertain assignments explicitly unresolved. A test on one person's chromosome 22 records completed and checked that those labels agree with the previously calculated bounds. These are workflow tests; genome-wide processing, independent scientific validation, sensitivities and protocol gates remain pending.

The mutation-type annotation check then completed for all 15 non-African participants (job 28653882), including cases with no eligible chromosome 22 sites. It checks that known, unknown and unresolved changes agree with the existing lower and upper bounds; it does not decide the biological hypothesis. We copied the chromosome 22 workflow-test outputs from temporary scratch storage to data_work/DV009_chr22_validated_workflow_28592114 on Nibi and verified the copy. The earlier integrity manifest was created before the new annotations and therefore does not cover those later files; a new manifest is needed before treating it as a complete archive.

A fresh archive_sha256.txt was generated and verified for the saved chromosome 22 test directory, including the later annotation files.

The reusable workflow can now select either the DV-009 primary regions or the earlier regions needed for the requested inclusion sensitivity. Chromosome 22 has no DV-009 uncertain-overlap intervals, so job 28653909 checks that both paths reproduce the same chromosome 22 candidates and controls. This is a code check, not the genome-wide sensitivity result.

### Region-boundary correction — 23 Nov 2026
The DV-009 inclusion-sensitivity code check completed for chromosome 22 (job 28653909). Both versions match there because chromosome 22 has no DV-009 overlap intervals; this does not test the actual effect elsewhere. A further review found that a CpG spanning two touching, otherwise eligible intervals could be omitted merely because the interval table had been split at that point. The intersection code now joins touching eligible intervals for the same person and chromosome copy, while still respecting excluded gaps. Six constructed tests passed, including both cases. On chromosome 22, the corrected and previous outputs contain the same 5,008 candidate pair occurrences; no result changed there. The corrected code still needs integration checks before genome-wide processing.

A draft file-publication helper was prepared for later chromosome outputs. In small temporary-directory tests it copied verified files without deleting the source, refused to overwrite an existing result, and rejected unexpected files. This checks file handling only: it does not establish scientific correctness or authorize large downloads. It has not been used to publish autosomal outputs.

### Phase 4.4–5.4 — First autosome workflow check, 23 Nov 2026

Chromosome 22 could verify that the two DV-009 processing paths agree when no uncertain overlap is present. Chromosome 17 has an audited overlap, so it is the first autosome used to exercise the complete paired comparison and the version that includes the uncertain region. Job 28656159 stages the source files on Nibi scratch, runs both versions, checks the outputs, and copies the verified files and source checksums into project storage. The input files stay in scratch while their outputs are reviewed. This step does not score feasibility or the hypothesis.

### Phase 5.6 — Feasibility ceiling before genotype quality checks, 23 Nov 2026

For the 15 frozen primary participants, we counted both positions of every ancestral CpG pair wholly inside an eligible Neanderthal region, including candidates that will fail ancient DNA quality or modern callability. Across all 22 autosomes, even this deliberately generous count gives only 1,287,938 positions. The protocol's mutation probability converts that to an upper bound of 202.91 expected changes in total and a median of 13.69 per participant. The confirmatory GO rule requires 500 total and a median of 20. The current design therefore cannot reach confirmatory GO even if every candidate passes. This ceiling uses opportunities only. It says nothing about how many changes actually occurred, and the exploratory versus STOP decision still depends on the appropriate callable denominators and pooling rule. The table is DV009_G1_catalogue_upper_bound.tsv, from job 28657349. Job 28657396 checks how much tighter the ceiling becomes when we require the already-approved ancient DNA masks.

A second script traversed the eligible regions base by base and reproduced all 15 candidate counts exactly (job 28658416). The feasibility ceiling is independently checked. See DV010_G1_feasibility_supervisor_request.md for the decision about the exploratory path and the order of the remaining transfers.

The mapping and callable-mask check (job 28657396) tightened the ceiling to 124.80 expected changes total and 8.55 for the median participant. Even the individual-level exploratory range of 10 to under 20 is now unreachable. The protocol does not explicitly say whether to apply population pooling when the median starts below 10. A supervisor decision is pending before the remaining autosomal transfers. The chromosome 17 workflow test may finish independently. Neither ceiling uses observed mutations or scores a hypothesis.

### Phase 5.6 — DV-010 disposition and retention precheck, 23 Nov 2026

The supervisor proposed continuing only as an exploratory pilot, with G1 evaluated on the three population totals when the individual median is below 20. The proposed rule requires a median expected count of at least 10 across populations and at least 5 in every population. Student written approval is pending under R3. The catalogue ceiling was 202.91 total and 13.69 median per person (job 28657349, independently reproduced by 28658416). The mapping-and-mask ceiling was 124.80 total and 8.55 median (28657396).

The local DV-007 chromosome 22 denominator table gives 9,721 Neanderthal callable positions. The DV-010 mask-ceiling job counted 10,770 candidate positions on chromosome 22. That gives a **provisional** retention of 90.3% and projected population E of French 37.98, Han 37.23, and Papuan 37.43. The numerator comes from the earlier chromosome 22 test, so it must be confirmed against the archived DV-009 summaries. Nibi requested multifactor authentication, preventing that confirmation and a current status check on chromosome 17 (28656159). No observed disruption counts were read, and no remaining bulk transfers were launched.

### Phase 5.6 — DV-010 approved and projected GO, 23 Nov 2026

Ivan gave written approval in chat. The archived DV-009 runs give 9,721 callable positions out of a ceiling of 10,770 on chromosome 22, and 5,361 out of 6,028 on chromosome 17 (completed job 28656159). The calculation used only denominator columns. Combined retention is 15,082 / 16,798 = 89.78%. Projected E is 37.78 French, 37.03 Han and 37.24 Papuan. The median projection is 37.24 and the smallest is 37.03, meeting both criteria for starting the remaining transfers. This projection is distinct from final G1, which uses measured population totals and is exploratory. The candidate and mask ceiling jobs were 28657349, 28658416 and 28657396.

Submitted remaining autosomes as Slurm array 28668669 with at most two concurrent chromosomes and temporary raw cleanup only after verified project copies. Chromosome 17's original test scratch remains retained. The array was initially pending due to a maintenance reservation. Job 28668670 depends on success of the entire array and will calculate final G1 and save the counts and expected-event table.

### Phase 5.6 — Final G1 code check and Nibi access

A local test with made-up data spanning 22 chromosomes verified that the DV-010 calculation returns exploratory GO when all population totals qualify and STOP when one population has fewer than five expected changes. This checks the decision code only. Nibi required a fresh multifactor login on the next status check, so the outcomes of array 28668669 and dependent G1 job 28668670 are unverified. No job was resubmitted.

### Phase 7 preparation — shared blocks for the quality checks, 24 Nov 2026

Prepared code that cross-checks the per-position classifications against the Phase 5 summaries and groups records from the same 1-Mb genomic block. This keeps records from different people in the same physical block together for later uncertainty calculations. A test with made-up rows verified the block boundary, uncallable positions and unassigned changes. Slurm job 28771523 will prepare the table after G1 job 28668670 succeeds, and its script requires the actual G1 result to be EXPLORATORY_GO. The protocol still requires the Phase 7 checks before hypothesis analysis.

### Phase 7 preparation — diagnostic metrics, 24 Nov 2026

Prepared the calculation of strand counts, transition fraction, CpG to non-CpG enrichment bounds, non-CpG calibration intervals and comparisons with the opposite chromosome copy. The non-CpG intervals reuse the frozen 10,000-replicate 1-Mb block bootstrap. Synthetic input verified the diagnostic calculations. The script has not been run on project outcomes. Final G1 and the real diagnostic run require the remaining chromosome jobs. A bounded login probe could not reconnect during Nibi's scheduled outage.

### Phase 5.6 — Nibi reopened and chromosome 21 retry, 27 Nov 2026

Nineteen of the twenty tasks from job 28668669 finished. Chromosome 21 failed because its full phased panel is stored under chr21/original, the same path already used for the relatedness check. Both modern comparison scripts now use that path for chromosome 21. Job 28852087 reuses the downloaded inputs and saves the phased panel checksums. The G1 job 28668670 now waits for that retry. If G1 passes, jobs 28771523 and 28852093 prepare the shared genomic blocks and calculate the quality-check metrics. No genome-wide gate has been scored.

### Phases 5 and 7 — genome-wide feasibility and quality checks, 27 Nov 2026

Chromosome 21 completed and passed staging checks on retry 28852087. All 22 autosomes have saved project outputs. The final G1 calculation (28668670) returned EXPLORATORY_GO. There were 8,459,920 eligible ancient CpG pairs genome-wide, 707,531 callable CpG positions in the study regions, and 111.47 expected disruptions (French 37.59, Han 36.72, Papuan 37.15). The 1 Mb block table (28771523) reconciled to the same denominator.

The strand ratio, transition fraction and enrichment checks (28852093) were within their expected ranges. G3 is FLOOR-DOMINATED because the non-CpG ratio to expectation was 30.41–35.73. The opposite copy had more disruptions in 8 of 15 people on matched bounds, below the 90% expectation. A follow-up checked 723,078 positions against source phase assignments and reproduced the comparison (28852436). G2 remains open for supervisor review of this soft check before Phase 8. The review request is in logs/G2_opposite_haplotype_review.md.

### Phase 7.5 — DV-011 received, 27 Nov 2026

The supervisor requested a single diagnostic before deciding whether Phase 8 can proceed. The existing counts reconcile. The named C3 table contains an ancient CpG-pair comparison and therefore cannot serve as a non-CpG baseline. The draft diagnostic review records this distinction, the verified observed fractions, and the checks needed before scoring. Student written approval is pending.

### Phase 7.5 — DV-011 approved

Ivan approved one diagnostic round to understand the opposite-copy check. The diagnostic will break the existing counts down by person, how the phase was assigned, tract length, and confidence, and check the labels using rare Vindija markers. Phase 8 remains held while this diagnostic is resolved.

### DV-011 diagnostic execution

Submitted one diagnostic job (28899171), using the existing Nibi position tables and indexed panel files. Verified that the archaic BCF contains two Vindija-labelled samples and explicitly selected Vindija33.19. Confidence bands were fixed at 0.95–0.975, 0.975–0.99, and 0.99–1.00 before scoring. Conflicting tract strata are reported separately. The named C3 benchmark is included as CpG pairs. A comparable non-CpG archaic leave-one-out fraction is unavailable in that benchmark. The rare-marker result must be interpreted against possible reuse of the original phase-reconciliation markers. Phase 8 remains held.

### DV-011 stratified results and label-check recovery

Job 28899171 finished the stratified counts. The label check reached chromosome 21 and stopped because its archaic BCF lives in archaic_chr21. Verified Vindija33.19 in the indexed file and corrected the input path. Job 28905674 reuses the finished counts and resumes the approved label-check stage. No downloads or Phase 8 tests were run.

No single phase-status, tract-length, confidence, or participant exclusion reduces the lower non-CpG ratio to 4 or below. The lowest among the phase, length, and confidence exclusions was 28.15 after excluding REVERSE. The label test is still needed to distinguish the remaining outcomes under DV-011.

### DV-011 outcome C — STOP before Phase 8

The label-check retry completed successfully (Slurm 28905674) and all 15 participants failed the prespecified sharing rule. Introgressed-copy sharing ranged from 0 to 1.79%, below the 70% minimum. Opposite-copy sharing ranged from 0 to 0.53%, within the 30% maximum. Both copies were far below the required introgressed sharing, so a simple swap cannot resolve this result. The result establishes failure of the rare-marker criterion. It leaves open whether the markers distinguish the assigned ancestry in this cohort or the tract phase labels are wrong. DV-011 outcome C applies and G2 remains open. Phase 8 and relabelling were not started. The diagnostic, stratified counts and C3 CpG-pair table are saved in results/tables/DV011_diagnostic_28905674. Related jobs: 28668670, 28771523, 28852093, 28852436 and 28899171.

### DV-011 audit — allele sharing versus phase orientation

The completed test counted sites where neither chromosome copy carries the Vindija allele. At least 5,032 of 5,075 comparisons (99.15%) were of this kind, so they contributed to the low percentages without providing any evidence about orientation. Ten participants had zero sharing on both copies. Among the five with any sharing, four had more on the labelled copy. The source phase validation uses only markers with a derived allele on exactly one copy. The registered test remains failed, but the failure cannot establish that the labels are wrong. The separate non-CpG discrepancy remains open. See logs/DV011_denominator_audit.md.

### Phase 7.5 — Igor's guidance on marker orientation and the mutation baseline

Igor agreed that the rare-marker check was inconclusive and recommended the Skov companion SNP list. The Step 1 inventory records hg38_HGDP_SNPS.txt on Nibi (34 MB at the time). His proposed diagnostic uses biallelic DAV/ND10 SNPs in high-confidence Neanderthal tracts with exactly one labelled copy and a phased heterozygous genotype, comparing the actual derived nucleotide. This is an orientation check on informative markers. Verify the project's phase against the source before assigning copies. The DV-011 stop remains recorded and no new scientific diagnostic was run.

The existing classifier counts modern bases different from Vindija. The expected count n × [1 − (1 − μ)^1621] models only post-introgression mutation. The 707,531 CpG opportunities are nucleotide positions counted across participants, not CpG pairs. The published 8/15 direction comparison is descriptive and Igor does not consider the expected near-unanimous direction established. Saved the requested formula and a preliminary chromosome 22 table in the email draft. Nibi requires renewed MFA to confirm the companion file and extract the final chromosome 22 counts.

### Phase 7.5 — final chromosome 22 table for Igor

Verified the chromosome 22 counts from all 15 sample summaries in the final archived DV-009 workflow. Non-CpG: 97,122 callable positions per copy, 52–66 differences from Vindija on the labelled Neanderthal copy and 37–51 on the opposite copy, with 1.61 model-expected changes per copy. CpG: 9,721 positions, 25–34 and 14–23 observed, respectively, and 1.53 expected per copy. The observed counts and historical model answer different questions. The reply draft and aggregate TSV are updated.

Confirmed the 34 MB hg38_HGDP_SNPS.txt in phase2_homo/data/introgression and observed the snptype, derivedbases and ND fields. Igor's suggested orientation check uses that file and will report informative heterozygotes supporting either copy. No G2 scoring rule was changed.

Submitted Igor's descriptive orientation check as job 29080330. It compares the original tract copy labels and the reconciled BCF copy labels at uniquely assigned qualifying tracts, with biallelic DAV/ND10 markers, matching nucleotide identities, and heterozygous phased genotypes. Overlapping qualifying tracts are skipped conservatively. This is a follow-up to Igor's recommendation and does not supersede DV-011 or authorize Phase 8.

### Phase 7.5 — companion ND10 orientation result

Job 29080330 completed. It reported 785 qualifying tracts. Of these, 246 had at least one informative comparison. Across 3,832 informative tract-marker comparisons, 2,038 (53.2%) supported the original Skov copy and 2,020 (52.7%) supported the reconciled copy. A majority supported the reconciled copy for 9 of 15 participants. On chromosome 22 there were only 10 informative comparisons, and all supported the other copy under both assignments. This is a descriptive check and does not independently establish that the project phase labels are correct or identify which tracts to flip. Of the informative comparisons, 2,060 occurred in tracts whose labels were changed by reconciliation. The prior DV-011 stop remains in force. No Phase 8 tests ran. The draft to Igor was updated with these qualifications.

### Phase 7.5 — source-phase provenance, 1 Dec 2026

Nibi access restored. Both Nibi HGDP companion text files match the MD5 values published in Skov's Zenodo release 14136628. That release contains segment and SNP tables but does not provide the original phased HGDP genotypes. The Nibi chromosome 22 project BCF header documents SHAPEIT5 rare phasing and MAC >= 2 filtering. That identifies the working panel but does not establish which phase Skov used for his release.

A read-only aggregation of the existing reconciliation tables for the 785 qualifying primary tracts found 22,822 informative supporting-marker occurrences. Of these, 11,124 (48.7%) support the original source copy label in the project panel, while 22,709 (99.5%) support the reconciled label. The latter markers were used to choose the reconciled labels, so this is a reproduction check rather than independent validation. The separate ND10 check had 52.7% support for reconciled labels. These are different marker sets and the percentages answer different questions. The exact source panel or its provenance is the outstanding dependency for a direct comparison. Phase 8 remains paused.

### Phase 7.5 — chromosome 22 tract-by-tract support

Reproduced the lab's original chromosome 22 phase classification on the 60 high-confidence Neanderthal tracts in the frozen cohort before filtering on phase. Two agree with the original label, six are consistently reversed by the lab's existing 80% rule, and none of the eight with enough markers were mixed. The remaining 52 had fewer than three informative markers, including 48 with none. The six reversed tracts had 86 of 87 markers on the opposite copy. The two agreeing tracts had 25 of 25 on the original copy. These are the same markers used to select the reconciled labels and do not provide independent validation. The separate ND10 check had only ten chromosome 22 comparisons. Per-tract output is retained on Nibi and aggregate results were saved locally.

Igor confirmed the exact Skov chromosome 22 phased input has not been verified on Nibi. The next step is to request it or its release information from Skov. Igor suggested calling tracts directly on the project chromosome 22 BCF if the input is unavailable. The copy-specific interpretation remains paused.

### Phase 7.5 — preparing the chromosome 22 fallback

Located Dr. Skov's university contact and checked the files needed to call tracts on the project panel if his original file is unavailable. The chromosome 22 project genotype file is already on Nibi. The alternate workflow still needs Skov's helper files and the hmmix program. The request for the original phased file is prepared.
