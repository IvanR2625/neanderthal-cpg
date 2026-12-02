
## Homo working manuscript — Step 1.3 source review, November 21

Source: supplied text of “Ancestral CpG Retention and Reconstructed Ancient Methylation at Archaic-Introgressed …”, Methods and genome-wide catalogue results. The supplied Hominids manuscript describes the upstream sequence-context reconstruction. The October analysis plan is historical context; the November execution protocol controls this pilot.

(a) Segments. The Homo study identifies Skov (2024), Zenodo record 10.5281/zenodo.14136628, hg38 HGDP segments. The modern paired-haplotype comparison required mean_prob ≥0.95, phase orientation AGREE or REVERSE and full CpG containment. A separate methylation annotation analysis used ≥0.90. The results address different target sets. No additional semantic version was established.

(b) Modern genotypes. The Methods describe phased HGDP haplotypes, with carrier identity and phase reconciled to inferred tracts. The local chromosome 21 BCF header identifies the SHAPEIT5 product, 697 samples in the extracted panel, and GT and PP fields. These are file observations; they do not fix pilot participant selection or show that every base is callable.

(c) Catalogue. Contiguous ancestral C and G bases with verified orientation were paired in a seven-primate hg38-centered autosomal reconstruction. Of 13,743,967 candidate pairs, 3,064,551 had explicit archaic records at both bases and 3,004,026 qualified for comparison of the modern reference, Altai, Vindija, Chagyrskaya and Denisova. This selected comparison and the pilot donor-proxy set have different inclusion rules.

(d) Paired contrast. At a matched CpG in a carrier, the study recorded disruption on each homologue. On the shared eligible observations, introgressed disruption percentage minus opposite disruption percentage gives the difference in percentage points. The corrected three-way analysis also required an independent same-population control at that target. Repeated observations at one site are dependent. This contrast does not date introgression.

(e) Callability. The explicit-both-bases rule is documented for the archaic comparison; the archaic BCF header lacked per-sample callable masks. For modern HGDP haplotypes the supplied Methods do not identify per-person callable reference evidence or a singleton-inclusive source. Modern PP describes phasing confidence. The local upstream MAC≥2 filter can remove true singletons. O4 remains open. Ask Igor which modern source and per-sample coverage evidence are approved and available before counting reference positions or estimating disruption.


### November 21 · Tracts, rates and supporting literature

Skov's deposited hg38 HGDP and 1000 Genomes dataset is version 1.0.0. The deposit describes hap1 as the left allele and hap2 as the right allele in its own phased genotypes. Igor's comparison first reconciles these labels against the modern BCF. In the upstream implementation both bases of a one-based CpG pair must fit in a zero-based, end-exclusive interval after conversion. For example [100,110) includes one-based bases 101 through 110. This establishes the analysis convention. The dataset metadata itself labels start/end without stating their coordinate base. The upstream target comparison requires mean probability ≥0.95 and a resolved orientation. [Skov deposit](https://doi.org/10.5281/zenodo.14136628)

Slurm 28277654 compared all 4,808 supplied chromosome 21 concordance rows to their reconciled records. With three or more informative markers, at least 80% support preserves the original label, at most 20% flips it, and intermediate support is mixed. With fewer than three markers the assignment is insufficient. The reconciliation reproduced all rows. This checks implementation and indexing, not the biological accuracy of each tract.

Campbell et al. report a nucleotide-based SNV rate, derived using 12 CpG-context variants among 72 validated SNVs. The main text groups them by context and does not specify a transition-only numerator. This supports using the rate for all SNVs at CpG bases; a transition-only expectation would require a separately justified rate or fraction. [Primary paper, p. 1279](https://home.uchicago.edu/~/abney/abney_web/Publications_files/campbell2012a.pdf)

Iasi et al. report an extended period of gene flow 50,500–43,500 years ago. Sümer et al. estimate shared admixture 45,000–49,000 years ago using the Ranis genomes. These are distinct estimates. Briggs et al. is Nucleic Acids Research 38(6), e87. [Iasi](https://pmc.ncbi.nlm.nih.gov/articles/PMC12184710/) · [Sümer](https://doi.org/10.1038/s41586-024-08420-x) · [Briggs](https://doi.org/10.1093/nar/gkp1163)

Prüfer et al., Science 358, 655–658, present an internal numerical inconsistency. Their abstract gives 1.6 differences per 10,000 bases (0.00016), whereas the manuscript body states 0.000016. Do not use the order-of-magnitude comparison as settled or substitute either as a donor divergence rate. Keep donor-proxy divergence as a limitation. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6185897/)
