# Step 1.2 chromosome 21 table inspection

Reference: >chr21 length: 46709983

## HGDP_chr21_audit.tsv 

Data rows: 4 
Columns and inferred types:
 ND_type                 str
segments              int64
individuals           int64
mean_length         float64
mean_probability    float64

First five rows (all rows if fewer):
     ND_type  segments  individuals  mean_length  mean_probability
       Both       745          481     95263.09           0.86634
   Denisova      1565          348     64518.85           0.90975
Neanderthal      6702          823     61137.72           0.89211
       none      8407          825     28214.70           0.75913
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## HGDP_chr21_segment_overlap_audit.tsv 

Data rows: 3 
Columns and inferred types:
 metric      str
count     int64

First five rows (all rows if fewer):
                metric  count
individual_haplotypes   1650
       valid_segments  17325
 zero_length_excluded     94
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## HGDP_chr21_segments.tsv 

Data rows: 17419 
Columns and inferred types:
 name                    str
haplotype               str
pop                     str
region                  str
chrom                   str
start                 int64
end                   int64
mean_prob           float64
ND_type                 str
snps                  int64
admixpopvariants      int64
Altai                 int64
Vindija               int64
Denisova              int64
Chagyrskaya           int64
variants                str

First five rows (all rows if fewer):
      name haplotype    pop             region chrom    start      end  mean_prob     ND_type  snps  admixpopvariants  Altai  Vindija  Denisova  Chagyrskaya                                                                                                    variants
HGDP00001      hap1 Brahui CENTRAL_SOUTH_ASIA chr21 14393000 14418000    0.65026        none     7                 0      0        0         0            0                                              14393477,14396184,14398611,14410203,14412771,14417565,14418980
HGDP00001      hap1 Brahui CENTRAL_SOUTH_ASIA chr21 17686000 17718000    0.80906 Neanderthal     6                 5      5        5         0            5                                                       17690215,17692964,17696304,17699842,17711907,17716277
HGDP00001      hap1 Brahui CENTRAL_SOUTH_ASIA chr21 19479000 19513000    0.92400 Neanderthal    12                 6      6        6         0            2 19480932,19483754,19489272,19489463,19489655,19492840,19497400,19499251,19502878,19507122,19507128,19512012
HGDP00001      hap1 Brahui CENTRAL_SOUTH_ASIA chr21 20885000 20900000    0.87907        none     8                 0      0        0         0            0                                     20886937,20887176,20887335,20888134,20888897,20889014,20898265,20898431
HGDP00001      hap1 Brahui CENTRAL_SOUTH_ASIA chr21 23809000 23844000    0.85238        none     9                 0      0        0         0            0                            23809421,23817761,23817786,23822543,23833029,23833233,23839358,23842664,23843304
Chromosome labels: ['chr21']
start range: 13290000 46632000
end range: 13296000 46677000
Segment endpoints; base convention requires source documentation.
Build evidence: not independently stated in table header

## chr21_CG_introgression_overlap.tsv 

Data rows: 163244 
Columns and inferred types:
 chrom                       str
pos1                      int64
Neanderthal_haplotypes    int64
Denisova_haplotypes       int64
Both_haplotypes           int64
none_haplotypes           int64

First five rows (all rows if fewer):
 chrom     pos1  Neanderthal_haplotypes  Denisova_haplotypes  Both_haplotypes  none_haplotypes
chr21 13453332                       0                    0               85                0
chr21 13453333                       0                    0               85                0
chr21 13998330                       4                    7                1                9
chr21 14000188                       4                    7                1                8
chr21 14008532                       5                    7                1                7
Chromosome labels: ['chr21']
pos1 range: 13453332 46672989
Coordinate column labeled pos1. Reference comparison below.
Build evidence: not independently stated in table header

## chr21_CG_introgression_summary.tsv 

Data rows: 4 
Columns and inferred types:
 class                            str
segments                       int64
segments_prob_ge_0.90          int64
CG_sites_covered               int64
haplotype_site_observations    int64

First five rows (all rows if fewer):
       class  segments  segments_prob_ge_0.90  CG_sites_covered  haplotype_site_observations
Neanderthal      6691                   4172             83642                      2188623
   Denisova      1563                   1098             63817                       512592
       Both       744                    339             16276                       235655
       none      8327                   1580             77997                      1114354
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## chr21_corrected_introgression_CG_summary.tsv 

Data rows: 8 
Columns and inferred types:
 ancestry_class                                 str
threshold                                      str
CG_sites                                     int64
retained                                     int64
C_to_T                                       int64
C_to_A                                       int64
C_to_G                                       int64
substituted                                  int64
substitution_percent                       float64
haplotype_site_observations                  int64
haplotype_weighted_substitution_percent    float64

First five rows (all rows if fewer):
 ancestry_class threshold  CG_sites  retained  C_to_T  C_to_A  C_to_G  substituted  substitution_percent  haplotype_site_observations  haplotype_weighted_substitution_percent
   Neanderthal       all    200994    192967    7090     494     443         8027               3.99365                      5281610                                  4.16604
   Neanderthal high_conf    179488    172241    6413     440     394         7247               4.03760                      4246181                                  4.18913
      Denisova       all    141758    135861    5162     379     356         5897               4.15991                      1187257                                  3.83245
      Denisova high_conf    132676    127153    4829     355     339         5523               4.16277                      1019561                                  3.86411
          Both       all     38749     37191    1366     104      88         1558               4.02075                       864478                                  3.34445
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## chr21_full_CG_introgression.tsv.gz 

Data rows: 389764 
Columns and inferred types:
 chrom                                      str
pos1                                     int64
ancestral_5mer                             str
hg38_base                                  str
min_5mer_PP                            float64
Neanderthal_haplotypes                   int64
Denisova_haplotypes                      int64
Both_haplotypes                          int64
none_haplotypes                          int64
Neanderthal_haplotypes_prob_ge_0.90      int64
Denisova_haplotypes_prob_ge_0.90         int64
Both_haplotypes_prob_ge_0.90             int64
none_haplotypes_prob_ge_0.90             int64

First five rows (all rows if fewer):
 chrom    pos1 ancestral_5mer hg38_base  min_5mer_PP  Neanderthal_haplotypes  Denisova_haplotypes  Both_haplotypes  none_haplotypes  Neanderthal_haplotypes_prob_ge_0.90  Denisova_haplotypes_prob_ge_0.90  Both_haplotypes_prob_ge_0.90  none_haplotypes_prob_ge_0.90
chr21 5127718          GCCGC         C      1.00000                       0                    0                0                0                                    0                                 0                             0                             0
chr21 5127719          TGCGG         G      1.00000                       0                    0                0                0                                    0                                 0                             0                             0
chr21 5127734          ATCGC         C      0.99993                       0                    0                0                0                                    0                                 0                             0                             0
chr21 5127735          CGCGA         G      1.00000                       0                    0                0                0                                    0                                 0                             0                             0
chr21 5127736          CGCGC         C      1.00000                       0                    0                0                0                                    0                                 0                             0                             0
Chromosome labels: ['chr21']
pos1 range: 5127718 46672989
Coordinate column labeled pos1. Reference comparison below.
Build evidence: hg38_base column

## chr21_full_CG_introgression_summary.tsv 

Data rows: 17 
Columns and inferred types:
 metric      str
count     int64

First five rows (all rows if fewer):
                            metric  count
          Both_haplotype_site_obs 864478
Both_high_conf_haplotype_site_obs 493880
             Both_high_conf_sites  24735
                       Both_sites  38749
                       CG_centers 389764
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## chr21_introgression_CG_context_summary.tsv 

Data rows: 8 
Columns and inferred types:
 ancestry_class                              str
threshold                                   str
CG_sites                                  int64
ancestral_C_retained                      int64
ancestral_C_substituted                   int64
missing_or_ambiguous                      int64
retention_percent                       float64
haplotype_site_observations               int64
haplotype_weighted_retention_percent    float64

First five rows (all rows if fewer):
 ancestry_class threshold  CG_sites  ancestral_C_retained  ancestral_C_substituted  missing_or_ambiguous  retention_percent  haplotype_site_observations  haplotype_weighted_retention_percent
   Neanderthal       all    200994                 96752                   104242                     0            48.1368                      5281610                               48.0157
   Neanderthal high_conf    179488                 86350                    93138                     0            48.1091                      4246181                               48.0056
      Denisova       all    141758                 68246                    73512                     0            48.1426                      1187257                               48.2549
      Denisova high_conf    132676                 63869                    68807                     0            48.1391                      1019561                               48.2556
          Both       all     38749                 18651                    20098                     0            48.1329                       864478                               48.4540
Summary table: no genomic coordinate to test.
Build evidence: not independently stated in table header

## Reference test on first five explicitly reference-CG pairs

5127718 one-based: CG zero-based: GC
5127734 one-based: CG zero-based: GC
5127736 one-based: CG zero-based: GC
5218241 one-based: CG zero-based: GT
5218613 one-based: CG zero-based: GC

## Cross-check first five rows from each pos1 table

chr21_CG_introgression_overlap.tsv 13453332 one-based: CG zero-based: GC table hg38 base: unspecified
chr21_CG_introgression_overlap.tsv 13453333 one-based: GC zero-based: CA table hg38 base: unspecified
chr21_CG_introgression_overlap.tsv 13998330 one-based: GA zero-based: AA table hg38 base: unspecified
chr21_CG_introgression_overlap.tsv 14000188 one-based: CG zero-based: GA table hg38 base: unspecified
chr21_CG_introgression_overlap.tsv 14008532 one-based: AT zero-based: TC table hg38 base: unspecified
chr21_full_CG_introgression.tsv.gz 5127718 one-based: CG zero-based: GC table hg38 base: C
chr21_full_CG_introgression.tsv.gz 5127719 one-based: GC zero-based: CA table hg38 base: G
chr21_full_CG_introgression.tsv.gz 5127734 one-based: CG zero-based: GC table hg38 base: C
chr21_full_CG_introgression.tsv.gz 5127735 one-based: GC zero-based: CG table hg38 base: G
chr21_full_CG_introgression.tsv.gz 5127736 one-based: CG zero-based: GC table hg38 base: C
