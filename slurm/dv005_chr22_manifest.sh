#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=1G
#SBATCH --output=logs/dv005_chr22_manifest_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
out=logs/DV005_chr22_input_sha256.tsv
[[ ! -e "$out" ]]
sha256sum data_raw/hg19_chr22.fa.gz data_raw/hg38_chr22.fa.gz /project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz data_raw/DV003_chr22/Vindija/VCF/{Altai,Denisova,Vindija33.19}/chr22_mq25_mapab100.vcf.gz data_raw/DV003_chr22/Vindija/FilterBed/{Altai,Denisova,Vindija33.19}/chr22_mask.bed.gz data_raw/DV003_chr22/Chagyrskaya/VCF/chr22.noRB.vcf.gz data_raw/DV003_chr22/Chagyrskaya/FilterBed/chr22_mask.bed.gz > "$out.tmp"
mv "$out.tmp" "$out"
cat "$out"
