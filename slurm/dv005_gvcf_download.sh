#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%3
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=logs/dv005_gvcf_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
[[ "$sample" =~ ^HGDP[0-9]+$ ]]
base=https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/gVCFs
mkdir -p data_raw/DV005_gvcf
for suffix in vcf.gz.tbi vcf.gz; do
 file="${sample}.hgdp_wgs.20190516.${suffix}"
 if [[ ! -e data_raw/DV005_gvcf/$file ]]; then
  curl --fail --show-error --location --retry 4 --continue-at - --output "data_raw/DV005_gvcf/$file.part" "$base/$file"
  mv "data_raw/DV005_gvcf/$file.part" "data_raw/DV005_gvcf/$file"
 fi
 sha256sum "data_raw/DV005_gvcf/$file"
done
gzip -t "data_raw/DV005_gvcf/${sample}.hgdp_wgs.20190516.vcf.gz"
printf 'Verified gzip integrity for %s\n' "$sample"
