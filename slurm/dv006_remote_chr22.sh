#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%3
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=logs/dv006_remote_chr22_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
[[ "$sample" =~ ^HGDP[0-9]+$ ]]
base=https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/gVCFs
url="$base/${sample}.hgdp_wgs.20190516.vcf.gz"
mkdir -p data_work/DV006_remote_extract
cd data_work/DV006_remote_extract
out="${sample}.chr22.vcf.gz"
[[ ! -e "$out" && ! -e "$out.tmp" ]]
bcftools view -r chr22 -Oz -o "$out.tmp" "$url"
bcftools index -t "$out.tmp"
mv "$out.tmp" "$out"
mv "$out.tmp.tbi" "$out.tbi"
sha256sum "$out" "$out.tbi" "${sample}.hgdp_wgs.20190516.vcf.gz.tbi"
bcftools query -l "$out"
printf 'Source: %s\n' "$url"
