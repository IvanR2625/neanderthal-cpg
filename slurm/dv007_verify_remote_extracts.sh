#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv007_extract_verify_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
s=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
a="data_work/DV006_remote_extract/${s}.chr22.vcf.gz"
b="data_work/DV005_chr22_gvcf/${s}.chr22.vcf.gz"
h1=$(bcftools view -H "$a" | sha256sum | cut -d " " -f 1)
h2=$(bcftools view -H "$b" | sha256sum | cut -d " " -f 1)
printf '%s remote %s full-download %s\n' "$s" "$h1" "$h2"
[[ "$h1" == "$h2" ]] || { echo 'STOP: extracted records differ'; exit 1; }
