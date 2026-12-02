#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%3
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=logs/dv005_extract_chr22_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
[[ "$sample" =~ ^HGDP[0-9]+$ ]]
src="data_raw/DV005_gvcf/${sample}.hgdp_wgs.20190516.vcf.gz"
out="data_work/DV005_chr22_gvcf/${sample}.chr22.vcf.gz"
mkdir -p data_work/DV005_chr22_gvcf
[[ -s "$src" && -s "$src.tbi" && ! -e "$out" ]]
bcftools --version | head -1
bcftools view -r chr22 -Oz -o "$out.partial" "$src"
bcftools index -t "$out.partial"
mv "$out.partial" "$out"
mv "$out.partial.tbi" "$out.tbi"
sha256sum "$out" "$out.tbi"
bcftools query -l "$out"
bcftools view -h "$out" | grep -E '^##(contig=<ID=chr22[,>]|FORMAT=<ID=(GT|GQ)[,>]|INFO=<ID=END[,>])' || true
