#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv009_generic_noncpg_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
out="data_work/DV009_generic_noncpg_chr22_${sample}"
.venv/bin/python scripts/dv009_chromosome_noncpg_position.py "$sample" 22 data_work/DV009_chr22_noncpg_control.tsv.gz data_raw/hg38_chr22.fa.gz "$out"
cmp "$out/chr22_noncpg_position_${sample}.tsv" "results/tables/DV009_chr22_noncpg_test_${sample}.tsv"
cmp "$out/chr22_noncpg_summary_${sample}.tsv" "results/tables/DV009_chr22_noncpg_summary_${sample}.tsv"
echo "Control parity confirmed $sample"
