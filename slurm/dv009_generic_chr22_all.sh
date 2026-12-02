#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv009_generic_all_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
test -n "$sample"
out="data_work/DV009_generic_all_chr22_${sample}"
.venv/bin/python scripts/dv009_chromosome_position.py "$sample" 22 data_work/DV009_chr22_hca_intersection.tsv.gz data_raw/hg38_chr22.fa.gz "$out"
cmp "$out/chr22_position_${sample}.tsv" "results/tables/DV009v2_chr22_position_test_${sample}.tsv"
cmp "$out/chr22_summary_${sample}.tsv" "results/tables/DV009v2_chr22_position_summary_${sample}.tsv"
echo "full-file parity confirmed $sample"
