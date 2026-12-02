#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=02:00:00
#SBATCH --mem=6G
#SBATCH --output=logs/dv007_noncpg_test_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
python -m unittest discover -s scripts -p test_dv007_position_rules_v2.py
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
python scripts/dv007_chr22_noncpg_position_test.py "$sample"
