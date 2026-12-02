#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=3G
#SBATCH --output=logs/dv009v2_chr22_position_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
test -n "$sample"
.venv/bin/python scripts/dv009_chr22_position_test_v2.py "$sample"
