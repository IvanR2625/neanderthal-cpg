#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv006_callability_v2_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
python scripts/dv006_chr22_gvcf_callability_v2.py "$sample"
