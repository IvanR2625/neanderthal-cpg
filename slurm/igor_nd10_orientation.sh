#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/igor_nd10_orientation_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
.venv/bin/python scripts/igor_nd10_orientation.py "$PWD" "results/tables/igor_nd10_orientation_${SLURM_JOB_ID}.tsv"
