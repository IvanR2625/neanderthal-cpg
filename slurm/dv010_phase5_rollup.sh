#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv010_phase5_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
.venv/bin/python scripts/dv009_phase5_rollup.py "$PWD" "results/tables/DV010_phase5_${SLURM_JOB_ID}"
