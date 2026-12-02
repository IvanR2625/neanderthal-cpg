#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv009_mask_g1_bound_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
.venv/bin/python scripts/dv009_mask_g1_bound.py results/tables/DV009_G1_mask_upper_bound.tsv "$SCRATCH/homo_pilot_DV009_mask_bound_${SLURM_JOB_ID}"
