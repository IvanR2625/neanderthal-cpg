#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv010_audit_opposite_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
.venv/bin/python scripts/dv010_audit_opposite.py "$PWD" "results/tables/DV010_opposite_audit_${SLURM_JOB_ID}.json"
