#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv007_C3_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv007_chr22_archaic_leave_one_out.py
