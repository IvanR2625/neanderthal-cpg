#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:10:00
#SBATCH --mem=1G
#SBATCH --output=logs/dv005_freeze_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv005_freeze_cohort.py
