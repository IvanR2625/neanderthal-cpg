#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=12G
#SBATCH --output=logs/dv007_noncpg_candidates_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv007_chr22_noncpg_candidates.py
sha256sum data_work/DV007_chr22_noncpg_control.tsv.gz
