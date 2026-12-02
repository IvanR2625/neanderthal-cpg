#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=logs/dv005_pair_mapping_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv005_chr22_pair_mapping.py
sha256sum data_work/DV005_chr22_pair_mapping.tsv.gz
