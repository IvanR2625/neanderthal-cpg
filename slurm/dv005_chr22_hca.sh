#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv005_hca_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv005_chr22_hca.py
sha256sum data_work/DV005_chr22_hca_test.tsv.gz
