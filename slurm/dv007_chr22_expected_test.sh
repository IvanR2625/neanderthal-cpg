#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:10:00
#SBATCH --mem=1G
#SBATCH --output=logs/dv007_expected_test_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv007_chr22_expected_test.py
