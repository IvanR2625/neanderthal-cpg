#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:20:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv007_examples_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
python scripts/dv007_chr22_five_examples.py
