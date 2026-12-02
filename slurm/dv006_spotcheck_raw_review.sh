#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv006_raw_review_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools samtools
python scripts/dv006_spotcheck_raw_review.py
