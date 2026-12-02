#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=1G
#SBATCH --output=logs/dv007_source_sizes_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv007_autosome_source_sizes.py
