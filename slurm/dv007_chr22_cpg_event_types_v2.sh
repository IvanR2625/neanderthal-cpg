#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=3G
#SBATCH --output=logs/dv007_event_types_v2_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
python scripts/dv007_chr22_cpg_event_types_v2.py
