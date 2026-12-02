#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=3G
#SBATCH --output=logs/dv008_tract_validate_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv008_validate_tract_partition.py
