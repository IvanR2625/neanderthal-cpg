#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv009_overlap_scope_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv009_overlap_catalogue_scope.py
