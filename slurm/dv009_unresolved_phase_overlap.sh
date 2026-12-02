#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv009_phase_overlap_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv009_unresolved_phase_overlap.py
