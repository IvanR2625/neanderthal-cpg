#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv008_tract_partition_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python -m unittest discover -s scripts -p test_dv008_tract_rules.py
python scripts/dv008_prepare_tracts.py
