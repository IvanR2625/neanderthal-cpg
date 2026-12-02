#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv009_catalogue_g1_bound_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
.venv/bin/python scripts/dv009_catalogue_g1_bound.py results/tables/DV009_G1_catalogue_upper_bound.tsv
