#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:20:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv007_estimator_sim_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
/project/6033734/homo_pilot/.venv/bin/python -m unittest discover -s scripts -p test_dv007_estimators.py
/project/6033734/homo_pilot/.venv/bin/python scripts/dv007_estimator_simulation.py
