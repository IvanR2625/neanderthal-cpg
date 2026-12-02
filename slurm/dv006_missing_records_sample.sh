#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv006_missing_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv006_missing_records_sample.py
