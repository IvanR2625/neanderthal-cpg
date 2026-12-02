#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv006_attribution_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python -m unittest discover -s scripts -p test_dv006_d4_rules.py
python scripts/dv006_attribution.py
sha256sum results/tables/DV006_chr22_attribution.tsv.gz results/tables/DV006_chr22_attribution_counts.json
