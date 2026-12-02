#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=12G
#SBATCH --output=logs/dv009_generic_control_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
python scripts/dv009_chromosome_noncpg_candidates.py 22 /scratch/rivan/homo_pilot_DV008_parity_28577144/input data_work/DV009_chr22_hca_intersection.tsv.gz data_work/DV009_generic_chr22_noncpg_control.tsv.gz
cmp <(gzip -dc data_work/DV009_chr22_noncpg_control.tsv.gz) <(gzip -dc data_work/DV009_generic_chr22_noncpg_control.tsv.gz)
echo 'Control candidate parity passed'
