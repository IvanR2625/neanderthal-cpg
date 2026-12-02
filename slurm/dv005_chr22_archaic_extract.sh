#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-4%4
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --output=logs/dv005_archaic_extract_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
samples=(Altai Denisova Vindija33.19 Chagyrskaya)
sample=${samples[$((SLURM_ARRAY_TASK_ID-1))]}
python scripts/dv005_chr22_archaic_extract.py "$sample"
sha256sum "data_work/DV005_archaic_${sample}_chr22.tsv.gz"
