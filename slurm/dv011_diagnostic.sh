#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/dv011_diagnostic_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
out="results/tables/DV011_diagnostic_${SLURM_JOB_ID}"
mkdir "$out"
.venv/bin/python scripts/dv011_diagnostic_strata.py "$PWD" "$out/strata.tsv"
.venv/bin/python scripts/dv011_label_sharing.py "$PWD" "$out/sharing.tsv"
cp results/tables/DV010_C3_autosomes.tsv "$out/C3_CpG_pairs.tsv"
