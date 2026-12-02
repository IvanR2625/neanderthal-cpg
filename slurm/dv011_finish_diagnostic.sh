#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/dv011_finish_diagnostic_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
out="results/tables/DV011_diagnostic_${SLURM_JOB_ID}"
mkdir "$out"
cp results/tables/DV011_diagnostic_28899171/strata.tsv "$out/strata.tsv"
cp results/tables/DV010_C3_autosomes.tsv "$out/C3_CpG_pairs.tsv"
.venv/bin/python scripts/dv011_label_sharing.py "$PWD" "$out/sharing.tsv"
.venv/bin/python scripts/dv011_summarize.py "$out"
