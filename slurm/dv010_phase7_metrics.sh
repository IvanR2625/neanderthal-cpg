#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv010_phase7_metrics_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
gate="results/tables/DV010_phase5_${1:?G1 job ID}/G1_feasibility.json"
status=$(.venv/bin/python -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' "$gate")
if [[ "$status" != EXPLORATORY_GO ]]; then
    printf 'Diagnostic metrics held by G1 status %s\n' "$status"
    exit 0
fi
.venv/bin/python scripts/dv010_phase7_metrics.py "results/tables/DV010_blocks_${2:?block job ID}.tsv.gz" "results/tables/DV010_phase7_metrics_${SLURM_JOB_ID}.json"
