#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv010_block_inputs_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
report="$PWD/results/tables/DV010_phase5_${1:?G1 job ID required}/G1_feasibility.json"
status=$(.venv/bin/python -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' "$report")
if [[ "$status" != EXPLORATORY_GO ]]; then
    printf 'Phase 7 held by G1 status %s\n' "$status"
    exit 0
fi
.venv/bin/python scripts/dv010_block_inputs.py "$PWD" "$report" "results/tables/DV010_blocks_${SLURM_JOB_ID}.tsv.gz"
