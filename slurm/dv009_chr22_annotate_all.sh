#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv009_annotate_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
sample=$(.venv/bin/python -c 'import csv,os; a=[r["sample"] for r in csv.DictReader(open("results/tables/T2_pilot_individuals_genomewide.csv")) if r["selection_group"]!="Yoruba"];print(a[int(os.environ["SLURM_ARRAY_TASK_ID"])-1])')
root=/scratch/rivan/homo_pilot_DV009_full_chr22_v2_28592114
out="$root/modern_${sample}"
.venv/bin/python scripts/dv009_annotate_events.py "$out/chr22_position_${sample}.tsv" "$out/chr22_events_${sample}.tsv"
.venv/bin/python scripts/dv009_annotate_events.py "$out/chr22_noncpg_position_${sample}.tsv" "$out/chr22_noncpg_events_${sample}.tsv"
