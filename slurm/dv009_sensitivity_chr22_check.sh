#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=12G
#SBATCH --output=logs/dv009_sensitivity_chr22_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
out="$SCRATCH/homo_pilot_DV009_sensitivity_chr22_${SLURM_JOB_ID}"
mkdir "$out"
python scripts/dv009_intersect_hca.py --chrom 22 --hca /scratch/rivan/homo_pilot_DV009_full_chr22_v2_28592114/chr22.d4_status.tsv.gz --intervals data_work/DV008_partitioned_tracts.tsv --output "$out/pairs.tsv.gz"
cmp <(gzip -dc "$out/pairs.tsv.gz") <(gzip -dc data_work/DV009_chr22_hca_intersection.tsv.gz)
python scripts/dv009_chromosome_noncpg_candidates.py 22 /scratch/rivan/homo_pilot_DV008_parity_28577144/input "$out/pairs.tsv.gz" "$out/controls.tsv.gz" data_work/DV008_partitioned_tracts.tsv
cmp <(gzip -dc "$out/controls.tsv.gz") <(gzip -dc data_work/DV009_chr22_noncpg_control.tsv.gz)
printf 'Sensitivity path matched primary, as expected: chr22 has zero DV009 intervals. %s\n' "$out"
