#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=08:00:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/dv009_full_chr22_v2_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
source_dir=/scratch/rivan/homo_pilot_DV008_parity_28577144
out="$SCRATCH/homo_pilot_DV009_full_chr22_v2_${SLURM_JOB_ID}"
mkdir "$out"
.venv/bin/python scripts/dv009_chromosome_worker.py --chrom 22 --input "$source_dir/input" --source-manifest "$source_dir/manifest.tsv" --output "$out"
cmp <(gzip -dc "$out/chr22.hca_intersection.tsv.gz") <(gzip -dc data_work/DV009_chr22_hca_intersection.tsv.gz)
cmp <(gzip -dc "$out/chr22.noncpg_control.tsv.gz") <(gzip -dc data_work/DV009_chr22_noncpg_control.tsv.gz)
while IFS= read -r sample; do
 cut -f1-11 "$out/modern_${sample}/chr22_position_${sample}.tsv" | cmp - "results/tables/DV009v2_chr22_position_test_${sample}.tsv"
 cut -f1-11 "$out/modern_${sample}/chr22_noncpg_position_${sample}.tsv" | cmp - "results/tables/DV009_chr22_noncpg_test_${sample}.tsv"
done < <(.venv/bin/python -c 'import csv; print("\n".join(r["sample"] for r in csv.DictReader(open("results/tables/T2_pilot_individuals_genomewide.csv")) if r["selection_group"]!="Yoruba"))')
.venv/bin/python scripts/dv009_validate_staged.py --chrom 22 --output "$out" --source-manifest "$source_dir/manifest.tsv"
printf 'Full chr22 staged output matched; retained at %s\n' "$out"
