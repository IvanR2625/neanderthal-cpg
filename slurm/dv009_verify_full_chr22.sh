#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv009_verify_full_chr22_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
out=/scratch/rivan/homo_pilot_DV009_full_chr22_28584529
cmp <(gzip -dc "$out/chr22.hca_intersection.tsv.gz") <(gzip -dc data_work/DV009_chr22_hca_intersection.tsv.gz)
cmp <(gzip -dc "$out/chr22.noncpg_control.tsv.gz") <(gzip -dc data_work/DV009_chr22_noncpg_control.tsv.gz)
while IFS= read -r sample; do
 cmp "$out/modern_${sample}/chr22_position_${sample}.tsv" "results/tables/DV009v2_chr22_position_test_${sample}.tsv"
 cmp "$out/modern_${sample}/chr22_noncpg_position_${sample}.tsv" "results/tables/DV009_chr22_noncpg_test_${sample}.tsv"
done < <(.venv/bin/python -c 'import csv; print("\n".join(r["sample"] for r in csv.DictReader(open("results/tables/T2_pilot_individuals_genomewide.csv")) if r["selection_group"]!="Yoruba"))')
.venv/bin/python scripts/dv009_validate_staged.py --chrom 22 --output "$out" --source-manifest /scratch/rivan/homo_pilot_DV008_parity_28577144/manifest.tsv
echo 'Full chr22 staged output and integrity verified; scratch retained.'
