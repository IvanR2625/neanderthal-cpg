#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=1-15%4
#SBATCH --time=01:00:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv006_phased_subset_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
sample=$(awk -F, 'NR>1 && $3 != "Yoruba" {print $1}' results/tables/T2_pilot_individuals_genomewide.csv | sed -n "${SLURM_ARRAY_TASK_ID}p")
python scripts/dv006_chr22_regions.py "$sample"
regions="data_work/DV006_regions_${sample}.tsv"
if [[ ! -s "$regions" ]]; then echo 'No eligible chr22 tract positions for this sample'; exit 0; fi
source=/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/genomewide/hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf
out="data_work/DV006_phased_${sample}.bcf"
[[ ! -e "$out" ]]
bcftools view -R "$regions" -s "$sample" -Ob -o "$out" "$source"
bcftools index "$out"
bcftools query -l "$out"
sha256sum "$out" "$out.csi"
