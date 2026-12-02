#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=36G
#SBATCH --output=logs/dv009_chr21_resume_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
original="$SCRATCH/homo_pilot_DV009/chr21_job28668669"
out="$SCRATCH/homo_pilot_DV009/chr21_retry_${SLURM_JOB_ID}"
panel=/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/chr21/original/hgdp1kgp_chr21.filtered.SNV_INDEL.phased.shapeit5.bcf
test -r "$panel" && test -r "$panel.csi"
mkdir "$out"
.venv/bin/python scripts/dv009_chromosome_worker.py --include-overlap-sensitivity --chrom 21 --input "$original/input" --output "$out" --source-manifest "$original/source_manifest.tsv"
cp "$original/source_manifest.tsv" "$out/source_manifest.tsv"
sha256sum "$panel" "$panel.csi" > "$out/phased_panel_sha256.txt"
.venv/bin/python scripts/dv009_validate_staged.py --chrom 21 --output "$out" --source-manifest "$original/source_manifest.tsv"
.venv/bin/python scripts/dv009_publish_checked.py "$out" "$PWD/data_work/DV009_autosomes/chr21"
