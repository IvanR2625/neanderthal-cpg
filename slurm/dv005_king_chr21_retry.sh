#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --array=21
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/dv005_king_chr21_retry_%A_%a.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 plink/2.0.0-a.6.32
chr=${SLURM_ARRAY_TASK_ID}
bcf=/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/genomewide/hgdp1kgp_chr${chr}.filtered.SNV_INDEL.phased.shapeit5.bcf
if [[ "$chr" == 21 ]]; then
 bcf=/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/chr21/original/hgdp1kgp_chr21.filtered.SNV_INDEL.phased.shapeit5.bcf
fi
test -r "$bcf"
out=data_work/dv004_genome_chr${chr}
plink2 --bcf "$bcf" --keep data_work/dv004_candidates.keep --maf 0.05 --max-alleles 2 --snps-only just-acgt --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all --make-pgen --threads 4 --memory 14000 --out "$out"
plink2 --pfile "$out" --indep-pairwise 200kb 1 0.2 --threads 4 --memory 14000 --out "${out}_prune"
plink2 --pfile "$out" --extract "${out}_prune.prune.in" --make-pgen --threads 4 --memory 14000 --out "${out}_pruned"
