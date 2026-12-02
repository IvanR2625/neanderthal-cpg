#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --output=logs/dv004_king_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 plink/2.0.0-a.6.32
bcf=/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/genomewide/hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf
plink2 --version
plink2 --pfile data_work/dv004_common_chr22 --indep-pairwise 200kb 1 0.2 --threads 4 --out data_work/dv004_prune_chr22
plink2 --pfile data_work/dv004_common_chr22 --extract data_work/dv004_prune_chr22.prune.in --make-king-table --threads 4 --out data_work/dv004_king_chr22
