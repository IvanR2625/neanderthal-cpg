#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/dv004_king_genome_merge_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 plink/2.0.0-a.6.32
list=data_work/dv004_genome_merge_list.txt
: > "$list"
for chr in $(seq 1 22); do
 prefix=data_work/dv004_genome_chr${chr}_pruned
 test -s "${prefix}.pgen" && test -s "${prefix}.pvar" && test -s "${prefix}.psam"
 printf '%s\n' "$prefix" >> "$list"
done
plink2 --pmerge-list "$list" pfile --make-pgen --threads 4 --memory 14000 --out data_work/dv004_genome_merged
plink2 --pfile data_work/dv004_genome_merged --make-king-table --threads 4 --memory 14000 --out data_work/dv004_king_genome
