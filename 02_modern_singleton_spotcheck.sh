#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:05:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
module load StdEnv/2023 bcftools/1.22
file=/project/def-vasilisa/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes/genomewide/hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf
echo "Source $file. chr22:20000001-21000000; biallelic SNVs; full panel; counts recalculated from GT."
bcftools view -r chr22:20000001-21000000 -m2 -M2 -v snps -Ou "$file" |
  bcftools +fill-tags -Ou -- -t AC,AN |
  bcftools query -f '%AC\t%AN\n' |
  awk '{n++; if ($1 !~ /^[0-9]+$/ || $2 !~ /^[0-9]+$/ || $2==0 || $1>$2){bad++; next} minor=($1 < $2-$1 ? $1 : $2-$1); if (minor==1) one++; if (minor==0) zero++} END{print "records",n,"invalid",bad+0,"MAC_zero",zero+0,"MAC_one",one+0; if(!n || bad) exit 1}'
