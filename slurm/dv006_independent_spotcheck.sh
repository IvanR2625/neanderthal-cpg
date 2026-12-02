#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv006_independent_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools samtools
for assembly in hg19 hg38; do
 fa="data_work/DV006_${assembly}_chr22.fa"
 if [[ ! -e "$fa" ]]; then gzip -dc "data_raw/${assembly}_chr22.fa.gz" > "$fa.tmp"; mv "$fa.tmp" "$fa"; fi
 samtools faidx "$fa"
done
vcf=data_work/DV006_Chagyrskaya_chr22.bgz.vcf.gz
if [[ ! -e "$vcf" ]]; then
 gzip -dc data_raw/DV003_chr22/Chagyrskaya/VCF/chr22.noRB.vcf.gz | bgzip -c > "$vcf.tmp"
 mv "$vcf.tmp" "$vcf"
fi
tabix -f -p vcf "$vcf"
python scripts/dv006_independent_spotcheck.py
