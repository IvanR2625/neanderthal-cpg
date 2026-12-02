#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --output=logs/dv006_remote_probe_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
url=https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/gVCFs/HGDP00511.hgdp_wgs.20190516.vcf.gz
mkdir -p data_work/DV006_probe
cd data_work/DV006_probe
bcftools view -r chr22:20000000-20100000 -Oz -o HGDP00511.probe.vcf.gz "$url"
bcftools index -t HGDP00511.probe.vcf.gz
bcftools view -H HGDP00511.probe.vcf.gz | wc -l
sha256sum HGDP00511.probe.vcf.gz
