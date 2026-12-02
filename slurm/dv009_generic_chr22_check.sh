#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv009_generic_chr22_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
.venv/bin/python scripts/dv009_chromosome_position.py HGDP00511 22 data_work/DV009_chr22_hca_intersection.tsv.gz data_raw/hg38_chr22.fa.gz data_work/DV009_generic_chr22_test
cmp data_work/DV009_generic_chr22_test/chr22_position_HGDP00511.tsv results/tables/DV009v2_chr22_position_test_HGDP00511.tsv
cmp data_work/DV009_generic_chr22_test/chr22_summary_HGDP00511.tsv results/tables/DV009v2_chr22_position_summary_HGDP00511.tsv
echo 'Generic full-file and chr22-extract outputs match.'
