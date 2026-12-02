#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=logs/dv009_evidence_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
module load StdEnv/2023 bcftools
out=data_work/DV009_chr22_evidence_check
.venv/bin/python scripts/dv009_chromosome_position_v2.py HGDP00511 22 data_work/DV009_chr22_hca_intersection.tsv.gz data_raw/hg38_chr22.fa.gz "$out"
.venv/bin/python scripts/dv009_chromosome_noncpg_position_v2.py HGDP00511 22 data_work/DV009_chr22_noncpg_control.tsv.gz data_raw/hg38_chr22.fa.gz "$out"
cut -f1-11 "$out/chr22_position_HGDP00511.tsv" | cmp - results/tables/DV009v2_chr22_position_test_HGDP00511.tsv
cut -f1-11 "$out/chr22_noncpg_position_HGDP00511.tsv" | cmp - results/tables/DV009_chr22_noncpg_test_HGDP00511.tsv
.venv/bin/python - "$out" <<'PY'
import csv,json,sys
from pathlib import Path
p=Path(sys.argv[1])
for file in p.glob('*position*.tsv'):
 with file.open() as f:
  for row in csv.DictReader(f,delimiter='\t'):
   assert isinstance(json.loads(row['gvcf_evidence_json']),dict)
   assert isinstance(json.loads(row['panel_evidence_json']),list)
 print('Evidence validated:',file)
PY
