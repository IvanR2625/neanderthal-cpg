#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=04:00:00
#SBATCH --mem=12G
#SBATCH --output=logs/dv008_chr22_d4_parity_%j.out
set -euo pipefail
cd /project/6033734/homo_pilot
: "${SCRATCH:?}"
work="$SCRATCH/homo_pilot_DV008_parity_${SLURM_JOB_ID}"
mkdir -p "$work/input" "$work/output"
base="$PWD/data_raw/DV003_chr22"
for n in Altai Denisova Vindija33.19; do
 ln -s "$base/Vindija/VCF/$n/chr22_mq25_mapab100.vcf.gz" "$work/input/$n.vcf.gz"
 ln -s "$base/Vindija/FilterBed/$n/chr22_mask.bed.gz" "$work/input/$n.mask.bed.gz"
done
ln -s "$base/Chagyrskaya/VCF/chr22.noRB.vcf.gz" "$work/input/Chagyrskaya.vcf.gz"
ln -s "$base/Chagyrskaya/FilterBed/chr22_mask.bed.gz" "$work/input/Chagyrskaya.mask.bed.gz"
ln -s "$PWD/data_raw/hg19_chr22.fa.gz" "$work/input/hg19.fa.gz"
ln -s "$PWD/data_raw/hg38_chr22.fa.gz" "$work/input/hg38.fa.gz"
python - "$work" <<'PY'
import csv,hashlib,sys
from pathlib import Path
root=Path(sys.argv[1]); files=sorted((root/'input').iterdir())
with (root/'manifest.tsv').open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['local_name','url','sha256','bytes','UTC_download_time'])
 for path in files:
  h=hashlib.sha256()
  with path.open('rb') as s:
   for block in iter(lambda:s.read(1024*1024),b''):h.update(block)
  name=path.name
  if name.startswith('hg'):
   url=f'https://hgdownload.soe.ucsc.edu/goldenPath/{name[:4]}/chromosomes/chr22.fa.gz'
  else:
   genome=name.split('.')[0]; ismask='.mask.' in name
   if genome=='Chagyrskaya':rel='Chagyrskaya/FilterBed/chr22_mask.bed.gz' if ismask else 'Chagyrskaya/VCF/chr22.noRB.vcf.gz'
   else:rel=f'Vindija/FilterBed/{genome}/chr22_mask.bed.gz' if ismask else f'Vindija/VCF/{genome}/chr22_mq25_mapab100.vcf.gz'
   url='https://ftp.eva.mpg.de/neandertal/'+rel
  w.writerow([name,url,h.hexdigest(),path.stat().st_size,'existing_source_acquisition_date_in_project_log'])
PY
python -m unittest discover -s scripts -p test_dv008_autosome_d4.py
python scripts/dv008_autosome_d4.py --chrom 22 --input "$work/input" --output "$work/output" --source-manifest "$work/manifest.tsv" --catalogue /project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG/chr22_unique_ancestral_CG.tsv.gz --chain /project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz
python scripts/dv008_compare_chr22_d4.py "$work/output/chr22.d4_status.tsv.gz"
printf 'Scratch retained for review: %s\n' "$work"
