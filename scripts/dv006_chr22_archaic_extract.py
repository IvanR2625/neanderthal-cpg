"""Extract source-genotype evidence for mapped chr22 CpG pairs, without classifying.

Retains missing/ambiguous records and original GT/GQ/REF/ALT. No biological
classification, outcome filtering, or handling of reference disagreement is done.
"""
import csv,gzip,os,sys
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot'); sample=sys.argv[1]
files={
'Altai':('Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Altai/chr22_mask.bed.gz'),
'Denisova':('Vindija/VCF/Denisova/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Denisova/chr22_mask.bed.gz'),
'Vindija33.19':('Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz'),
'Chagyrskaya':('Chagyrskaya/VCF/chr22.noRB.vcf.gz','Chagyrskaya/FilterBed/chr22_mask.bed.gz')}
vcf,bed=(root/'data_raw/DV003_chr22'/x for x in files[sample])
with gzip.open(root/'data_raw/hg19_chr22.fa.gz','rt') as f:
 assert next(f).strip()=='>chr22'; ref=''.join(x.strip().upper() for x in f)
mask=bytearray(len(ref))
with gzip.open(bed,'rt') as f:
 for line in f:
  chrom,start,end,*_=line.split();start=int(start);end=int(end)
  if chrom not in ('22','chr22') or not 0<=start<=end<=len(ref):raise ValueError('Invalid BED interval')
  mask[start:end]=b'\x01'*(end-start)
rows=[]; requested=set()
with gzip.open(root/'data_work/DV006_chr22_pair_mapping.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['mapping_status']=='unique_adjacent':
   a=int(r['hg19_for_C_1based']);b=int(r['hg19_for_G_1based'])
   rows.append((int(r['hg38_C_1based']),a,b,r['strand']))
   requested.add(a);requested.add(b)
records={}; counts=Counter()
with gzip.open(vcf,'rt') as f:
 for line in f:
  if line.startswith('#'):continue
  p=line.rstrip('\n').split('\t');pos=int(p[1])
  if pos not in requested:continue
  if pos in records:raise ValueError(f'Duplicate source VCF position {pos}')
  if len(p)<10:raise ValueError('No sample genotype')
  fmt=dict(zip(p[8].split(':'),p[9].split(':')))
  vcf_ref=p[3].upper(); match= len(vcf_ref)==1 and 1<=pos<=len(ref) and vcf_ref==ref[pos-1]
  records[pos]=(str(int(bool(mask[pos-1]))),vcf_ref,p[4],fmt.get('GT','.'),fmt.get('GQ','.'),str(int(match)))
  counts['source_records']+=1;counts['reference_match']+=match
out=root/f'data_work/DV006_archaic_{sample}_chr22.tsv.gz';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
try:
 with gzip.open(tmp,'wt',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n')
  fields=['mask','ref','alt','gt','gq','source_ref_match']
  w.writerow(['hg38_C_1based','hg19_for_C_1based','hg19_for_G_1based','strand']+[f'C_{x}' for x in fields]+[f'G_{x}' for x in fields])
  for hg38,a,b,strand in rows:
   missing_a=(str(int(bool(mask[a-1]))),'.','.','.','.','0')
   missing_b=(str(int(bool(mask[b-1]))),'.','.','.','.','0')
   w.writerow([hg38,a,b,strand,*records.get(a,missing_a),*records.get(b,missing_b)])
 os.link(tmp,out)
finally:tmp.unlink(missing_ok=True)
counts['mapped_pairs']=len(rows);counts['requested_positions']=len(requested);counts['missing_records']=len(requested)-len(records)
print(sample,dict(counts),'Evidence only; no genotype eligibility, target reference or biological result assessed.')
