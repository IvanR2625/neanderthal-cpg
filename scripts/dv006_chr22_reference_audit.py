"""Compare original REF to actual hg19/hg38 FASTAs; never require target CpG."""
import csv,gzip,json,os
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot'); results={};comp=str.maketrans('ACGT','TGCA')
with gzip.open(root/'data_raw/hg38_chr22.fa.gz','rt') as f:
 if next(f).strip()!='>chr22':raise ValueError('unexpected target contig')
 ref=''.join(x.strip().upper() for x in f)
for sample in ('Altai','Denisova','Vindija33.19','Chagyrskaya'):
 c=Counter()
 with gzip.open(root/f'data_work/DV006_archaic_{sample}_chr22.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   c['mapped_pairs']+=1; pos=int(r['hg38_C_1based'])
   for side,offset in (('C',0),('G',1)):
    source=r[f'{side}_ref'];target=ref[pos-1+offset];c['requested']+=1
    if source not in ('A','C','G','T'):c['source_missing_or_unassessable']+=1;continue
    c['source_assessable']+=1;c['source_ref_match']+=int(r[f'{side}_source_ref_match']=='1')
    if target not in ('A','C','G','T'):c['target_unassessable']+=1;continue
    c['target_assessable']+=1
    lifted=source if r['strand']=='+' else source.translate(comp)
    c['target_ref_match']+=int(lifted==target)
    if r[f'{side}_gq']=='.':c['missing_gq_assessable']+=1
 results[sample]=dict(c)
 results[sample]['source_fraction']=c['source_ref_match']/c['source_assessable'] if c['source_assessable'] else None
 results[sample]['target_fraction']=c['target_ref_match']/c['target_assessable'] if c['target_assessable'] else None
 print(sample,results[sample])
out=root/'results/tables/DV006_chr22_reference_audit.json';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
try:tmp.write_text(json.dumps(results,indent=2)+'\n');os.link(tmp,out)
finally:tmp.unlink(missing_ok=True)
for s,c in results.items():
 for k in ('source_fraction','target_fraction'):
  if c[k] is None or c[k]<0.999:raise SystemExit(f'STOP {s} {k}={c[k]}')
print('Pass among assessable records; missing and unassessable counts explicitly reported.')
