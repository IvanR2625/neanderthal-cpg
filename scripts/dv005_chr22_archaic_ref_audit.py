"""Check source and lifted target REF agreement; no genotype or outcome filtering."""
import csv,gzip,json,os
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot'); results={}
comp=str.maketrans('ACGT','TGCA')
for sample in ('Altai','Denisova','Vindija33.19','Chagyrskaya'):
 c=Counter()
 with gzip.open(root/f'data_work/DV005_archaic_{sample}_chr22.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   c['mapped_pairs']+=1
   for side,target in (('C','C'),('G','G')):
    src=r[f'{side}_ref']; c['requested_positions']+=1
    if src not in ('A','C','G','T'): c['missing_or_unassessable']+=1; continue
    c['assessable']+=1
    c['source_ref_match']+=int(r[f'{side}_source_ref_match']=='1')
    lifted=src if r['strand']=='+' else src.translate(comp)
    c['target_ref_match']+=int(lifted==target)
    if r[f'{side}_gq']=='.': c['missing_gq_assessable']+=1
 results[sample]=dict(c)
 for key in ('source_ref_match','target_ref_match'):
  den=c['assessable']; results[sample][key+'_fraction']=c[key]/den if den else None
 print(sample,results[sample])
out=root/'results/tables/DV005_chr22_reference_audit.json';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
try:
 tmp.write_text(json.dumps(results,indent=2)+'\n');os.link(tmp,out)
finally:tmp.unlink(missing_ok=True)
for sample,c in results.items():
 for key in ('source_ref_match_fraction','target_ref_match_fraction'):
  if c[key] is None or c[key]<0.999:
   raise SystemExit(f'STOP: {sample} {key} {c[key]} below 99.9% or unavailable')
print('Reference agreement check passes among assessable source records; missing records excluded from denominator and reported.')
