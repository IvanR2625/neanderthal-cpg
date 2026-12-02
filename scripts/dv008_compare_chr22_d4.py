"""Compare staged generic D4 output against the previously verified chr22 run."""
import csv,gzip,itertools,json,sys
from collections import Counter
from pathlib import Path
staged=Path(sys.argv[1]);root=Path('/project/6033734/homo_pilot');prior=root/'results/tables/DV006_chr22_attribution.tsv.gz'
cols=('reference_status','GQ30','GQ20','GQ40','mask_only','GQ30_Vindija33.19','GQ30_Altai','GQ30_Chagyrskaya','GQ30_Denisova')
counts=Counter();examples=[]
with gzip.open(staged,'rt') as a,gzip.open(prior,'rt') as b:
 for x,y in itertools.zip_longest(csv.DictReader(a,delimiter='\t'),csv.DictReader(b,delimiter='\t')):
  if x is None or y is None:raise ValueError('STOP unequal row counts')
  counts['rows']+=1
  if x['position']!=y['position']:
   counts['position_mismatch']+=1
   if len(examples)<10:examples.append(('position',x['position'],y['position']))
  for c in cols:
   if x[c]!=y[c]:
    counts[c+'_mismatch']+=1
    if len(examples)<10:examples.append((x['position'],c,x[c],y[c]))
report=root/'results/tables/DV008_chr22_d4_parity.json'
with report.open('x') as f:json.dump({'counts':dict(counts),'examples':examples,'method':'full row-by-row parity with DV006 chr22'},f,indent=2);f.write('\n')
print(dict(counts),'examples',examples)
if counts['rows']!=285178 or any(v for k,v in counts.items() if k!='rows'):raise SystemExit('STOP: generic chr22 D4 differs from validated reference')
