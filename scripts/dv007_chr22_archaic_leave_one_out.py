"""C3 chr22 test: each pair of intact Neanderthals, compare the third."""
import csv,gzip
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot');names=('Vindija33.19','Altai','Chagyrskaya');c={n:Counter() for n in names}
with gzip.open(root/'results/tables/DV006_chr22_attribution.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  states={n:r[f'GQ30_{n}'] for n in names}
  for target in names:
   pair=[n for n in names if n!=target]
   if all(states[n]=='intact' for n in pair):
    c[target]['pair_intact']+=1
    if states[target] in ('intact','nonintact'):
     c[target]['called']+=1;c[target]['nonintact']+=states[target]=='nonintact'
    else:c[target]['unknown']+=1
out=root/'results/tables/DV007_chr22_C3_test.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['target','pair_intact','called','unknown','nonintact','fraction_nonintact'])
 for name in names:
  v=c[name]
  if v['called']+v['unknown']!=v['pair_intact'] or v['nonintact']>v['called']:raise AssertionError('STOP C3 arithmetic')
  w.writerow([name,v['pair_intact'],v['called'],v['unknown'],v['nonintact'],v['nonintact']/v['called'] if v['called'] else 'NA'])
print('C3 chr22 site-level QC produced; genomewide C3 remains pending.')
