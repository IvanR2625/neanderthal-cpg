import csv,gzip,random
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
hca=[];ex=[]
with gzip.open(root/'results/tables/DV006_chr22_attribution.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['GQ30']=='HCA' and r['benchmark']=='0':hca.append(r)
  if r['GQ30']!='HCA' and r['benchmark']=='1':ex.append(r)
rng=random.Random(20261122)
out=root/'results/tables/DV006_handcheck_sample.tsv'
with out.open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['group','position','reference_status','benchmark','GQ30'],delimiter='\t',extrasaction='ignore');w.writeheader()
 for group,rows in [('HCA_outside_benchmark',rng.sample(hca,100)),('benchmark_excluded',rng.sample(ex,100))]:
  for r in rows:w.writerow({'group':group,**r})
print('Seed 20261122; sampled 100 per group; file',out)
