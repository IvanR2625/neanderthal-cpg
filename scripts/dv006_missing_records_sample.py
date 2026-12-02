"""Sample 100 missing source positions per genome, count FilterBed inclusion."""
import csv,gzip,random,json,os
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base=root/'data_raw/DV003_chr22'
beds={'Altai':'Vindija/FilterBed/Altai/chr22_mask.bed.gz','Denisova':'Vindija/FilterBed/Denisova/chr22_mask.bed.gz','Vindija33.19':'Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz','Chagyrskaya':'Chagyrskaya/FilterBed/chr22_mask.bed.gz'}
output=root/'results/tables/DV006_missing_record_sample.tsv';temp=Path(str(output)+'.tmp')
if output.exists() or temp.exists():raise FileExistsError(output)
try:
 with temp.open('w',newline='') as out:
  w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['genome','hg19_position_1based','inside_filterbed'])
  for i,(name,path) in enumerate(beds.items()):
   mask=bytearray(51304566)
   with gzip.open(base/path,'rt') as f:
    for line in f:
     chrom,a,b,*_=line.split();a=int(a);b=int(b)
     if chrom not in ('chr22','22') or not 0<=a<=b<=len(mask):raise ValueError('invalid BED')
     mask[a:b]=b'\1'*(b-a)
   missing=set()
   with gzip.open(root/f'data_work/DV005_archaic_{name}_chr22.tsv.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
     for side in ('C','G'):
      if r[side+'_ref']=='.':missing.add(int(r['hg19_for_'+side+'_1based']))
   chosen=random.Random(20261122+i).sample(sorted(missing),100)
   inside=sum(mask[p-1] for p in chosen)
   for p in chosen:w.writerow([name,p,mask[p-1]])
   print(name,'missing positions',len(missing),'inside mask',inside,'of 100')
 os.link(temp,output)
finally:temp.unlink(missing_ok=True)
