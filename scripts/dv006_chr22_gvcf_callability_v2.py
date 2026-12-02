"""Record gVCF evidence at tract/HCA positions; no phased allele classification."""
import csv,gzip,math,sys
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1]; positions=set()
with gzip.open(root/'data_work/DV006_chr22_tract_hca_test.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['sample']==sample:
   p=int(r['hg38_C_1based']);positions.update((p,p+1))
wanted=sorted(positions);results={};i=0
if wanted:
 with gzip.open(root/f'data_work/DV006_remote_extract/{sample}.chr22.vcf.gz','rt') as f:
  for line in f:
   if line.startswith('#'):continue
   p=line.rstrip('\n').split('\t');start=int(p[1]);info=dict(x.split('=',1) if '=' in x else (x,'') for x in p[7].split(';'));end=int(info.get('END',start))
   while i<len(wanted) and wanted[i]<start:results[wanted[i]]=('no_record','.','.','.','.','.','.');i+=1
   while i<len(wanted) and start<=wanted[i]<=end:
    fmt=dict(zip(p[8].split(':'),p[9].split(':')));gt=fmt.get('GT','.');gq=fmt.get('GQ','.')
    try:q=float(gq)
    except ValueError:q=float('nan')
    if '.' in gt:status='missing_genotype'
    elif not math.isfinite(q) or q<30:status='low_or_missing_gq'
    else:status='gq30_record'
    results[wanted[i]]=(status,gt,gq,p[3],p[4],start,end);i+=1
   if i==len(wanted):break
while i<len(wanted):results[wanted[i]]=('no_record','.','.','.','.','.','.');i+=1
out=root/f'data_work/DV006_chr22_callability_v2_{sample}.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['position','evidence_status','GT','GQ','record_REF','record_ALT','record_POS','record_END'])
 for p in wanted:w.writerow([p,*results[p]])
print(sample,'requested',len(wanted),'evidence statuses',dict(Counter(v[0] for v in results.values())))
print('Evidence only; variant/phase resolution, overlap and REF checks remain required.')
