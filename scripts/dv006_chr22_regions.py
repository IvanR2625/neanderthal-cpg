import csv,gzip,sys
from pathlib import Path
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1];p=set()
with gzip.open(root/'data_work/DV006_chr22_tract_hca_test.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['sample']==sample:
   x=int(r['hg38_C_1based']);p.update((x,x+1))
out=root/f'data_work/DV006_regions_{sample}.tsv'
with out.open('x') as f:
 for x in sorted(p):f.write(f'chr22\t{x}\t{x}\n')
print(sample,'positions',len(p))
