"""Preflight authorized chr1-21 autosomal downloads; HEAD only."""
import concurrent.futures,csv,urllib.request
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base='https://ftp.eva.mpg.de/neandertal';items=[]
for c in range(1,22):
 for genome in ('Altai','Denisova','Vindija33.19'):
  for rel in (f'Vindija/VCF/{genome}/chr{c}_mq25_mapab100.vcf.gz',f'Vindija/FilterBed/{genome}/chr{c}_mask.bed.gz'):
   items.append((c,genome,'archaic',base+'/'+rel))
 for rel in (f'Chagyrskaya/VCF/chr{c}.noRB.vcf.gz',f'Chagyrskaya/FilterBed/chr{c}_mask.bed.gz'):
  items.append((c,'Chagyrskaya','archaic',base+'/'+rel))
 for build in ('hg19','hg38'):
  items.append((c,build,'reference',f'https://hgdownload.soe.ucsc.edu/goldenPath/{build}/chromosomes/chr{c}.fa.gz'))
def head(item):
 c,name,kind,url=item
 try:
  with urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=30) as r:
   size=r.headers.get('Content-Length');return [c,name,kind,url,r.status,size or '']
 except Exception as e:return [c,name,kind,url,'ERROR',str(e)]
out=root/'logs/DV007_autosome_source_sizes.tsv'
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:rows=list(ex.map(head,items))
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','source','kind','url','status','bytes']);w.writerows(rows)
errors=[r for r in rows if r[4]!=200 or not str(r[5]).isdigit()]
print('files',len(rows),'errors',len(errors),'total GiB',sum(int(r[5]) for r in rows if str(r[5]).isdigit())/1024**3)
for r in errors[:20]:print('ERROR',r)
if errors:raise SystemExit('STOP: incomplete source-size preflight')
