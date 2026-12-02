"""Independent 20-site control check from chain, masks, bcftools and faidx."""
import bisect,csv,gzip,random,subprocess
from pathlib import Path
root=Path('/project/6033734/homo_pilot');shared=Path('/project/6033734/hominid_methyl_evolution');base=root/'data_raw/DV003_chr22'
with gzip.open(root/'data_work/DV007_chr22_noncpg_control.tsv.gz','rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
sample=random.Random(20261117).sample(rows,20)
targets={int(r['position'])+d for r in sample for d in (-1,0,1)}
blocks=[]
with gzip.open(shared/'phase3_methylation/data/reference/hg19ToHg38.over.chain.gz','rt') as f:
 for line in f:
  p=line.split()
  if not p:continue
  if p[0]=='chain':
   _,_,chrom,_,ts,ta,_,query,qs,strand,qa,_,cid=p;t,q,qs=int(ta),int(qa),int(qs)
   if ts!='+':raise ValueError('strand')
   continue
  size=int(p[0]);a=q if strand=='+' else qs-q-size
  if query=='chr22':blocks.append((a,a+size,chrom,t,strand,cid))
  t+=size;q+=size
  if len(p)==3:t+=int(p[1]);q+=int(p[2])
def map_one(pos):
 matches=[];p=pos-1
 for a,b,chrom,t,strand,cid in blocks:
  if a<=p<b:matches.append((chrom,t+p-a if strand=='+' else t+b-1-p,strand,cid))
 return matches[0] if len(matches)==1 and matches[0][0]=='chr22' else None
maps={p:map_one(p) for p in targets};old=sorted({m[1]+1 for m in maps.values() if m is not None})
reg=root/'data_work/DV007_noncpg_spot_regions.tsv'
with reg.open('x') as f:
 for p in old:f.write(f'22\t{p}\t{p}\n')
def fa(path,positions):
 text=subprocess.check_output(['samtools','faidx',str(path),*[f'chr22:{p}-{p}' for p in sorted(positions)]],text=True);out={};key=None
 for line in text.splitlines():
  if line.startswith('>'):key=int(line.split(':')[1].split('-')[0]);out[key]=''
  else:out[key]+=line.upper()
 return out
source=fa(root/'data_work/DV006_hg19_chr22.fa',old);target=fa(root/'data_work/DV006_hg38_chr22.fa',targets)
paths={'Vindija':('Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz'),'Altai':('Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Altai/chr22_mask.bed.gz'),'Chagyrskaya':('/project/6033734/homo_pilot/data_work/DV006_Chagyrskaya_chr22.bgz.vcf.gz','Chagyrskaya/FilterBed/chr22_mask.bed.gz')}
records={};masks={}
for name,(vcf,bed) in paths.items():
 text=subprocess.check_output(['bcftools','query','-R',str(reg),'-f','%POS\\t%REF\\t%ALT[\\t%GT\\t%GQ]\\n',str(base/vcf)],text=True);d={}
 for line in text.splitlines():
  p,ref,alt,gt,gq=line.split('\t');p=int(p)
  if p in d:raise ValueError('duplicate source')
  d[p]=(ref,alt,gt,gq)
 records[name]=d
 with gzip.open(base/bed,'rt') as f:intervals=sorted((int(x.split()[1]),int(x.split()[2])) for x in f)
 masks[name]=(intervals,[a for a,b in intervals])
comp=str.maketrans('ACGT','TGCA')
def allele(name,t):
 m=maps.get(t)
 if m is None:return None
 p=m[1]+1;intervals,starts=masks[name];j=bisect.bisect_right(starts,p-1)-1
 if j<0 or not intervals[j][0]<=p-1<intervals[j][1]:return None
 r=records[name].get(p)
 if r is None:return None
 ref,alt,gt,gq=r
 try:q=float(gq)
 except ValueError:return None
 if q<30 or ref!=source[p] or len(ref)!=1 or (alt!='.' and (len(alt)!=1 or alt not in 'ACGT')):return None
 parts=gt.replace('|','/').split('/');pool=[ref] if alt=='.' else [ref,alt]
 if len(parts)!=2 or any(not x.isdigit() or int(x)>=len(pool) for x in parts):return None
 v=[pool[int(x)] for x in parts]
 if v[0]!=v[1]:return None
 lifted=ref if m[2]=='+' else ref.translate(comp)
 if lifted!=target[t]:return None
 return v[0] if m[2]=='+' else v[0].translate(comp)
def paired(t,n):
 a,b=maps[t],maps[n]
 return a is not None and b is not None and a[0]==b[0] and a[2:]==b[2:] and abs(a[1]-b[1])==1
out=root/'results/tables/DV007_noncpg_spotcheck.tsv';errors=0
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry','position','expected_archaic','vindija','altai','chagyrskaya','context_pass'])
 for r in sample:
  p=int(r['position']);vals={n:allele(n,p) for n in paths};ok=vals['Vindija']==r['archaic_base'] and all(vals.values())
  for n,a in vals.items():
   if a in ('C','G'):
    t=p+1 if a=='C' else p-1;other=allele(n,t)
    if not paired(p,t) or other is None or (a=='C' and other=='G') or (a=='G' and other=='C'):ok=False
  errors+=not bool(ok);w.writerow([r['sample'],r['ancestry'],p,r['archaic_base'],*[vals[n] for n in paths],int(bool(ok))])
print('Independent control audit:',len(sample),'positions;',errors,'failures')
if errors:raise SystemExit('STOP independent control audit')
