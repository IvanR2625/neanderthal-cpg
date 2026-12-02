"""Prepare seeded chr22 non-CpG control positions; no modern allele outcomes.

Conservative context rule: all three Neanderthals need resolved central bases;
for a C or G, its CpG-partner neighbour must also be confidently resolved.
This prevents an unknown third-genome context being called non-CpG.
"""
import bisect,csv,gzip,os,random
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');shared=Path('/project/6033734/hominid_methyl_evolution/phase2_homo')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:selected={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
counts=Counter()
with gzip.open(root/'data_work/DV006_chr22_tract_hca_test.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):counts[(r['sample'],r['ancestry'])]+=2
tracts=defaultdict(list)
with (shared/'results/genotype_validation/chr22_reconciled_introgression_segments.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  k=(r['sample'],r['ancestry'])
  if k not in counts or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('AGREE','REVERSE'):continue
  if r['inferred_VCF_haplotype'] not in ('hap1','hap2'):raise ValueError('STOP unresolved phase')
  a=int(r['start'])+10000;b=int(r['end'])-10000
  tracts[k].append((a,b,r['inferred_VCF_haplotype']))
# Candidate reference coordinates come from the tract intervals, not sequence content.
targets=set()
for ts in tracts.values():
 for a,b,_ in ts:targets.update(range(a+1,b+1))
# Include neighbours for context and paired coordinate transfer.
with gzip.open(root/'data_raw/hg38_chr22.fa.gz','rt') as f:
 if next(f).strip()!='>chr22':raise ValueError('target FASTA')
 targetref=''.join(x.strip().upper() for x in f)
with gzip.open(root/'data_raw/hg19_chr22.fa.gz','rt') as f:
 if next(f).strip()!='>chr22':raise ValueError('source FASTA')
 sourceref=''.join(x.strip().upper() for x in f)
positions=targets|{p-1 for p in targets if p>1}|{p+1 for p in targets if p<len(targetref)}
chain=shared.parent/'phase3_methylation/data/reference/hg19ToHg38.over.chain.gz'; blocks=[]
with gzip.open(chain,'rt') as f:
 for line in f:
  p=line.split()
  if not p:continue
  if p[0]=='chain':
   _,_,dest,_,ts,ta,_,query,qs,strand,qa,_,cid=p
   if ts!='+':raise ValueError('target strand')
   t,q,qs=int(ta),int(qa),int(qs);continue
  n=int(p[0])
  if query=='chr22':
   a=q if strand=='+' else qs-q-n;blocks.append((a,a+n,dest,t,strand,cid))
  t+=n;q+=n
  if len(p)==3:t+=int(p[1]);q+=int(p[2])
blocks.sort();starts=[x[0] for x in blocks];ends=[];m=0
for a,b,*_ in blocks:m=max(m,b);ends.append(m)
def hit(pos):
 p=pos-1;i=bisect.bisect_right(starts,p)-1;found=[]
 while i>=0 and ends[i]>p:
  a,b,dest,t,strand,cid=blocks[i]
  if a<=p<b:found.append((dest,t+p-a if strand=='+' else t+b-1-p,strand,cid))
  i-=1
 return found[0] if len(found)==1 and found[0][0]=='chr22' else None
mapped={p:hit(p) for p in positions}
old={m[1] for m in mapped.values() if m is not None}
base=root/'data_raw/DV003_chr22'
inputs={'Vindija':('Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz'),'Altai':('Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Altai/chr22_mask.bed.gz'),'Chagyrskaya':('Chagyrskaya/VCF/chr22.noRB.vcf.gz','Chagyrskaya/FilterBed/chr22_mask.bed.gz')}
arrays={};codes={'A':1,'C':2,'G':3,'T':4};letter='?ACGT';comp=str.maketrans('ACGT','TGCA')
for name,(vcf,bed) in inputs.items():
 mask=bytearray(len(sourceref));arr=bytearray(len(sourceref));seen=set()
 with gzip.open(base/bed,'rt') as f:
  for line in f:
   chrom,a,b,*_=line.split();a=int(a);b=int(b)
   if chrom not in ('22','chr22') or not 0<=a<=b<=len(mask):raise ValueError('invalid mask')
   mask[a:b]=b'\x01'*(b-a)
 with gzip.open(base/vcf,'rt') as f:
  for line in f:
   if line.startswith('#'):continue
   r=line.rstrip('\n').split('\t');p=int(r[1])-1
   if p not in old:continue
   if p in seen:raise ValueError(f'STOP duplicate VCF at {p+1}')
   seen.add(p)
   if not mask[p]:continue
   ref,alt=r[3].upper(),r[4].upper()
   if len(ref)!=1 or ref not in codes or ref!=sourceref[p] or (alt!='.' and (len(alt)!=1 or alt not in codes)):continue
   fmt=dict(zip(r[8].split(':'),r[9].split(':')));gt=fmt.get('GT','.').replace('|','/').split('/')
   try:q=float(fmt.get('GQ','.'))
   except ValueError:continue
   alleles=[ref] if alt=='.' else [ref,alt]
   if q<30 or len(gt)!=2 or any(not x.isdigit() or int(x)>=len(alleles) for x in gt):continue
   x,y=(alleles[int(x)] for x in gt)
   if x==y:arr[p]=codes[x]
 arrays[name]=arr
 print(name,'requested',len(old),'source records',len(seen),'confident homozygotes',sum(bool(arr[p]) for p in old),flush=True)

def transferred(t):
 m=mapped.get(t)
 if m is None or targetref[t-1] not in codes:return None
 src=sourceref[m[1]]; lifted=src if m[2]=='+' else src.translate(comp)
 return m if lifted==targetref[t-1] else None

def paired(m,n):return n is not None and m[0]==n[0] and m[2:]==n[2:] and abs(m[1]-n[1])==1

def allele(name,m):
 n=arrays[name][m[1]]
 if not n:return None
 a=letter[n];return a if m[2]=='+' else a.translate(comp)

def valid(t):
 m=transferred(t)
 if m is None:return None
 vals={name:allele(name,m) for name in inputs}
 if vals['Vindija'] is None or all(vals[n] is None for n in ('Altai','Chagyrskaya')):return None
 # To show that no Neanderthal has a CpG, require known contexts in all three.
 for name,a in vals.items():
  if a is None:return None
  if a in ('C','G'):
   n=transferred(t+1 if a=='C' else t-1)
   if not paired(m,n):return None
   other=allele(name,n)
   if other is None or (a=='C' and other=='G') or (a=='G' and other=='C'):return None
 # D2: preserve at least one uniquely transferred adjacent base, even for A/T.
 if not any(paired(m,transferred(t+d)) for d in (-1,1) if 1<=t+d<=len(targetref)):return None
 return vals['Vindija']
# Select without modern genotypes or disruption outcomes.
seed=20261117;out=root/'data_work/DV007_chr22_noncpg_control.tsv.gz';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
try:
 with gzip.open(tmp,'wt',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry','position','intro_haplotype','archaic_base'])
  for k in sorted(counts):
   positions_by_hap={}
   for a,b,h in tracts[k]:
    for t in range(a+1,b+1):
     if t in positions_by_hap and positions_by_hap[t]!=h:raise ValueError(f'STOP conflicting haplotypes {k} {t}')
     positions_by_hap[t]=h
   eligible=[]
   for t,h in positions_by_hap.items():
    allele0=valid(t)
    if allele0 is not None:eligible.append((t,h,allele0))
   need=10*counts[k]
   print(k,'HCA positions',counts[k],'eligible controls',len(eligible),'requested',need,flush=True)
   if len(eligible)<need:raise ValueError(f'STOP insufficient eligible controls for {k}')
   rng=random.Random(f'{seed}|{k[0]}|{k[1]}')
   for t,h,a in rng.sample(sorted(eligible),need):w.writerow([k[0],k[1],t,h,a])
 os.link(tmp,out)
finally:tmp.unlink(missing_ok=True)
print('Control sampling only; no modern genotype or mutation outcomes.')
