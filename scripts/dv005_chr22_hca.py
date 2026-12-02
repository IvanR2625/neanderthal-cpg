"""Provisional chr22-only D4 HCA classification from DV-005 evidence.

This is a pipeline test, not an autosomal acceptance check. Reference-audit
STOP must have passed. Genotypes failing mask, REF, SNV or GQ are uncertain.
"""
import csv,gzip,itertools,json,math,os
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
names=('Vindija33.19','Altai','Chagyrskaya','Denisova')
audit=json.loads((root/'results/tables/DV005_chr22_reference_audit.json').read_text())
for n in names:
 for k in ('source_ref_match_fraction','target_ref_match_fraction'):
  if audit[n][k] is None or audit[n][k]<0.999:raise SystemExit('STOP: reference agreement')
comp=str.maketrans('ACGT','TGCA')
def base(r,side,threshold):
 if r[side+'_mask']!='1' or r[side+'_source_ref_match']!='1':return None
 ref,alt,gt,gq=(r[side+'_'+x] for x in ('ref','alt','gt','gq'))
 if ref not in ('A','C','G','T') or (alt!='.' and alt not in ('A','C','G','T')):return None
 al=[ref] if alt=='.' else [ref,alt]
 parts=gt.replace('|','/').split('/')
 if len(parts)!=2 or any(not x.isdigit() or int(x)>=len(al) for x in parts):return None
 if threshold is not None:
  try:q=float(gq)
  except ValueError:return None
  if not math.isfinite(q) or q<threshold:return None
 vals=[al[int(x)] for x in parts]
 if r['strand']=='-':vals=[x.translate(comp) for x in vals]
 # REF must match hg38's C/G independently of sample genotype.
 lifted_ref=ref.translate(comp) if r['strand']=='-' else ref
 if lifted_ref != side:return None
 return vals

def call(r,t):
 x,y=base(r,'C',t),base(r,'G',t)
 if x is None or y is None:return 'UNC'
 if x==['C','C'] and y==['G','G']:return 'intact'
 return 'nonintact_or_heterozygous'

def classify(calls):
 # D4: any confidently called non-intact/heterozygous Neanderthal excludes.
 if any(calls[n]=='nonintact_or_heterozygous' for n in names[:3]):return 'neanderthal_disagreement_or_nonintact'
 if calls['Vindija33.19']!='intact':return 'vindija_uncertain'
 if not any(calls[n]=='intact' for n in ('Altai','Chagyrskaya')):return 'no_confirmed_second_neanderthal'
 return 'HCA'

out=root/'data_work/DV005_chr22_hca_test.tsv.gz';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
streams=[gzip.open(root/f'data_work/DV005_archaic_{n}_chr22.tsv.gz','rt') for n in names]
counts={k:Counter() for k in ('GQ20','GQ30','GQ40','mask_only')}; variants={'GQ20':20,'GQ30':30,'GQ40':40,'mask_only':None}
try:
 readers=[csv.DictReader(f,delimiter='\t') for f in streams]
 with gzip.open(tmp,'wt',newline='') as dest:
  w=csv.writer(dest,delimiter='\t',lineterminator='\n');w.writerow(['hg38_C_1based']+list(variants)+[f'GQ30_{n}' for n in names])
  for rows in itertools.zip_longest(*readers):
   if any(r is None for r in rows):raise ValueError('Unequal evidence row counts')
   pos={r['hg38_C_1based'] for r in rows}
   if len(pos)!=1:raise ValueError('Evidence rows out of alignment')
   result={}; primary=None
   for mode,t in variants.items():
    calls={n:call(r,t) for n,r in zip(names,rows)}; result[mode]=classify(calls);counts[mode][result[mode]]+=1
    if mode=='GQ30':primary=calls
   w.writerow([rows[0]['hg38_C_1based']]+[result[x] for x in variants]+[primary[n] for n in names])
 os.link(tmp,out)
finally:
 for f in streams:f.close()
 tmp.unlink(missing_ok=True)
print('CHR22 PILOT TEST ONLY; mapped pairs, not genome-wide HCA:',json.dumps({k:dict(v) for k,v in counts.items()},sort_keys=True))
