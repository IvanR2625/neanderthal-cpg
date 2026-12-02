"""DV-006 chr22 catalogue classification and benchmark attribution (test run)."""
import csv,gzip,json,os
from collections import Counter,defaultdict
from pathlib import Path
from dv006_d4_rules import pair,decide
root=Path('/project/6033734/homo_pilot');samples=('Vindija33.19','Altai','Chagyrskaya','Denisova')
source=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genomewide_homo_CG/chr22_homo_CG_retention.tsv.gz')
with gzip.open(source,'rt') as f:
 bench={int(r['pos_C']):r for r in csv.DictReader(f,delimiter='\t') if all(r[n] in ('retained','disrupted') for n in ('modern_human','Altai','Vindija','Denisova','Chagyrskaya'))}
with gzip.open(root/'data_raw/hg38_chr22.fa.gz','rt') as f:
 if next(f).strip()!='>chr22':raise ValueError('Unexpected FASTA')
 ref=''.join(x.strip().upper() for x in f)
audit=json.loads((root/'results/tables/DV006_chr22_reference_audit.json').read_text())
for n in samples:
 for key in ('source_fraction','target_fraction'):
  if audit[n][key] is None or audit[n][key]<0.999:raise SystemExit('STOP: REF agreement')
streams=[gzip.open(root/f'data_work/DV006_archaic_{n}_chr22.tsv.gz','rt') for n in samples]
readers=[csv.DictReader(f,delimiter='\t') for f in streams]
out=root/'results/tables/DV006_chr22_attribution.tsv.gz';tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists():raise FileExistsError(out)
counts=defaultdict(Counter); gate=Counter(); seen=set(); missing=Counter()
def evidence(r,side):
 return {'mask':r[side+'_mask']=='1','record':r[side+'_ref']!='.','gq':r[side+'_gq'], 'ref':r[side+'_ref'],'alt':r[side+'_alt'],'gt':r[side+'_gt'],'source_ref_match':r[side+'_source_ref_match']=='1'}
try:
 with gzip.open(root/'data_work/DV006_chr22_pair_mapping.tsv.gz','rt') as f, gzip.open(tmp,'wt',newline='') as dest:
  w=csv.writer(dest,delimiter='\t',lineterminator='\n');w.writerow(['position','reference_status','benchmark','GQ30','GQ20','GQ40','mask_only']+[f'GQ30_{n}' for n in samples])
  for m in csv.DictReader(f,delimiter='\t'):
   pos=int(m['hg38_C_1based']);stratum=m['reference_status'];isbench=pos in bench
   if isbench:seen.add(pos)
   if m['mapping_status']!='unique_adjacent':
    result={k:'mapping_failure' for k in ('GQ30','GQ20','GQ40','mask_only')};primary={n:'mapping_failure' for n in samples}
   else:
    rows=[next(reader,None) for reader in readers]
    if any(r is None or int(r['hg38_C_1based'])!=pos for r in rows):raise ValueError('Mismatched evidence rows')
    calls={}
    for mode,threshold in (('GQ30',30),('GQ20',20),('GQ40',40),('mask_only',None)):
     calls[mode]={}
     for n,r in zip(samples,rows):
      c,g=evidence(r,'C'),evidence(r,'G')
      calls[mode][n]=pair(c,g,ref[pos-1],ref[pos],r['strand'],threshold)
      if mode=='GQ30':missing[n]+=sum(e['record'] and e['gq']=='.' for e in (c,g))
    result={k:decide(v['Vindija33.19'],v['Altai'],v['Chagyrskaya']) for k,v in calls.items()};primary=calls['GQ30']
   for k,v in result.items():counts[k][v]+=1;counts[k+'|'+stratum][v]+=1
   if isbench:
    br=bench[pos]; target=br['Vindija']=='retained' and (br['Altai']=='retained' or br['Chagyrskaya']=='retained')
    if target:gate[result['GQ30']]+=1
   w.writerow([pos,stratum,int(isbench)]+[result[x] for x in ('GQ30','GQ20','GQ40','mask_only')]+[primary[n] for n in samples])
  for reader in readers:
   if next(reader,None) is not None:raise ValueError('Evidence contains extra rows')
 if seen!=set(bench):raise ValueError('Benchmark keys missing from catalogue')
 os.link(tmp,out)
finally:
 for f in streams:f.close()
 tmp.unlink(missing_ok=True)
denom=sum(gate.values()); unexplained=gate['other'];report={'catalogue_counts':{k:dict(v) for k,v in counts.items()},'target_benchmark_attribution':dict(gate),'target_benchmark_denominator':denom,'unexplained_fraction':unexplained/denom if denom else None,'missing_gq_positions_with_record':dict(missing)}
p=root/'results/tables/DV006_chr22_attribution_counts.json'
with p.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report,sort_keys=True))
if not denom or unexplained/denom>0.01:raise SystemExit('STOP: unexplained benchmark fraction exceeds 1% or denominator empty')
print('Provisional attribution threshold passes; hand checks and validation still mandatory.')
