"""Audit gVCF vs phased records accounting for multiple split-allele rows."""
import csv,subprocess,sys
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1]
with (root/f'data_work/DV006_chr22_callability_v2_{sample}.tsv').open() as f:evidence={int(r['position']):r for r in csv.DictReader(f,delimiter='\t')}
records=defaultdict(list);c=Counter()
if evidence:
 text=subprocess.check_output(['bcftools','query','-f','%POS\\t%REF\\t%ALT[\\t%GT]\\n',str(root/f'data_work/DV006_phased_{sample}.bcf')],text=True)
 for line in text.splitlines():
  p,ref,alt,gt=line.split('\t');records[int(p)].append((ref,alt,gt))
def combined(rows):
 refs={r[0] for r in rows}
 if len(refs)!=1:return None
 ref=next(iter(refs))
 if len(ref)!=1 or ref not in 'ACGT':return None
 values=[ref,ref]; nonref=[False,False]
 for rf,alt,gt in rows:
  pool=[ref]+alt.split(',');parts=gt.split('|')
  if len(parts)!=2 or any(not p.isdigit() or int(p)>=len(pool) for p in parts):return None
  for i,p in enumerate(parts):
   a=pool[int(p)]
   if len(a)!=1 or a not in 'ACGT':return None
   if a!=ref:
    if nonref[i]:return None
    values[i]=a;nonref[i]=True
 return tuple(values)
def galleles(r):
 ref,alt,gt=r['record_REF'],r['record_ALT'],r['GT'];pool=[ref]+([] if alt=='.' else alt.split(','));parts=gt.replace('|','/').split('/')
 if len(parts)!=2 or any(not x.isdigit() or int(x)>=len(pool) for x in parts):return None
 out=[pool[int(x)] for x in parts]
 return tuple(sorted(out)) if all(len(a)==1 and a in 'ACGT' for a in out) else None
examples=[]
for pos,r in evidence.items():
 c['positions']+=1
 if r['evidence_status']!='gq30_record':c['no_gq30_record']+=1;continue
 c['gq30_record']+=1;rows=records.get(pos,[])
 if len(rows)>1:c['split_record_positions']+=1
 if not rows:
  c['no_panel_record']+=1
  if int(r['record_POS'])==pos and int(r['record_END'])==pos:
   ga=galleles(r)
   if ga and any(a!=r['record_REF'] for a in ga):c['gvcf_nonref_no_panel_record']+=1
  continue
 call=combined(rows)
 if call is None:c['unresolved_panel_encoding']+=1;continue
 c['resolved_panel_calls']+=1
 gpos,gend=int(r['record_POS']),int(r['record_END']);ga=None
 if r['record_ALT']=='.' and r['GT'].replace('|','/')=='0/0':ga=(rows[0][0],rows[0][0])
 elif gpos==pos and gend==pos:ga=galleles(r)
 if ga is None:c['gvcf_call_not_directly_comparable']+=1;continue
 c['comparable']+=1
 if tuple(sorted(call))!=ga:
  c['discordant']+=1
  if len(examples)<20:examples.append((pos,ga,call,rows,r['record_ALT'],r['GT']))
out=root/f'results/tables/DV006_cross_source_v3_{sample}.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['metric','count']);w.writerows(sorted(c.items()))
print(sample,dict(c));print('Discordance examples',examples)
