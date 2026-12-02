"""Annotate saved position calls without imputing unresolved haplotypes."""
import csv,json,sys
from pathlib import Path
from dv009_allele_events import events
src,dest=map(Path,sys.argv[1:3])
with src.open() as f,dest.open('x',newline='') as g:
 reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames+['intro_event','opposite_event'];w=csv.DictWriter(g,fields,delimiter='\t',lineterminator='\n');w.writeheader()
 for r in reader:
  call=events(r['archaic'],json.loads(r['gvcf_evidence_json']),json.loads(r['panel_evidence_json']),{'hap1':0,'hap2':1}[r['haplotype']],r['status'])
  for label,kind in zip(('intro','opp'),call):
   low,upper=r[label+'_L'],r[label+'_U']
   if kind=='RET' and (low,upper)!=('0','0'):raise ValueError('retained mismatch')
   if kind in ('TS','TV','DISRUPTED_TYPE_UNRESOLVED') and (low,upper)!=('1','1'):raise ValueError('disruption mismatch')
   if kind=='UNASSIGNED' and (low,upper)!=('0','1'):raise ValueError('unassigned mismatch')
   if kind=='UNC' and (low or upper):raise ValueError('uncallable mismatch')
  r.update(intro_event=call[0],opposite_event=call[1]);w.writerow(r)
print('Event annotation completed:',dest)
