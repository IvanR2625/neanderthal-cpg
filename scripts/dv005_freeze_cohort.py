"""Freeze alphabetical cohort against complete autosomal KING matrix."""
import csv, math
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
with (root/'data_work/dv005_candidates_all.tsv').open() as f:
    candidates=list(csv.DictReader(f,delimiter='\t'))
kin={}
with (root/'data_work/dv004_king_genome.kin0').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        pair=frozenset((row['#IID1'],row['IID2']))
        val=float(row['KINSHIP'])
        if len(pair)!=2 or pair in kin or not math.isfinite(val): raise ValueError('Invalid KING pair')
        kin[pair]=val
ids={r['sample'] for r in candidates}
if len(ids)!=len(candidates) or len(kin)!=len(ids)*(len(ids)-1)//2 or any(not p<=ids for p in kin):
    raise ValueError('KING matrix does not match full candidate pool')
selected=[]; audit=[]
for group in ('French','Han','Papuan','Yoruba'):
    count=0
    for row in sorted((x for x in candidates if x['selection_group']==group),key=lambda x:x['sample']):
        conflicts=[(x['sample'],kin[frozenset((row['sample'],x['sample']))]) for x in selected if kin[frozenset((row['sample'],x['sample']))]>0.0884]
        if count==5: status='not evaluated: group full'
        elif conflicts: status='excluded: '+', '.join(f'{s} ({v:.6f})' for s,v in conflicts)
        else:
            status='accepted'; selected.append(row); count+=1
        audit.append({**row,'decision':status})
    if count!=5: raise ValueError(f'Insufficient unrelated candidates: {group}')
with (root/'results/tables/T2_pilot_individuals.csv').open() as f: previous=list(csv.DictReader(f))
old={r['sample'] for r in previous}; new={r['sample'] for r in selected}
out=root/'results/tables/T2_pilot_individuals_genomewide.csv'
with out.open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['sample','population','selection_group']);w.writeheader();w.writerows(selected)
with (root/'results/tables/DV005_selection_audit.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['sample','population','selection_group','decision']);w.writeheader();w.writerows(audit)
print('Genome-wide cohort:',len(selected),'Removed:',sorted(old-new),'Added:',sorted(new-old))
print('See DV005_selection_audit.csv for candidate-level reasons.')
