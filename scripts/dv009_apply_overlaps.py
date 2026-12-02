"""Apply DV-009 symmetrically; retain the original DV-008 partition as sensitivity."""
import csv,json,os,tempfile
from collections import defaultdict,Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
overlaps=defaultdict(list)
with (root/'results/tables/DV009_unresolved_primary_overlap.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  overlaps[(r['chrom'],r['sample'],r['resolved_primary_haplotype'])].append((int(r['overlap_start0']),int(r['overlap_end0'])))
source=root/'data_work/DV008_partitioned_tracts.tsv'; dest=root/'data_work/DV009_partitioned_tracts.tsv'; audit=root/'results/tables/DV009_partition_audit.json'
if dest.exists() or audit.exists(): raise SystemExit('Output exists; refusing overwrite')
counts=Counter(); rowcounts=Counter(); outrows=[]
with source.open() as f:
 reader=csv.DictReader(f,delimiter='\t'); fields=reader.fieldnames+['dv009_uncertain_exclusion']
 for row in reader:
  a,b=int(row['start0']),int(row['end0']); key=(row['chrom'],row['sample'],row['hap']); cuts={a,b}
  if row['primary_neanderthal']=='1':
   for x,y in overlaps[key]:
    if x<b and y>a:cuts.update((max(a,x),min(b,y)))
  points=sorted(cuts)
  for lo,hi in zip(points,points[1:]):
   r=dict(row);r['start0']=str(lo);r['end0']=str(hi)
   excluded=row['primary_neanderthal']=='1' and any(x<=lo and hi<=y for x,y in overlaps[key]);r['dv009_uncertain_exclusion']=str(int(excluded))
   if excluded:
    if r['opposite_control_eligible']!='1':raise ValueError('paired eligibility differs')
    r['primary_neanderthal']='0';r['opposite_control_eligible']='0';counts[r['sample']]+=hi-lo
   rowcounts['excluded' if excluded else 'other']+=1;outrows.append(r)
if sum(counts.values())!=3053000 or len(counts)!=12:raise ValueError(f'unexpected overlap totals {counts}')
with dest.open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(outrows)
report={'rule':'DV-009 v1','excluded_sample_haplotype_bases':sum(counts.values()),'excluded_bases_by_individual':dict(sorted(counts.items())),'output_rows':len(outrows),'source_merged_intervals':sum(len(v) for v in overlaps.values()),'sensitivity':'DV008_partitioned_tracts.tsv preserves inclusion of uncertain overlaps','paired_exclusion':'primary_neanderthal and opposite_control_eligible both zero on each excluded interval'}
with audit.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report,indent=2))
