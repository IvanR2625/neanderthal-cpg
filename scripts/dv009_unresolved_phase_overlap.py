"""Inventory overlap of DV-008 primary intervals with phase-unresolved tracts."""
import csv,json
from collections import defaultdict,Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:selected={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
unknown=defaultdict(list)
for ch in range(1,23):
 with (base/f'chr{ch}_reconciled_introgression_segments.tsv').open() as f:
  for i,r in enumerate(csv.DictReader(f,delimiter='\t'),start=2):
   if r['sample'] not in selected or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('INSUFFICIENT','MIXED'):continue
   unknown[(ch,r['sample'])].append((int(r['start'])+10000,int(r['end'])-10000,r['ancestry'],r['phase_status'],f'chr{ch}:line{i}'))
segments=defaultdict(list);pairs=Counter()
with (root/'data_work/DV008_partitioned_tracts.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['primary_neanderthal']!='1':continue
  ch=int(r['chrom']);s=r['sample'];a,b=int(r['start0']),int(r['end0'])
  for x,y,anc,status,tid in unknown[(ch,s)]:
   lo,hi=max(a,x),min(b,y)
   if lo<hi:segments[(ch,s,r['hap'])].append((lo,hi));pairs[(anc,status)]+=1
out=root/'results/tables/DV009_unresolved_primary_overlap.tsv';total=0;affected=set();merged_count=0
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','sample','resolved_primary_haplotype','overlap_start0','overlap_end0','bases'])
 for (ch,s,h),intervals in sorted(segments.items()):
  intervals.sort();a,b=intervals[0]
  for x,y in intervals[1:]:
   if x<=b:b=max(b,y)
   else:w.writerow([ch,s,h,a,b,b-a]);total+=b-a;merged_count+=1;a,b=x,y
  w.writerow([ch,s,h,a,b,b-a]);total+=b-a;merged_count+=1;affected.add(s)
report={'merged_overlap_intervals':merged_count,'unique_sample_haplotype_bases':total,'affected_samples':len(affected),'interval_pair_categories':{f'{a}|{b}':v for (a,b),v in pairs.items()},'interpretation':'unresolved source tracts may be on either VCF haplotype; overlaps do not prove both haplotypes introgressed'}
with (root/'results/tables/DV009_unresolved_phase_overlap.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report))
