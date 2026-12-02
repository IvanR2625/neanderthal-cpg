"""Intersect provisional HCA with reconciled tracts; no modern genotype counts."""
import bisect,csv,gzip
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');src=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation/chr22_reconciled_introgression_segments.tsv')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:
 selected={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
with gzip.open(root/'results/tables/DV006_chr22_attribution.tsv.gz','rt') as f:
 sites=sorted(int(r['position']) for r in csv.DictReader(f,delimiter='\t') if r['GQ30']=='HCA')
rows=[];counts=Counter();seen={}
with src.open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  sample=r['sample']
  if sample not in selected or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('AGREE','REVERSE'):continue
  if r['inferred_VCF_haplotype'] not in ('hap1','hap2'):raise ValueError('STOP: unresolved haplotype')
  start=int(r['start'])+10000;end=int(r['end'])-10000
  left=bisect.bisect_left(sites,start+1);right=bisect.bisect_right(sites,end-1)
  for pos in sites[left:right]:
   if not(start<=pos-1 and pos+1<=end):raise AssertionError('boundary')
   key=(sample,pos); value=(r['inferred_VCF_haplotype'],r['ancestry'])
   if key in seen and seen[key]!=value:raise ValueError(f'STOP: conflicting tract assignment {key}')
   if key in seen:continue
   seen[key]=value;rows.append([sample,pos,r['inferred_VCF_haplotype'],r['ancestry'],start,end]);counts[(sample,r['ancestry'])]+=1
out=root/'data_work/DV006_chr22_tract_hca_test.tsv.gz'
if out.exists():raise FileExistsError(out)
with gzip.open(out,'xt',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','hg38_C_1based','inferred_VCF_haplotype','ancestry','trimmed_start0','trimmed_end0']);w.writerows(rows)
print('Provisional chr22 pair intersections, NOT callable denominators or mutation results:')
for (sample,ancestry),n in sorted(counts.items()):print(sample,ancestry,n)
print('Selected samples with at least one pair',len({s for s,a in counts}))
