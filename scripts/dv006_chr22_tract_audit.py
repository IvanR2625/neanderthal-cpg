"""Inventory source reconciled tracts; no variant or disruption counts."""
import csv
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
source=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation/chr22_reconciled_introgression_segments.tsv')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:
 wanted={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
counts=defaultdict(Counter)
with source.open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  s=r['sample']
  if s not in wanted:continue
  counts[s]['rows']+=1
  if float(r['mean_prob'])<0.95 or int(r['end'])-int(r['start'])<50000:continue
  counts[s]['high_confidence_long']+=1
  status=r['phase_status'];counts[s][status]+=1
  if status in ('AGREE','REVERSE'):
   if r['inferred_VCF_haplotype'] not in ('hap1','hap2'):raise ValueError('Missing reconciled haplotype')
   if int(r['end'])-int(r['start'])<=20000:raise ValueError('Trimmed tract empty')
   counts[s]['eligible']+=1;counts[s]['trimmed_bases']+=int(r['end'])-int(r['start'])-20000
out=root/'results/tables/DV006_chr22_tract_inventory.tsv'
fields=['sample','rows','high_confidence_long','AGREE','REVERSE','MIXED','INSUFFICIENT','eligible','trimmed_bases']
with out.open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
 for s in sorted(wanted):w.writerow({'sample':s,**{k:counts[s][k] for k in fields[1:]}})
print('Selected non-African samples',len(wanted),'with eligible reconciled tracts',sum(counts[s]['eligible']>0 for s in wanted))
print('Read-only tract inventory; no HCA intersection or biological result.')
