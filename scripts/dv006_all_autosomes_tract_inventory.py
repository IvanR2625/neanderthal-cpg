"""Inventory per-sample high-confidence tracts and phase status across autosomes."""
import csv
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');shared=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:wanted={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
counts=defaultdict(Counter)
for chrom in range(1,23):
 with (shared/f'chr{chrom}_reconciled_introgression_segments.tsv').open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   s=r['sample']
   if s not in wanted:continue
   if float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000:continue
   counts[s]['high_confidence_long']+=1;counts[s][r['phase_status']]+=1
   if r['phase_status'] in ('AGREE','REVERSE'):
    if r['inferred_VCF_haplotype'] not in ('hap1','hap2'):raise ValueError('Missing phase orientation')
    counts[s]['eligible']+=1
out=root/'results/tables/DV006_autosomes_tract_inventory.tsv';fields=['sample','high_confidence_long','AGREE','REVERSE','MIXED','INSUFFICIENT','eligible']
with out.open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
 for s in sorted(wanted):w.writerow({'sample':s,**{k:counts[s][k] for k in fields[1:]}})
print('samples with any eligible reconciled tracts',sum(counts[s]['eligible']>0 for s in wanted),'of',len(wanted))
print('aggregate high-confidence long',sum(counts[s]['high_confidence_long'] for s in wanted),'eligible',sum(counts[s]['eligible'] for s in wanted))
