"""Audit source tract labels before genome-wide analysis; no genotype outcomes."""
import csv
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:selected={r['sample']:r['selection_group'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
counts=Counter();overlaps=[]
for chrom in range(1,23):
 by=defaultdict(list)
 with (base/f'chr{chrom}_reconciled_introgression_segments.tsv').open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   sample=r['sample']
   if sample not in selected or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('AGREE','REVERSE'):continue
   h=r['inferred_VCF_haplotype']
   if h not in ('hap1','hap2'):raise ValueError('STOP unresolved haplotype')
   a,b=int(r['start'])+10000,int(r['end'])-10000
   counts[(selected[sample],r['ancestry'])]+=1;by[sample].append((a,b,h,r['ancestry']))
 for sample,rs in by.items():
  rs.sort()
  for i,a in enumerate(rs):
   for b in rs[i+1:]:
    if b[0]>=a[1]:break
    overlaps.append((chrom,sample,*a,*b,max(a[0],b[0]),min(a[1],b[1]),'same' if a[2]==b[2] else 'opposite','same' if a[3]==b[3] else 'different'))
out=root/'results/tables/DV008_tract_overlap_audit.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','sample','a_start0','a_end0','a_hap','a_ancestry','b_start0','b_end0','b_hap','b_ancestry','overlap_start0','overlap_end0','hap_relation','ancestry_relation']);w.writerows(overlaps)
out=root/'results/tables/DV008_tract_ancestry_counts.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['population','ancestry','tracts'])
 for (pop,anc),n in sorted(counts.items()):w.writerow([pop,anc,n])
print('ancestry labels',dict(counts));print('overlap pairs',dict(Counter((r[-2],r[-1]) for r in overlaps)))
