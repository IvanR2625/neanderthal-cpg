"""Independently probe real tract partition boundaries and eligibility flags."""
import csv,json,random
from collections import defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:selected={r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
src=defaultdict(list)
for chrom in range(1,23):
 with (base/f'chr{chrom}_reconciled_introgression_segments.tsv').open() as f:
  for line,r in enumerate(csv.DictReader(f,delimiter='\t'),start=2):
   if r['sample'] not in selected or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('AGREE','REVERSE'):continue
   src[(chrom,r['sample'])].append((int(r['start'])+10000,int(r['end'])-10000,r['inferred_VCF_haplotype'],r['ancestry'],f'chr{chrom}:line{line}'))
actual=defaultdict(list)
with (root/'data_work/DV008_partitioned_tracts.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):actual[(int(r['chrom']),r['sample'])].append(r)
if set(src)!=set(actual):raise ValueError('Missing sample/chromosome group')
rng=random.Random(20261117);checked=0;errors=[]
for key,rs in src.items():
 points=set()
 for a,b,h,anc,tid in rs:
  points.update(p for p in (a-1,a,a+1,b-1,b) if p>=0)
  points.add(rng.randrange(a,b))
 for p in points:
  active=[r for r in rs if r[0]<=p<r[1]];labels={h:{r[3] for r in active if r[2]==h} for h in ('hap1','hap2')};both=all(labels[h] for h in labels)
  for h in ('hap1','hap2'):
   expected={r[4] for r in active if r[2]==h}
   found=[r for r in actual[key] if r['hap']==h and int(r['start0'])<=p<int(r['end0'])]
   checked+=1
   if not expected:
    if found:errors.append((key,p,h,'unexpected segment'))
    continue
   if len(found)!=1:errors.append((key,p,h,'missing or overlapping atom'));continue
   r=found[0];primary=labels[h]=={'Neanderthal'} and not both;den=labels[h]=={'Denisova'}
   if set(r['contributing_tracts'].split(','))!=expected or (r['primary_neanderthal']=='1')!=primary or (r['descriptive_denisova']=='1')!=den or (r['both_haplotypes_introgressed']=='1')!=both:errors.append((key,p,h,'flags or contributors'))
report={'boundary_probes':checked,'failures':len(errors),'examples':errors[:20]}
with (root/'results/tables/DV008_tract_partition_validation.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(report)
if errors:raise SystemExit('STOP tract partition mismatch')
