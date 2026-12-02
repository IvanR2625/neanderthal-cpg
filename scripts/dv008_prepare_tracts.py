"""Partition and audit approved DV-008 tracts, preserving contributing IDs."""
import csv,json
from collections import Counter,defaultdict
from pathlib import Path
from dv008_tract_rules import partition
root=Path('/project/6033734/homo_pilot');base=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:selected={r['sample']:r['selection_group'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba'}
out=root/'data_work/DV008_partitioned_tracts.tsv';report=root/'results/tables/DV008_partition_audit.json'
if out.exists() or report.exists():raise FileExistsError(out)
counts=Counter();perpop=Counter();grouped=defaultdict(list);n=0
for chrom in range(1,23):
 with (base/f'chr{chrom}_reconciled_introgression_segments.tsv').open() as f:
  for i,r in enumerate(csv.DictReader(f,delimiter='\t'),start=2):
   sample=r['sample']
   if sample not in selected or float(r['mean_prob'])<.95 or int(r['end'])-int(r['start'])<50000 or r['phase_status'] not in ('AGREE','REVERSE'):continue
   a,b=int(r['start'])+10000,int(r['end'])-10000
   if a>=b:raise ValueError('empty trim')
   anc=r['ancestry'];h=r['inferred_VCF_haplotype']
   grouped[(chrom,sample)].append({'start':a,'end':b,'hap':h,'ancestry':anc,'tract_id':f'chr{chrom}:line{i}'})
   counts['qualifying_tracts']+=1;perpop[(selected[sample],anc)]+=1
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','sample','population','start0','end0','hap','ancestries','contributing_tracts','ancestry_ambiguous','both_haplotypes_introgressed','primary_neanderthal','descriptive_denisova','opposite_control_eligible'])
 for (chrom,sample),tracts in sorted(grouped.items()):
  for r in partition(tracts):
   size=r['end']-r['start'];n+=1
   for k in ('ancestry_ambiguous','both_haplotypes_introgressed','primary_neanderthal','descriptive_denisova'):
    if r[k]:counts[k+'_haplotype_bases']+=size
   w.writerow([chrom,sample,selected[sample],r['start'],r['end'],r['hap'],','.join(r['ancestries']),','.join(r['contributing_tracts'],),int(r['ancestry_ambiguous']),int(r['both_haplotypes_introgressed']),int(r['primary_neanderthal']),int(r['descriptive_denisova']),int(r['opposite_control_eligible'])])
counts['partition_rows']=n
with report.open('x') as f:json.dump({'counts':dict(counts),'population_ancestry':{f'{a}|{b}':v for (a,b),v in perpop.items()},'note':'haplotype-bases count each haplotype separately; both-haplotype overlap counts twice'},f,indent=2);f.write('\n')
print('DV-008 partition complete:',dict(counts))
