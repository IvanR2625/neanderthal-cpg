"""Draft complete staged chromosome calculations; output stays in scratch.

No deletion or publication. Biological reporting and remaining analyses are not
implemented here. Requires independent validation before autosomal use.
"""
import argparse,csv,subprocess,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--include-overlap-sensitivity',action='store_true');p.add_argument('--intervals',type=Path,default=Path('/project/6033734/homo_pilot/data_work/DV009_partitioned_tracts.tsv'));p.add_argument('--chrom',type=int,required=True);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--source-manifest',type=Path,required=True);a=p.parse_args()
root=Path('/project/6033734/homo_pilot');shared=Path('/project/6033734/hominid_methyl_evolution');scripts=root/'scripts'; c=a.chrom
if not 1<=c<=22:raise ValueError('invalid chromosome')
a.output.mkdir(parents=True,exist_ok=True)
if any(a.output.iterdir()):raise SystemExit('output must be empty')
def run(script,*args):
 cmd=[sys.executable,str(scripts/script),*[str(x) for x in args]];print('RUN',cmd,flush=True);subprocess.run(cmd,check=True)
catalogue=shared/f'phase2_homo/results/ancestral_CG/chr{c}_unique_ancestral_CG.tsv.gz';chain=shared/'phase3_methylation/data/reference/hg19ToHg38.over.chain.gz'
run('dv008_autosome_d4.py','--chrom',c,'--input',a.input,'--output',a.output,'--source-manifest',a.source_manifest,'--catalogue',catalogue,'--chain',chain)
run('dv009_chromosome_archaic_leave_one_out.py',a.output/f'chr{c}.d4_status.tsv.gz',a.output/f'chr{c}.C3.tsv')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:samples=[r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba']
if len(samples)!=15 or len(set(samples))!=15:raise ValueError('expected 15 unique non-African cohort members')
def process_regions(output, intervals):
 output.mkdir(exist_ok=True)
 pairs=output/f'chr{c}.hca_intersection.tsv.gz'
 controls=output/f'chr{c}.noncpg_control.tsv.gz'
 run('dv009_intersect_hca.py','--chrom',c,'--hca',a.output/f'chr{c}.d4_status.tsv.gz','--intervals',intervals,'--output',pairs)
 run('dv009_chromosome_noncpg_candidates.py',c,a.input,pairs,controls,intervals)
 for sample in samples:
  sub=output/f'modern_{sample}'
  run('dv009_chromosome_position_v2.py',sample,c,pairs,a.input/'hg38.fa.gz',sub)
  run('dv009_chromosome_noncpg_position_v2.py',sample,c,controls,a.input/'hg38.fa.gz',sub)
  run('dv009_annotate_events.py',sub/f'chr{c}_position_{sample}.tsv',sub/f'chr{c}_events_{sample}.tsv')
  run('dv009_annotate_events.py',sub/f'chr{c}_noncpg_position_{sample}.tsv',sub/f'chr{c}_noncpg_events_{sample}.tsv')
process_regions(a.output,a.intervals)
if a.include_overlap_sensitivity:
 with (root/'results/tables/DV009_unresolved_primary_overlap.tsv').open() as f:
  affected=any(int(r['chrom'])==c for r in csv.DictReader(f,delimiter='\t'))
 if affected:
  sensitivity=a.output/'include_unresolved_overlap'
  process_regions(sensitivity,root/'data_work/DV008_partitioned_tracts.tsv')
  run('dv009_validate_staged.py','--chrom',c,'--output',sensitivity,'--source-manifest',a.source_manifest)
print('STAGED OUTPUT ONLY: independent verification and publication remain required',flush=True)
