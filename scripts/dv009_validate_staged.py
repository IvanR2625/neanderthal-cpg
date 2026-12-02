"""Validate expected staged inputs/outputs; not a complete protocol validator."""
import argparse,csv,gzip,hashlib,json
from collections import Counter
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--source-manifest',type=Path,required=True);a=p.parse_args();c=a.chrom;root=Path('/project/6033734/homo_pilot')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:samples=[r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba']
def read_gz(path):
 with gzip.open(path,'rt') as f:return list(csv.DictReader(f,delimiter='\t'))
def count_tsv(path):
 with path.open() as f:return sum(1 for _ in csv.DictReader(f,delimiter='\t'))
pairs=read_gz(a.output/f'chr{c}.hca_intersection.tsv.gz');ctrl=read_gz(a.output/f'chr{c}.noncpg_control.tsv.gz')
pc=Counter(r['sample'] for r in pairs);cc=Counter(r['sample'] for r in ctrl)
if set(pc)-set(samples) or set(cc)-set(samples):raise ValueError('unexpected samples')
for s in samples:
 if cc[s]!=20*pc[s]:raise ValueError(f'control sampling mismatch: {s}')
 sub=a.output/f'modern_{s}'
 if count_tsv(sub/f'chr{c}_position_{s}.tsv')!=2*pc[s]:raise ValueError(f'CpG position mismatch: {s}')
 if count_tsv(sub/f'chr{c}_noncpg_position_{s}.tsv')!=cc[s]:raise ValueError(f'control position mismatch: {s}')
 for name in (f'chr{c}_summary_{s}.tsv',f'chr{c}_noncpg_summary_{s}.tsv'):
  if not (sub/name).is_file():raise FileNotFoundError(sub/name)
files=sorted(p for p in a.output.rglob('*') if p.is_file())
manifest=[]
for path in files:
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block)
 manifest.append({'path':str(path.relative_to(a.output)),'size':path.stat().st_size,'sha256':h.hexdigest()})
report={'chromosome':c,'cpg_pair_occurrences':len(pairs),'control_position_occurrences':len(ctrl),'samples':len(samples),'files':manifest,'scope':'staging integrity only; not a scientific or protocol acceptance gate'}
out=a.output/'staging_integrity.json'
with out.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print('Staging integrity checks passed; scientific validation and publication remain')
