"""Save five source-evidence examples per sample when chr22 sites exist."""
import csv,subprocess
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:samples=[r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba']
out=root/'results/tables/DV007_chr22_five_examples.tsv'
with out.open('x',newline='') as dest:
 w=csv.writer(dest,delimiter='\t',lineterminator='\n');w.writerow(['sample','position','ancestry','intro_haplotype','archaic','gvcf_GT','gvcf_GQ','panel_records','status','intro_L','intro_U','opp_L','opp_U'])
 for s in samples:
  with (root/f'results/tables/DV007_chr22_position_test_v3_{s}.tsv').open() as f:r=[x for x in csv.DictReader(f,delimiter='\t') if x['status']!='UNC'][:5]
  if not r:print(s,'no callable chr22 examples');continue
  if len(r)<5:raise ValueError(f'{s}: fewer than five examples')
  with (root/f'data_work/DV006_chr22_callability_v2_{s}.tsv').open() as f:g={int(x['position']):x for x in csv.DictReader(f,delimiter='\t')}
  bcf=root/f'data_work/DV006_phased_{s}.bcf';text=subprocess.check_output(['bcftools','query','-f','%POS\\t%REF\\t%ALT[\\t%GT]\\n',str(bcf)],text=True)
  panel={}
  for line in text.splitlines():
   p,ref,alt,gt=line.split('\t');panel.setdefault(int(p),[]).append(f'{ref}>{alt}:{gt}')
  for x in r:
   p=int(x['position']);call=g[p]
   w.writerow([s,p,x['ancestry'],x['haplotype'],x['archaic'],call['GT'],call['GQ'],','.join(panel.get(p,[])) or 'no panel record',x['status'],x['intro_L'],x['intro_U'],x['opp_L'],x['opp_U']])
  print(s,'five examples saved')
