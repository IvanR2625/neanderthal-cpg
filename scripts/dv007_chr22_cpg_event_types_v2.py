"""Compute transition/transversion bounds for a chr22 pipeline check only."""
import csv,gzip,subprocess
from collections import Counter,defaultdict
from pathlib import Path
from dv007_position_rules import panel_decode
root=Path('/project/6033734/homo_pilot')
with gzip.open(root/'data_raw/hg38_chr22.fa.gz','rt') as f:
 if next(f).strip()!='>chr22':raise ValueError('FASTA')
 refseq=''.join(x.strip().upper() for x in f)
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:samples=[r['sample'] for r in csv.DictReader(f) if r['selection_group']!='Yoruba']
allcounts={};details=[]
for sample in samples:
 with (root/f'results/tables/DV007_chr22_position_test_v3_{sample}.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 if not rows:continue
 with (root/f'data_work/DV006_chr22_callability_v2_{sample}.tsv').open() as f:g={int(r['position']):r for r in csv.DictReader(f,delimiter='\t')}
 text=subprocess.check_output(['bcftools','query','-f','%POS\\t%REF\\t%ALT[\\t%GT]\\n',str(root/f'data_work/DV006_phased_{sample}.bcf')],text=True)
 panel=defaultdict(list)
 for line in text.splitlines():
  p,ref,alt,gt=line.split('\t');row={'ref':ref,'alts':[] if alt=='.' else alt.split(','),'gt':gt}
  if row not in panel[int(p)]:panel[int(p)].append(row)
 counts=defaultdict(Counter)
 for r in rows:
  if r['status']=='UNC':continue
  anc=r['ancestry'];c=counts[anc];c['n']+=1
  pos=int(r['position']);a=r['archaic'];ev=g[pos];gt=ev['GT'].replace('|','/').split('/')
  ref=refseq[pos-1] if int(ev['record_POS'])!=pos and ev['record_ALT']=='.' else ev['record_REF'];pool=[ref]+([] if ev['record_ALT']=='.' else ev['record_ALT'].split(','))
  if len(gt)!=2 or any(not x.isdigit() or int(x)>=len(pool) for x in gt):raise ValueError('callable position lacks diploid gVCF')
  allele=[pool[int(x)] for x in gt];derived=[x for x in allele if x!=a]
  il,iu=int(r['intro_L']),int(r['intro_U']);c['X_L']+=il;c['X_U']+=iu
  if iu==0:continue
  if len(set(derived))==1:
   typ='TS' if (a,derived[0]) in (('C','T'),('G','A')) else 'TV'
   c[typ+'_L']+=il;c[typ+'_U']+=iu
   if typ=='TS':c['TS_'+a+'_L']+=il;c['TS_'+a+'_U']+=iu
  else:
   phase=panel_decode(panel[pos]);hap={'hap1':0,'hap2':1}[r['haplotype']]
   if phase is not None and sorted(phase)==sorted(allele):
    typ='TS' if (a,phase[hap]) in (('C','T'),('G','A')) else 'TV';c[typ+'_L']+=il;c[typ+'_U']+=iu
    if typ=='TS':c['TS_'+a+'_L']+=il;c['TS_'+a+'_U']+=iu
   else:
    # Both haplotypes disrupted but event type is unknown on each.
    c['type_unassigned','TS_C_L','TS_C_U','TS_G_L','TS_G_U']+=1;c['TS_U']+=iu;c['TV_U']+=iu
 for anc,c in counts.items():
  if c['TS_L']+c['TV_L']>c['X_L'] or c['X_L']>c['X_U'] or c['X_U']>c['n']:raise AssertionError('event arithmetic')
  allcounts[(sample,anc)]=c
out=root/'results/tables/DV007_chr22_cpg_event_type_test_v2.tsv';keys=['n','X_L','X_U','TS_L','TS_U','TV_L','TV_U','type_unassigned','TS_C_L','TS_C_U','TS_G_L','TS_G_U']
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry',*keys]);
 for (sample,anc),c in sorted(allcounts.items()):w.writerow([sample,anc,*[c[k] for k in keys]])
print('Chr22 pipeline test event categories saved; no transition-fraction gate scored.')
