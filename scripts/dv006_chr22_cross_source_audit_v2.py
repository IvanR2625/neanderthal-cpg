"""Compare quality-qualified gVCF and phased-panel calls without mutation scoring."""
import csv,math,subprocess,sys
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot');s=sys.argv[1]
evidence={}
with (root/f'data_work/DV006_chr22_callability_v2_{s}.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):evidence[int(r['position'])]=r
c=Counter();bcf=root/f'data_work/DV006_phased_{s}.bcf'; calls={}
if evidence:
 text=subprocess.check_output(['bcftools','query','-f','%POS\\t%REF\\t%ALT[\\t%GT]\\n',str(bcf)],text=True)
 for line in text.splitlines():
  pos,ref,alt,gt=line.split('\t');pos=int(pos)
  if pos in calls:
   c['duplicate_BCF_positions']+=1
   if calls[pos]!=(ref,alt,gt): c['conflicting_BCF_positions']+=1
   continue
  calls[pos]=(ref,alt,gt)

def alleles(ref,alt,gt):
 pool=[ref]+([] if alt=='.' else alt.split(',')); p=gt.replace('|','/').split('/')
 if len(p)!=2 or any(not x.isdigit() or int(x)>=len(pool) for x in p):return None
 return tuple(sorted(pool[int(x)] for x in p))
for pos,r in evidence.items():
 c['requested_positions']+=1
 if r['evidence_status']!='gq30_record':c['no_gq30_record']+=1;continue
 c['gq30_record']+=1
 gpos=int(r['record_POS']);gend=int(r['record_END']);gref=r['record_REF'];galt=r['record_ALT'];ggt=r['GT']
 bg=calls.get(pos)
 if bg is None:
  c['no_phased_record']+=1
  if gpos==pos and gend==pos and galt!='.' and any(x.isdigit() and int(x)>0 for x in ggt.replace('|','/').split('/')):c['gvcf_nonref_no_phased_record']+=1
  continue
 c['phased_record']+=1;bref,balt,bgt=bg
 if '|' not in bgt:c['unphased_or_missing_phased_GT']+=1
 if len(bref)!=1 or any(len(x)!=1 for x in balt.split(',')):c['complex_phased_record']+=1;continue
 if galt=='.' and ggt.replace('|','/')=='0/0':
  ba=alleles(bref,balt,bgt)
  if ba is not None and len(bref)==1:
   c['reference_block_comparable']+=1
   if ba!=(bref,bref):
    c['reference_block_disagreement']+=1
    print('BLOCK_DISAGREEMENT',s,pos,'gvcf block',gpos,gend,ggt,'phased',bref,balt,bgt)
 if gpos==pos and gend==pos:
  ga=alleles(gref,galt,ggt);ba=alleles(bref,balt,bgt)
  if ga is not None and ba is not None and all(len(x)==1 for x in ga+ba):
   c['directly_comparable']+=1
   if ga!=ba:
    c['direct_genotype_disagreement']+=1
    print('DISAGREEMENT',s,pos,'gvcf',gref,galt,ggt,'phased',bref,balt,bgt)
out=root/f'results/tables/DV006_cross_source_v2_{s}.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['metric','count']);w.writerows(sorted(c.items()))
print(s,dict(c),'QC only; no disruption outcome.')
