"""DV-007 per-position bounds; returns no biological decisions beyond a locus.

Inputs are actual bases after upstream reference/coordinate validation. Panel
rows must include every overlapping record, including any indel/symbolic allele.
"""
import math
BASES={'A','C','G','T'}
def panel_decode(rows):
 if not rows:return None
 refs={r['ref'] for r in rows}
 if len(refs)!=1:return None
 ref=next(iter(refs));values=[ref,ref];used=[False,False]
 for row in rows:
  alleles=[ref]+row['alts'];parts=row['gt'].split('|')
  if len(parts)!=2 or any(not x.isdigit() or int(x)>=len(alleles) for x in parts):return None
  for i,x in enumerate(parts):
   a=alleles[int(x)]
   if a!=ref:
    if used[i]:return None
    values[i]=a;used[i]=True
 return tuple(values)

def classify(archaic,gvcf,panel_rows,intro_hap):
 """Return intro/opposite L and U, class, and panel agreement indicator.

 gvcf: {'ref': base, 'alts': list, 'gt': GT, 'gq': number or None,
        'callable': bool, 'complex_overlap': bool}
 panel rows: dictionaries of ref, alts, gt and optional complex_overlap.
 """
 if archaic not in BASES or intro_hap not in (0,1):raise ValueError('invalid archaic base/haplotype')
 if not gvcf['callable'] or gvcf.get('complex_overlap',False) or any(r.get('complex_overlap',False) for r in panel_rows):return {'status':'UNC'}
 try:q=float(gvcf['gq'])
 except (TypeError,ValueError):return {'status':'UNC'}
 if not math.isfinite(q) or q<30:return {'status':'UNC'}
 if any(a not in BASES for a in [gvcf['ref'],*gvcf['alts']]):return {'status':'UNC'}
 if any(r['ref'] not in BASES or any(a not in BASES for a in r['alts']) for r in panel_rows):return {'status':'UNC'}
 pool=[gvcf['ref']]+gvcf['alts'];gt=gvcf['gt'].replace('|','/').split('/')
 if len(gt)!=2 or any(not x.isdigit() or int(x)>=len(pool) for x in gt):return {'status':'UNC'}
 alleles=tuple(pool[int(x)] for x in gt);panel=panel_decode(panel_rows)
 agreement=panel is not None and sorted(panel)==sorted(alleles)
 n=sum(a!=archaic for a in alleles)
 if n==0:return {'status':'RET','intro_L':0,'intro_U':0,'opp_L':0,'opp_U':0,'panel_agree':agreement}
 if n==2:return {'status':'assigned_homo_or_both_nonarchaic','intro_L':1,'intro_U':1,'opp_L':1,'opp_U':1,'panel_agree':agreement}
 if agreement:
  i=int(panel[intro_hap]!=archaic);o=int(panel[1-intro_hap]!=archaic)
  return {'status':'assigned_heterozygous','intro_L':i,'intro_U':i,'opp_L':o,'opp_U':o,'panel_agree':True}
 return {'status':'unassigned','intro_L':0,'intro_U':1,'opp_L':0,'opp_U':1,'panel_agree':False}
