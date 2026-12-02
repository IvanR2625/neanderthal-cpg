"""Pure DV-006 D4 rules; provenance and coordinate transfer are upstream."""
import math
CAUSES=('outside_mask','no_record','gq_low_or_missing','non_snv_or_ambiguous','mapping_failure','ref_mismatch','vindija_not_intact','no_second_neanderthal_intact','third_neanderthal_nonintact','other')
COMP=str.maketrans('ACGT','TGCA')
def base(e, target, strand, threshold=30):
 if not e['mask']:return 'outside_mask',None
 if not e['record']:return 'no_record',None
 if threshold is not None:
  try:q=float(e['gq'])
  except (TypeError,ValueError):return 'gq_low_or_missing',None
  if not math.isfinite(q) or q<threshold:return 'gq_low_or_missing',None
 ref,alt,gt=e['ref'],e['alt'],e['gt']
 if ref not in ('A','C','G','T') or (alt!='.' and alt not in ('A','C','G','T')):return 'non_snv_or_ambiguous',None
 alleles=[ref] if alt=='.' else [ref,alt]
 parts=gt.replace('|','/').split('/')
 if len(parts)!=2 or any(not x.isdigit() or int(x)>=len(alleles) for x in parts):return 'non_snv_or_ambiguous',None
 if not e['source_ref_match'] or target not in ('A','C','G','T'):return 'ref_mismatch',None
 lifted=ref if strand=='+' else ref.translate(COMP)
 if strand not in ('+','-') or lifted!=target:return 'ref_mismatch',None
 gen=[alleles[int(x)] for x in parts]
 if strand=='-':gen=[x.translate(COMP) for x in gen]
 return 'ok',gen

def pair(c,g,target_c,target_g,strand,threshold=30):
 checks=[base(c,target_c,strand,threshold),base(g,target_g,strand,threshold)]
 fails=[x for x,_ in checks if x!='ok']
 if fails:return min(fails,key=CAUSES.index)
 if checks[0][1]==['C','C'] and checks[1][1]==['G','G']:return 'intact'
 return 'nonintact'

def decide(v,a,c):
 # Called nonintact second or third genomes are forbidden by D4.
 if v not in ('intact','nonintact'):return v
 if v=='nonintact':return 'vindija_not_intact'
 if a=='intact' and c=='intact':return 'HCA'
 if (a=='intact' and c=='nonintact') or (c=='intact' and a=='nonintact'):return 'third_neanderthal_nonintact'
 if a=='intact' or c=='intact':return 'HCA' # other genome is uncertain, not confidently nonintact
 if a=='nonintact' and c=='nonintact':return 'no_second_neanderthal_intact'
 # No acceptable second genome: record the earliest actual disqualifying evidence.
 failed=[s for s in (a,c) if s not in ('intact','nonintact')]
 if failed:return min(failed,key=CAUSES.index)
 return 'other'
