"""Recover oriented mutation types without inventing phase for unassigned calls."""
from dv007_position_rules import panel_decode

def event_kind(archaic,observed):
 if observed==archaic:return 'RET'
 if archaic not in 'ACGT' or observed not in 'ACGT':raise ValueError('invalid base')
 return 'TS' if (archaic,observed) in {('C','T'),('G','A'),('A','G'),('T','C')} else 'TV'

def events(archaic,gv,panel,hap,status):
 if status=='UNC':return ('UNC','UNC')
 if status=='unassigned':return ('UNASSIGNED','UNASSIGNED')
 alleles=[gv['ref']]+gv['alts']; gt=gv['gt'].replace('|','/').split('/')
 calls=[alleles[int(x)] for x in gt]; decoded=panel_decode(panel)
 if status=='RET':return ('RET','RET')
 if status=='assigned_heterozygous':
  if decoded is None or sorted(decoded)!=sorted(calls):raise ValueError('phase evidence mismatch')
  return event_kind(archaic,decoded[hap]),event_kind(archaic,decoded[1-hap])
 if status=='assigned_homo_or_both_nonarchaic':
  # Different non-archaic alleles may be unphased: both disruptions are known,
  # but their individual mutation types need not be assigned to a haplotype.
  kinds=[event_kind(archaic,x) for x in calls]
  if kinds[0]==kinds[1]:return (kinds[0],kinds[0])
  if decoded is not None and sorted(decoded)==sorted(calls):return event_kind(archaic,decoded[hap]),event_kind(archaic,decoded[1-hap])
  return ('DISRUPTED_TYPE_UNRESOLVED','DISRUPTED_TYPE_UNRESOLVED')
 raise ValueError(f'unknown status {status}')
