"""DV-008 partition of trimmed half-open tracts for one sample/chromosome.

Each input dict has start, end, hap, ancestry and an auditable unique tract_id.
The returned non-overlapping segments retain all contributing tract IDs.
"""
from collections import defaultdict

def partition(tracts):
 events=defaultdict(lambda:{'start':[],'end':[]}); ids=set()
 for r in tracts:
  a,b=r['start'],r['end'];h=r['hap'];anc=r['ancestry'];tid=r['tract_id']
  if not isinstance(a,int) or not isinstance(b,int) or not 0<=a<b:raise ValueError('invalid half-open tract')
  if h not in ('hap1','hap2') or anc not in ('Neanderthal','Denisova','Both'):raise ValueError('unknown label')
  if tid in ids:raise ValueError('duplicate tract ID')
  ids.add(tid);events[a]['start'].append(r);events[b]['end'].append(r)
 active={};previous=None;segments=[]
 for p in sorted(events):
  if previous is not None and previous<p and active:
   by={h:set() for h in ('hap1','hap2')}
   for r in active.values():by[r['hap']].add(r['ancestry'])
   both_haps=bool(by['hap1']) and bool(by['hap2'])
   for h in ('hap1','hap2'):
    labels=by[h]
    if not labels:continue
    ambiguous=len(labels)>1
    primary=('Neanderthal' in labels and not ambiguous and not both_haps)
    denisova=('Denisova' in labels and not ambiguous)
    ids_here=tuple(sorted(r['tract_id'] for r in active.values() if r['hap']==h))
    segments.append({'start':previous,'end':p,'hap':h,'ancestries':tuple(sorted(labels)),
       'contributing_tracts':ids_here,'ancestry_ambiguous':ambiguous,
       'both_haplotypes_introgressed':both_haps,'primary_neanderthal':primary,
       'descriptive_denisova':denisova,'opposite_control_eligible':primary})
  for r in events[p]['end']:del active[r['tract_id']]
  for r in events[p]['start']:active[r['tract_id']]=r
  previous=p
 return segments
