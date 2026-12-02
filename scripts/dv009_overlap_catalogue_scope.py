"""Count catalogue opportunities overlapping uncertain phase; no D4 or outcomes."""
import bisect,csv,gzip
from collections import Counter,defaultdict
from pathlib import Path
root=Path('/project/6033734/homo_pilot');base=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG');segments=defaultdict(list)
with (root/'results/tables/DV009_unresolved_primary_overlap.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):segments[int(r['chrom'])].append(r)
counts=Counter()
for ch,rows in segments.items():
 with gzip.open(base/f'chr{ch}_unique_ancestral_CG.tsv.gz','rt') as f:sites=sorted(int(r['CG_start_pos1']) for r in csv.DictReader(f,delimiter='\t'))
 for r in rows:
  a,b=int(r['overlap_start0']),int(r['overlap_end0']);i=bisect.bisect_left(sites,a+1);j=bisect.bisect_right(sites,b-1)
  counts[(ch,r['sample'])]+=j-i
out=root/'results/tables/DV009_unresolved_overlap_ancestral_scope.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','sample','ancestral_candidate_pairs_within_overlap'])
 for (ch,s),n in sorted(counts.items()):w.writerow([ch,s,n])
print('candidate-pair sample occurrences',sum(counts.values()),'groups',len(counts),'not D4-qualified or biological outcomes')
