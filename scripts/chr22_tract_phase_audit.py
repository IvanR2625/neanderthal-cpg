"""Reproduce the existing chromosome 22 classifications for the frozen cohort."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

project = Path(sys.argv[1])
source_dir = project.parent / 'hominid_methyl_evolution/phase2_homo/results/genotype_validation'

def read(path, delimiter='\t'):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))

cohort = {r['sample'] for r in read(project/'results/tables/T2_pilot_individuals_genomewide.csv', ',')
          if r['selection_group'] != 'Yoruba'}
assert len(cohort) == 15
raw = read(source_dir/'chr22_segment_phase_concordance.tsv')
reconciled = read(source_dir/'chr22_reconciled_introgression_segments.tsv')
assert len(raw) == len(reconciled)
rows = []
summary = {}
for original, updated in zip(raw,reconciled,strict=True):
    assert all(updated[k] == value for k,value in original.items())
    if (original['sample'] not in cohort or original['ancestry'] != 'Neanderthal'
            or float(original['mean_prob']) < .95 or int(original['end'])-int(original['start']) < 50000):
        continue
    n, a, b = (int(original[k]) for k in ('informative_heterozygous',
        'derived_on_assigned_hap','derived_on_opposite_hap'))
    assert a+b == n
    status = 'INSUFFICIENT' if n < 3 else 'AGREE' if 5*a >= 4*n else 'REVERSE' if 5*a <= n else 'MIXED'
    assert status == updated['phase_status']
    counts = summary.setdefault(status,Counter())
    counts.update(tracts=1, informative=n, original_support=a, opposite_support=b,
                  unanimous=int(n>0 and (a==n or b==n)), zero_markers=int(n==0))
    rows.append([original[k] for k in ('sample','start','end','haplotype')] +
                [status, updated['inferred_VCF_haplotype'], n, a, b])
with Path(sys.argv[2]).open('x',newline='') as stream:
    writer = csv.writer(stream,delimiter='\t')
    writer.writerow('sample start end source_copy phase_status reconciled_copy informative source_support opposite_support'.split())
    writer.writerows(rows)
print(json.dumps({'eligible_tracts':len(rows),'participants_with_tracts':len({r[0] for r in rows}),
                  'phase_status':summary},indent=2))
