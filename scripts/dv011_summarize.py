"""Calculate DV-011 diagnostic summaries from the two job outputs."""
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

directory = Path(sys.argv[1])
fields = ('n', 'intro_L', 'intro_U', 'opp_L', 'opp_U')
strata = defaultdict(dict)
with (directory/'strata.tsv').open() as f:
    for row in csv.DictReader(f, delimiter='\t'):
        key = row['context'], row['stratum'], row['level']
        strata[key][row['sample']] = Counter({k:int(row[k]) for k in fields})

def metrics(cpg, non):
    control = sum(non.values(), Counter())
    p = -math.expm1(1621 * math.log1p(-9.72e-8/9.5))
    compared = [v for v in cpg.values() if v['n']]
    return {
        'noncpg_n': control['n'],
        'rho_non_L': control['intro_L']/control['n']/p if control['n'] else None,
        'rho_non_U': control['intro_U']/control['n']/p if control['n'] else None,
        'people_compared': len(compared),
        'opposite_higher_L': sum(v['opp_L'] > v['intro_L'] for v in compared),
        'opposite_higher_U': sum(v['opp_U'] > v['intro_U'] for v in compared),
    }

baseline = {c:strata[c,'all','all'] for c in ('CpG','non-CpG')}
result = {'baseline':metrics(baseline['CpG'],baseline['non-CpG']), 'exclusions':{}}
choices = {(dim, level) for _,dim,level in strata if dim != 'all'}
choices.update(('individual',sample) for sample in baseline['CpG'])
for dim,level in sorted(choices):
    retained = {}
    for context, people in baseline.items():
        if dim == 'individual':
            retained[context] = {s:c for s,c in people.items() if s != level}
        else:
            excluded = strata[context,dim,level]
            retained[context] = {s:c-excluded.get(s,Counter()) for s,c in people.items()}
    result['exclusions'][f'{dim}/{level}'] = metrics(retained['CpG'],retained['non-CpG'])

sharing = defaultdict(Counter)
with (directory/'sharing.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        sharing[row['sample']].update({k:int(row[k]) for k in ('n','intro_shared','opp_shared')})
result['label_test'] = {}
for sample in sorted(baseline['CpG']):
    c = sharing[sample]
    n = c['n']
    result['label_test'][sample] = {
        'tract_marker_comparisons':n,
        'intro_sharing':c['intro_shared']/n if n else None,
        'opposite_sharing':c['opp_shared']/n if n else None,
        'status':('UNINFORMATIVE' if not n else
                  'PASS' if 10*c['intro_shared'] >= 7*n and 10*c['opp_shared'] <= 3*n else 'FAIL')
    }
with (directory/'diagnostic_summary.json').open('x') as f:
    json.dump(result,f,indent=2)
    f.write('\n')
