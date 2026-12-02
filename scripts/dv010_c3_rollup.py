"""Sum callable and disrupted archaic leave-one-out counts across autosomes."""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

FIELDS = ('pair_intact', 'called', 'unknown', 'nonintact')
TARGETS = {'Vindija33.19', 'Altai', 'Chagyrskaya'}
root = Path(sys.argv[1])
totals = defaultdict(Counter)
for chrom in range(1, 23):
    base = root / 'data_work'
    folder = (base / 'DV009_autosomes' / f'chr{chrom}' if chrom < 22
              else base / 'DV009_chr22_validated_workflow_28592114')
    with (folder / f'chr{chrom}.C3.tsv').open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if len(rows) != 3 or {row['target'] for row in rows} != TARGETS:
        raise ValueError(f'Unexpected C3 targets for chromosome {chrom}')
    for row in rows:
        counts = {field: int(row[field]) for field in FIELDS}
        if (counts['called'] + counts['unknown'] != counts['pair_intact']
                or not 0 <= counts['nonintact'] <= counts['called']
                or counts['unknown'] < 0):
            raise ValueError(f'Inconsistent C3 counts on chromosome {chrom}')
        totals[row['target']].update(counts)
with Path(sys.argv[2]).open('x', newline='') as stream:
    writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
    writer.writerow(('target', *FIELDS, 'fraction_nonintact'))
    for target, counts in sorted(totals.items()):
        writer.writerow((target, *(counts[field] for field in FIELDS),
                         counts['nonintact'] / counts['called']))
