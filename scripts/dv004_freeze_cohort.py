"""Select first eligible unrelated candidates, using the frozen KING results."""
import csv
from pathlib import Path
root = Path('/project/6033734/homo_pilot')
with (root/'data_work/dv004_candidates.tsv').open() as f:
    candidates = list(csv.DictReader(f, delimiter='\t'))
kin = {}
with (root/'data_work/dv004_king_chr22.kin0').open() as f:
    for row in csv.DictReader(f, delimiter='\t'):
        pair = frozenset((row['#IID1'], row['IID2']))
        if len(pair) != 2 or pair in kin:
            raise ValueError('duplicate or invalid kinship pair')
        value = float(row['KINSHIP'])
        if value != value:
            raise ValueError('missing kinship value')
        kin[pair] = value
assert len(kin) == len(candidates)*(len(candidates)-1)//2
selected = []
for group in ('French','Han','Papuan','Yoruba'):
    count = 0
    for row in sorted((r for r in candidates if r['selection_group'] == group), key=lambda r:r['sample']):
        if any(kin[frozenset((row['sample'], prev['sample']))] > 0.0884 for prev in selected):
            continue
        selected.append(row); count += 1
        if count == 5:
            break
    if count != 5:
        raise ValueError(f'Insufficient unrelated candidates for {group}: {count}')
output = root/'results/tables/T2_pilot_individuals.csv'
with output.open('x',newline='') as f:
    writer = csv.DictWriter(f,fieldnames=['sample','population','selection_group'])
    writer.writeheader(); writer.writerows(selected)
for row in selected:
    print(row['sample'],row['population'],row['selection_group'])
