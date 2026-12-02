"""Independently reproduce catalogue ceilings with per-base membership checks."""
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

root = Path('/project/6033734/homo_pilot')
catalogues = Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG')
intervals = defaultdict(lambda: defaultdict(list))
with (root / 'data_work/DV009_partitioned_tracts.tsv').open() as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        if row['primary_neanderthal'] == '1':
            intervals[int(row['chrom'])][row['sample']].append(
                (int(row['start0']), int(row['end0']), row['hap']))
n = Counter()
for chrom in range(1, 23):
    regions = intervals[chrom]
    with gzip.open(catalogues / f'chr{chrom}_unique_ancestral_CG.tsv.gz', 'rt') as stream:
        sites = {int(row['CG_start_pos1']) for row in csv.DictReader(stream, delimiter='\t')}
    for sample, tracts in regions.items():
        # Traverse tract bases independently of the sorted candidate join.
        starts = {x for lo, hi, _ in tracts for x in range(lo + 1, hi) if x in sites}
        ending = {(hi, hap) for _, hi, hap in tracts}
        starting = {(lo, hap) for lo, _, hap in tracts}
        starts.update(pos for pos, hap in ending & starting if pos in sites)
        n[sample] += len(starts)*2
with (root / 'results/tables/DV009_G1_catalogue_upper_bound.tsv').open() as stream:
    expected = {row['sample']: int(row['candidate_positions_upper_bound'])
                for row in csv.DictReader(stream, delimiter='\t')}
if any(n[sample] != count for sample, count in expected.items()) or n.keys() - expected.keys():
    raise SystemExit('Independent candidate ceiling counts disagree')
print('Independent match for', len(expected), 'individuals and', sum(n.values()), 'positions.')
