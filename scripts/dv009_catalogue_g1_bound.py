"""Bound G1 opportunities using ancestral candidates before archaic and modern QC."""
import csv
import gzip
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from dv009_intersect_hca import intersect

root = Path('/project/6033734/homo_pilot')
catalogues = Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG')
intervals = defaultdict(list)
with (root / 'data_work/DV009_partitioned_tracts.tsv').open() as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        if row['primary_neanderthal'] == '1':
            intervals[int(row['chrom'])].append(row)
with (root / 'results/tables/T2_pilot_individuals_genomewide.csv').open() as stream:
    samples = {row['sample']: row['selection_group'] for row in csv.DictReader(stream)
               if row['selection_group'] != 'Yoruba'}
counts = Counter()
for chrom in range(1, 23):
    with gzip.open(catalogues / f'chr{chrom}_unique_ancestral_CG.tsv.gz', 'rt') as stream:
        positions = [int(row['CG_start_pos1']) for row in csv.DictReader(stream, delimiter='\t')]
    counts.update(row[0] for row in intersect(positions, intervals[chrom]))
if counts.keys() - samples.keys():
    raise ValueError('Unexpected sample in primary intervals')
p = -math.expm1(1621 * math.log1p(-9.72e-8))
expected = {}
with Path(sys.argv[1]).open('x', newline='') as stream:
    writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
    writer.writerow(['sample', 'population', 'candidate_positions_upper_bound', 'E_upper_bound'])
    for sample, population in samples.items():
        expected[sample] = 2 * p * counts[sample]
        writer.writerow([sample, population, 2 * counts[sample], expected[sample]])
print('Median E upper bound', median(expected.values()))
print('Total E upper bound', sum(expected.values()))
