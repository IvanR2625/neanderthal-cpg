"""Bound G1 opportunities using only necessary mapping and archaic masks."""
import bisect
import csv
import gzip
import math
import sys
import subprocess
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
chain = catalogues.parents[2] / 'phase3_methylation/data/reference/hg19ToHg38.over.chain.gz'
blocks = defaultdict(list)
with gzip.open(chain, 'rt') as stream:
    for line in stream:
        cols = line.split()
        if not cols:
            continue
        if cols[0] == 'chain':
            _, _, dest, _, target_strand, t, _, query, qsize, strand, q, _, chain_id = cols
            if target_strand != '+':
                raise ValueError('Unexpected target strand')
            t, q, qsize = int(t), int(q), int(qsize)
            continue
        size = int(cols[0])
        start = q if strand == '+' else qsize - q - size
        blocks[query].append((start, start + size, dest, t, strand, chain_id))
        t += size
        q += size
        if len(cols) == 3:
            t += int(cols[1])
            q += int(cols[2])

counts = Counter()
scratch = Path(sys.argv[2])
scratch.mkdir()
base = 'https://ftp.eva.mpg.de/neandertal'
for chrom in range(1, 23):
    label = f'chr{chrom}'
    mask_tracks = []
    for path in (f'Vindija/FilterBed/Vindija33.19/{label}_mask.bed.gz',
                 f'Vindija/FilterBed/Altai/{label}_mask.bed.gz',
                 f'Chagyrskaya/FilterBed/{label}_mask.bed.gz'):
        local = scratch / (path.replace('/', '_'))
        subprocess.run(['curl', '-fsSL', '--retry', '2', '--connect-timeout', '20',
                        '--max-time', '120', '-o', str(local), f'{base}/{path}'], check=True)
        with gzip.open(local, 'rt') as stream:
            ranges = sorted(tuple(map(int, line.split()[1:3])) for line in stream)
        merged = []
        for start, end in ranges:
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        mask_tracks.append(([start for start, _ in merged], [end for _, end in merged]))
    def covered(track, lo, hi):
        starts, ends = track
        index = bisect.bisect_right(starts, lo) - 1
        return index >= 0 and hi < ends[index]

    chrom_blocks = sorted(blocks[label])
    starts = [row[0] for row in chrom_blocks]
    maxends = []
    for row in chrom_blocks:
        maxends.append(max(maxends[-1] if maxends else 0, row[1]))
    def map_base(pos):
        i = bisect.bisect_right(starts, pos) - 1
        hits = []
        while i >= 0 and maxends[i] > pos:
            start, end, dest, t, strand, chain_id = chrom_blocks[i]
            if start <= pos < end:
                target = t + (pos - start if strand == '+' else end - 1 - pos)
                hits.append((dest, target, strand, chain_id))
            i -= 1
        return hits[0] if len(hits) == 1 else None

    def passes_masks(pos):
        x, y = map_base(pos - 1), map_base(pos)
        if x is None or y is None or x[0] != label or y[0] != label or x[2:] != y[2:] or abs(x[1]-y[1]) != 1:
            return False
        lo, hi = sorted((x[1], y[1]))
        return covered(mask_tracks[0], lo, hi) and any(covered(track, lo, hi) for track in mask_tracks[1:])

    with gzip.open(catalogues / f'{label}_unique_ancestral_CG.tsv.gz', 'rt') as stream:
        positions = [int(row['CG_start_pos1']) for row in csv.DictReader(stream, delimiter='\t')]
    candidates = list(intersect(positions, intervals[chrom]))
    retained = {pos for pos in {row[1] for row in candidates} if passes_masks(pos)}
    counts.update(row[0] for row in candidates if row[1] in retained)
    print(label, len(candidates), sum(row[1] in retained for row in candidates), flush=True)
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
