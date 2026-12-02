"""Audit paired CpG positions against source phase labels and compare bounds."""
import bisect
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

root = Path(sys.argv[1])
source = Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
intervals = defaultdict(list)
with (root / 'data_work/DV009_partitioned_tracts.tsv').open() as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        if row['primary_neanderthal'] == '1':
            key = (int(row['chrom']), row['sample'])
            intervals[key].append((int(row['start0']), int(row['end0']), row['hap']))
counts = defaultdict(Counter)
checked = 0
for chrom in range(1, 23):
    tracts = defaultdict(list)
    with (source / f'chr{chrom}_reconciled_introgression_segments.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            if (row['ancestry'] == 'Neanderthal'
                    and row['phase_status'] in ('AGREE', 'REVERSE')
                    and float(row['mean_prob']) >= .95 and int(row['end']) - int(row['start']) >= 50000):
                tracts[row['sample']].append((int(row['start']) + 10000,
                    int(row['end']) - 10000, row['inferred_VCF_haplotype']))
    folder = (root / 'data_work/DV009_autosomes' / f'chr{chrom}' if chrom < 22
              else root / 'data_work/DV009_chr22_validated_workflow_28592114')
    pairs = defaultdict(dict)
    with gzip.open(folder / f'chr{chrom}.hca_intersection.tsv.gz', 'rt') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            start = int(row['hg38_C_1based'])
            sample, hap = row['sample'], row['inferred_VCF_haplotype']
            for pos in (start, start + 1):
                if pos in pairs[sample]:
                    raise ValueError('Duplicate paired candidate')
                pairs[sample][pos] = hap
    for path in sorted(folder.glob(f'modern_*/chr{chrom}_events_*.tsv')):
        sample = path.parent.name.removeprefix('modern_')
        eligible = sorted(intervals[chrom, sample])
        starts = [item[0] for item in eligible]
        with path.open() as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                pos = int(row['position'])
                hap = row['haplotype']
                if pairs[sample].pop(pos, None) != hap:
                    raise ValueError(f'Candidate/event phase disagreement: {chrom}, {sample}, {pos}')
                i = bisect.bisect_right(starts, pos - 1) - 1
                if i < 0 or not pos <= eligible[i][1] or eligible[i][2] != hap:
                    raise ValueError(f'Tract partition disagreement: {chrom}, {sample}, {pos}')
                if not any(a < pos <= b and h == hap for a,b,h in tracts[sample]):
                    raise ValueError(f'Source phase disagreement: {chrom}, {sample}, {pos}')
                checked += 1
                if row['status'] != 'UNC':
                    counts[sample]['n'] += 1
                    for field in ('intro_L', 'intro_U', 'opp_L', 'opp_U'):
                        counts[sample][field] += int(row[field])
    if any(pairs.values()):
        raise ValueError(f'Missing event positions: chromosome {chrom}')
report = {'source_phase_positions_verified': checked, 'sample_counts': counts,
          'opposite_higher_on_matched_lower_bounds': sum(c['opp_L'] > c['intro_L'] for c in counts.values()),
          'opposite_higher_on_matched_upper_bounds': sum(c['opp_U'] > c['intro_U'] for c in counts.values())}
with Path(sys.argv[2]).open('x') as stream:
    json.dump(report, stream, indent=2)
    stream.write('\n')
