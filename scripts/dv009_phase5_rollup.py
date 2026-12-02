"""Combine verified chromosome summaries and evaluate the frozen feasibility gate."""
import argparse
import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median

COUNTS = ('positions', 'n', 'agree', 'gvcf_governed', 'unassigned', 'UNC',
          'intro_L', 'intro_U', 'opp_L', 'opp_U')


def read_counts(path, sample):
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if not rows:
        return Counter({field: 0 for field in COUNTS})
    if len(rows) != 1 or rows[0]['sample'] != sample or rows[0]['ancestry'] != 'Neanderthal':
        raise ValueError(f'Unexpected sample or ancestry in {path}')
    return Counter({field: int(rows[0][field]) for field in COUNTS})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    project = args.project
    with (project / 'results/tables/T2_pilot_individuals_genomewide.csv').open() as stream:
        cohort = {row['sample']: row['selection_group'] for row in csv.DictReader(stream)
                  if row['selection_group'] != 'Yoruba'}
    if len(cohort) != 15:
        raise ValueError('Expected 15 primary participants')
    roots = {
        chrom: project / 'data_work/DV009_autosomes' / f'chr{chrom}'
        for chrom in range(1, 22)
    }
    roots[22] = project / 'data_work/DV009_chr22_validated_workflow_28592114'
    totals = {sample: Counter() for sample in cohort}
    hca_sites = 0
    for chrom, root in roots.items():
        integrity = json.loads((root / 'staging_integrity.json').read_text())
        if integrity['chromosome'] != chrom or integrity['samples'] != 15:
            raise ValueError(f'Unexpected integrity metadata for chromosome {chrom}')
        with gzip.open(root / f'chr{chrom}.d4_status.tsv.gz', 'rt') as stream:
            hca_sites += sum(row['GQ30'] == 'HCA' for row in csv.DictReader(stream, delimiter='\t'))
        for sample in cohort:
            totals[sample].update(read_counts(
                root / f'modern_{sample}' / f'chr{chrom}_summary_{sample}.tsv', sample))
    if hca_sites < 1_000_000:
        status = 'D4_STOP'
    else:
        status = None
    p = -math.expm1(1621 * math.log1p(-9.72e-8))
    expected = [totals[sample]['n'] * p for sample in cohort]
    midpoint, total = median(expected), sum(expected)
    population_expected = Counter()
    for sample, population in cohort.items():
        population_expected[population] += totals[sample]['n'] * p
    if set(population_expected) != {'French', 'Han', 'Papuan'}:
        raise ValueError('Unexpected DV-010 population pools')
    if status is None:
        pool_values = list(population_expected.values())
        status = ('EXPLORATORY_GO' if median(pool_values) >= 10 and min(pool_values) >= 5
                  else 'K2_STOP')
    args.output.mkdir()
    with (args.output / 'T3_counts_and_expected.csv').open('x', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['sample', 'population', *COUNTS, 'p', 'E', 'SD', 'relative_SE'])
        for (sample, population), e in zip(cohort.items(), expected):
            counts = totals[sample]
            if counts['positions'] != counts['n'] + counts['UNC']:
                raise ValueError(f'Inconsistent counts for {sample}')
            writer.writerow([sample, population, *(counts[k] for k in COUNTS),
                             p, e, math.sqrt(e), 1 / math.sqrt(e) if e else 'NA'])
    report = {'HCA_dinucleotides': hca_sites, 'median_E_i': midpoint, 'total_E': total,
              'callable_positions': sum(v['n'] for v in totals.values()), 'status': status,
              'population_expected': dict(population_expected),
              'population_median_E': median(population_expected.values()),
              'analysis_label': 'EXPLORATORY'}
    (args.output / 'G1_feasibility.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
