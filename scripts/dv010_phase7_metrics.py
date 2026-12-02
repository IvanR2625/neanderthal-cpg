"""Compute Phase 7 diagnostic quantities from the G1-approved block table."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from dv007_estimators import event_probability, paired_block_bootstrap

FIELDS = ('n', 'intro_L', 'intro_U', 'opp_L', 'opp_U', 'TS',
          'TV', 'C_to_T', 'G_to_A', 'UNASSIGNED', 'DISRUPTED_TYPE_UNRESOLVED')
CONTEXTS = ('CpG', 'non-CpG')


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def diagnostic_metrics(path):
    by_context = {context: Counter() for context in CONTEXTS}
    per_person = defaultdict(Counter)
    noncpg = defaultdict(Counter)
    keys = set()
    with gzip.open(path, 'rt', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            context = row['context']
            sample = row['sample']
            block = (int(row['chromosome']), int(row['block_start_1based']))
            key = (*block, sample, context)
            if key in keys:
                raise ValueError(f'Duplicate block row: {key}')
            keys.add(key)
            counts = Counter({field: int(row[field]) for field in FIELDS})
            by_context[context].update(counts)
            if context == 'CpG':
                per_person[sample].update(counts)
            else:
                noncpg[block].update(counts)
    cpg, non = (by_context[context] for context in CONTEXTS)
    probabilities = {
        context: {side: [ratio(counts[f'{side}_{bound}'], counts['n']) for bound in ('L', 'U')]
                  for side in ('intro', 'opp')}
        for context, counts in by_context.items()
    }
    if not cpg['n'] or not non['n']:
        raise ValueError('Missing callable CpG or non-CpG records')
    p_non = event_probability(9.72e-8 / 9.5, 1621)
    non_counts = [noncpg[block] for block in sorted(noncpg)]
    n = np.array([[counts['n']] for counts in non_counts])
    non_intervals = {}
    for bound in ('L', 'U'):
        x = np.array([[counts[f'intro_{bound}']] for counts in non_counts])
        bootstrap = paired_block_bootstrap(x, n) / p_non
        non_intervals[bound] = np.percentile(bootstrap, [2.5, 97.5]).tolist()

    def ci_order(counts):
        if not counts['n']:
            return 'no_callable_positions'
        if counts['opp_L'] > counts['intro_U']:
            return 'opposite_higher'
        if counts['opp_U'] <= counts['intro_L']:
            return 'opposite_not_higher'
        return 'unresolved'

    c_lo, c_hi = probabilities['CpG']['intro']
    n_lo, n_hi = probabilities['non-CpG']['intro']
    return {
        'counts': by_context,
        'probabilities': probabilities,
        'assigned_C_to_T_over_G_to_A': ratio(cpg['C_to_T'], cpg['G_to_A']),
        'assigned_transition_fraction': ratio(cpg['TS'], cpg['TS'] + cpg['TV']),
        'cpg_to_noncpg_enrichment_bounds': [ratio(c_lo, n_hi), ratio(c_hi, n_lo)],
        'rho_noncpg_bounds': [n_lo / p_non, n_hi / p_non],
        'rho_noncpg_bootstrap_intervals': non_intervals,
        'noncpg_blocks': len(noncpg),
        'opposite_comparison': {sample: ci_order(counts)
                                for sample, counts in sorted(per_person.items())},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('blocks', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    metrics = diagnostic_metrics(args.blocks)
    with args.output.open('x') as stream:
        json.dump(metrics, stream, indent=2, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
