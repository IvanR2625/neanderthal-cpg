"""Reconcile Phase 5 counts and prepare shared 1-Mb blocks for Phase 7."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from dv009_phase5_rollup import read_counts

COUNTS = ('positions', 'n', 'UNC', 'intro_L', 'intro_U', 'opp_L', 'opp_U')
EVENT_BOUNDS = {
    'RET': (0, 0), 'TS': (1, 1), 'TV': (1, 1),
    'DISRUPTED_TYPE_UNRESOLVED': (1, 1), 'UNASSIGNED': (0, 1),
}
INTRO_TYPES = ('TS', 'TV', 'DISRUPTED_TYPE_UNRESOLVED', 'UNASSIGNED', 'RET')
FIELDS = (*COUNTS, *INTRO_TYPES, 'C_to_T', 'G_to_A')


def aggregate_events(source, sample):
    blocks = defaultdict(Counter)
    positions = set()
    with source.open(newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            pos = int(row['position'])
            if pos < 1 or pos in positions or row['sample'] != sample or row['ancestry'] != 'Neanderthal':
                raise ValueError(f'Invalid or duplicate coordinate in {source}: {pos}')
            positions.add(pos)
            counts = blocks[(pos - 1) // 1_000_000]
            counts['positions'] += 1
            if row['status'] == 'UNC':
                if (row['intro_event'], row['opposite_event']) != ('UNC', 'UNC'):
                    raise ValueError(f'Uncallable event mismatch in {source}: {pos}')
                counts['UNC'] += 1
                continue
            counts['n'] += 1
            for side, event_field in (('intro', 'intro_event'), ('opp', 'opposite_event')):
                lower, upper = (int(row[f'{side}_{bound}']) for bound in ('L', 'U'))
                if EVENT_BOUNDS[row[event_field]] != (lower, upper):
                    raise ValueError(f'Event bounds mismatch in {source}: {pos}')
                counts[f'{side}_L'] += lower
                counts[f'{side}_U'] += upper
            kind = row['intro_event']
            counts[kind] += 1
            if kind == 'TS':
                strand_event = {'C': 'C_to_T', 'G': 'G_to_A'}.get(row['archaic'])
                if strand_event:
                    counts[strand_event] += 1
    return blocks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path)
    parser.add_argument('gate', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    gate = json.loads(args.gate.read_text())
    if gate['status'] != 'EXPLORATORY_GO':
        raise SystemExit(f'Phase 7 held by G1 status: {gate["status"]}')
    tables = args.project / 'results/tables'
    with (tables / 'T2_pilot_individuals_genomewide.csv').open() as stream:
        samples = {row['sample']: row['selection_group'] for row in csv.DictReader(stream)
                   if row['selection_group'] != 'Yoruba'}
    if len(samples) != 15:
        raise ValueError('Expected 15 primary participants')

    output_rows = []
    opportunities = 0
    for chrom in range(1, 23):
        root = args.project / 'data_work'
        root = (root / 'DV009_autosomes' / f'chr{chrom}' if chrom < 22
                else root / 'DV009_chr22_validated_workflow_28592114')
        for sample, population in samples.items():
            for context, prefix in (('CpG', ''), ('non-CpG', 'noncpg_')):
                folder = root / f'modern_{sample}'
                stem = f'chr{chrom}_{prefix}'
                source = folder / f'{stem}events_{sample}.tsv'
                blocks = aggregate_events(source, sample)
                observed = sum(blocks.values(), Counter())
                expected = read_counts(folder / f'{stem}summary_{sample}.tsv', sample)
                if any(observed[field] != expected[field] for field in COUNTS):
                    raise ValueError(f'Phase 5 count mismatch in {source}')
                if context == 'CpG':
                    opportunities += observed['n']
                output_rows.extend(
                    (chrom, block * 1_000_000 + 1, sample, population, context,
                     *(counts[field] for field in FIELDS))
                    for block, counts in sorted(blocks.items()))
    if opportunities != gate['callable_positions']:
        raise ValueError('Genome-wide count does not reconcile with G1')
    with gzip.open(args.output, 'xt', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('chromosome', 'block_start_1based', 'sample', 'population', 'context', *FIELDS))
        writer.writerows(output_rows)
    print(f'Reconciled {opportunities} CpG positions and saved {len(output_rows)} block rows')


if __name__ == '__main__':
    main()
