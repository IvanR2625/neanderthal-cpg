"""Tabulate the approved DV-011 raw and stratified disruption diagnostics."""
import bisect
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

root = Path(sys.argv[1])
out = Path(sys.argv[2])
source = Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/genotype_validation')
fields = ('n', 'intro_L', 'intro_U', 'opp_L', 'opp_U')
metadata = defaultdict(list)
lengths = []
for chrom in range(1, 23):
    with (source / f'chr{chrom}_reconciled_introgression_segments.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            lo, hi = int(row['start']), int(row['end'])
            prob = float(row['mean_prob'])
            if row['ancestry'] != 'Neanderthal' or hi-lo < 50000 or prob < .95 or row['phase_status'] not in ('AGREE', 'REVERSE'):
                continue
            metadata[chrom, row['sample']].append((lo+10000, hi-10000,
                row['inferred_VCF_haplotype'], row['phase_status'], hi-lo, prob))

with (root / 'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:
    cohort = sorted(row['sample'] for row in csv.DictReader(f) if row['selection_group'] != 'Yoruba')
for (_, sample), tracts in metadata.items():
    if sample in cohort:
        lengths.extend(t[4] for t in tracts)
lengths.sort()
cuts = [lengths[(len(lengths)*q+2)//3-1] for q in (1, 2)]
if cuts[0] == cuts[1]:
    raise ValueError('Tied tract-length tertile boundaries need review')

totals = defaultdict(Counter)
for chrom in range(1, 23):
    base = root / 'data_work'
    folder = (base/'DV009_autosomes'/f'chr{chrom}' if chrom < 22
              else base/'DV009_chr22_validated_workflow_28592114')
    for sample in cohort:
        for context, prefix in (('CpG', ''), ('non-CpG', 'noncpg_')):
            path = folder/f'modern_{sample}'/f'chr{chrom}_{prefix}events_{sample}.tsv'
            with path.open() as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    pos = int(row['position'])
                    matches = [t for t in metadata[chrom, sample]
                               if t[0] < pos <= t[1] and t[2] == row['haplotype']]
                    if not matches:
                        raise ValueError(f'Missing source tract: {chrom}, {sample}, {pos}')
                    bins = (
                        ('all', {'all'}),
                        ('phase', {t[3] for t in matches}),
                        ('length_tertile', {str(1+bisect.bisect_left(cuts,t[4])) for t in matches}),
                        ('mean_prob', {str(1+bisect.bisect_right((.975,.99),t[5])) for t in matches}),
                    )
                    values = {'eligible': 1}
                    if row['status'] != 'UNC':
                        values.update(n=1, **{k:int(row[k]) for k in fields[1:]})
                    for dim, options in bins:
                        level = next(iter(options)) if len(options) == 1 else 'multiple'
                        totals[context, dim, level, sample].update(values)

p_non = -math.expm1(1621*math.log1p(-9.72e-8/9.5))
with out.open('x', newline='') as f:
    writer = csv.writer(f, delimiter='\t')
    writer.writerow(('context','stratum','level','sample','eligible',*fields,
                     'intro_pi_L','intro_pi_U','opp_pi_L','opp_pi_U','rho_non_L','rho_non_U'))
    for key, c in sorted(totals.items()):
        pi = [c[k]/c['n'] if c['n'] else '' for k in fields[1:]]
        rho = [v/p_non for v in pi[:2]] if key[0] == 'non-CpG' and c['n'] else ['', '']
        writer.writerow((*key,c['eligible'],*(c[k] for k in fields),*pi,*rho))
print(f'Tract length cutoffs in bases: {cuts}. Confidence bands: [.95,.975), [.975,.99), [.99,1].')
