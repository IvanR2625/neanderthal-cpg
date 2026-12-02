"""Verify chromosome 21 tract metadata against the original reconciliation inputs."""
import csv
import hashlib
from collections import Counter
from pathlib import Path

root = Path('/project/6033734/hominid_methyl_evolution/phase2_homo')
sources = ['build_genomewide_phase_reconciliation.py', 'compare_genomewide_CG_phase_consistent_controls.py']
for name in sources:
    path = root / 'scripts' / name
    print('Source', path, hashlib.sha256(path.read_bytes()).hexdigest())
folder = root / 'results/genotype_validation'
src = folder / 'chr21_segment_phase_concordance.tsv'
out = folder / 'chr21_reconciled_introgression_segments.tsv'
counts = Counter()
examples = []
with src.open() as a, out.open() as b:
    for row, saved in zip(csv.DictReader(a, delimiter='\t'), csv.DictReader(b, delimiter='\t'), strict=True):
        assert all(saved[key] == value for key, value in row.items())
        hap = row['haplotype']
        assert hap in ('hap1','hap2')
        n = int(row['informative_heterozygous'])
        k = int(row['derived_on_assigned_hap'])
        assert 0 <= k <= n
        label, inferred = 'INSUFFICIENT', ''
        if n >= 3:
            if 5*k >= 4*n:
                label, inferred = 'AGREE', hap
            elif 5*k <= n:
                label, inferred = 'REVERSE', {'hap1':'hap2','hap2':'hap1'}[hap]
            else:
                label = 'MIXED'
        assert (label, inferred) == (saved['phase_status'], saved['inferred_VCF_haplotype'])
        counts[label] += 1
        if len(examples) < 5:
            examples.append((row['start'],row['end'],hap,n,k,label,inferred))
print('Verified rows',sum(counts.values()),dict(counts),'mismatches 0')
for e in examples:
    print('Matched tract (no sample ID)',*e)
# Test the original full-containment predicate in one-based coordinates.
for x, expected in [(100,False),(101,True),(109,True),(110,False)]:
    assert (100 <= x-1 and 110 >= x+1) == expected
    print('Illustrative half-open tract [100,110), one-based CpG start',x,'fully contained',expected)
