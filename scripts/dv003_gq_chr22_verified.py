"""Count GQ losses among homozygous CpG pairs covered by each mask."""
import csv
import gzip
from pathlib import Path

ROOT = Path('/project/6033734/homo_pilot')
BASE = ROOT / 'data_raw/DV003_chr22'
SAMPLES = {
    'Altai': ('Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz', 'Vindija/FilterBed/Altai/chr22_mask.bed.gz'),
    'Denisova': ('Vindija/VCF/Denisova/chr22_mq25_mapab100.vcf.gz', 'Vindija/FilterBed/Denisova/chr22_mask.bed.gz'),
    'Vindija33.19': ('Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz', 'Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz'),
    'Chagyrskaya': ('Chagyrskaya/VCF/chr22.noRB.vcf.gz', 'Chagyrskaya/FilterBed/chr22_mask.bed.gz'),
}
with gzip.open(ROOT / 'data_raw/hg19_chr22.fa.gz', 'rt') as handle:
    assert next(handle).strip() == '>chr22'
    sequence = ''.join(line.strip().upper() for line in handle)

results = []
for sample, (vcf_path, mask_path) in SAMPLES.items():
    mask = bytearray(len(sequence))
    with gzip.open(BASE / mask_path, 'rt') as handle:
        for line in handle:
            chrom, start, end, *_ = line.split()
            assert chrom in ('22', 'chr22')
            start, end = int(start), int(end)
            mask[start:end] = b'\x01' * (end - start)
    previous = None
    pairs = low_pairs = missing_pairs = low_bases = missing_bases = 0
    duplicates = unsorted = ref_mismatch = complex_records = 0
    last_pos = 0
    with gzip.open(BASE / vcf_path, 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            pos = int(fields[1])
            duplicates += pos == last_pos
            unsorted += pos < last_pos
            last_pos = pos
            if len(fields[3]) == 1 and pos <= len(sequence):
                ref_mismatch += fields[3].upper() != sequence[pos-1]
            complex_records += ',' in fields[4] or (fields[4] != '.' and len(fields[4]) != 1)
            if pos > len(sequence) or not mask[pos - 1]:
                previous = None
                continue
            info = dict(zip(fields[8].split(':'), fields[9].split(':')))
            alleles = [fields[3]] + fields[4].split(',')
            gt = info.get('GT', '.').replace('|', '/').split('/')
            base = None
            if (len(fields[3]) == 1 and fields[3].upper() == sequence[pos - 1]
                    and ',' not in fields[4] and (fields[4] == '.' or fields[4] in ('A', 'C', 'G', 'T'))
                    and len(gt) == 2 and all(i.isdigit() and int(i) < len(alleles) for i in gt)):
                a, b = (alleles[int(i)] for i in gt)
                if a == b and a in ('C', 'G') and len(fields[3]) == 1:
                    base = a
            quality = info.get('GQ', '.')
            gq = None if quality == '.' else float(quality)
            if (base == 'G' and previous is not None and previous[0] == pos - 1
                    and previous[1] == 'C'):
                pairs += 1
                scores = (previous[2], gq)
                low_bases += sum(q is not None and q < 30 for q in scores)
                missing_bases += sum(q is None for q in scores)
                low_pairs += any(q is not None and q < 30 for q in scores)
                missing_pairs += any(q is None for q in scores)
            previous = (pos, base, gq)
    results.append((sample, pairs, pairs * 2, low_bases, missing_bases, low_pairs, missing_pairs))
    print(sample, results[-1], 'audit', {'duplicates': duplicates, 'out_of_order': unsorted, 'ref_mismatch': ref_mismatch, 'complex_records': complex_records}, flush=True)
with (ROOT / 'results/tables/DV003_chr22_gq_counts_verified.csv').open('w', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['sample', 'homozygous_cpg_pairs', 'positions', 'positions_gq_lt30', 'positions_gq_missing', 'pairs_any_gq_lt30', 'pairs_any_gq_missing'])
    writer.writerows(results)
