"""Audit benchmark position mappings and source VCF REF at mapped chr22 sites."""
import bisect
import csv
import gzip
from collections import Counter
from pathlib import Path

root = Path('/project/6033734/homo_pilot')
chain = Path('/project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz')
with gzip.open(root/'data_raw/hg19_chr22.fa.gz','rt') as stream:
    assert next(stream).strip() == '>chr22'
    reference = ''.join(line.strip().upper() for line in stream)
with (root/'results/tables/DV003_chr22_transfer.csv').open() as stream:
    rows = list(csv.DictReader(stream))
positions = {int(row['hg38_pos_C_1based']) - 1 + offset for row in rows for offset in (0, 1)}
blocks = []
with gzip.open(chain, 'rt') as stream:
    for line in stream:
        p = line.split()
        if not p:
            continue
        if p[0] == 'chain':
            _, _, target, _, ts, ta, _, query, qs, strand, qa, _, cid = p
            t, q, qs = int(ta), int(qa), int(qs)
            continue
        size = int(p[0])
        if query == 'chr22':
            a = q if strand == '+' else qs-q-size
            blocks.append((a, a+size, target, t, strand, cid))
        t += size
        q += size
        if len(p) == 3:
            t += int(p[1]); q += int(p[2])
blocks.sort()
starts = [b[0] for b in blocks]
maxends = []
end = 0
for b in blocks:
    end = max(end, b[1]); maxends.append(end)
def hits(pos):
    i = bisect.bisect_right(starts, pos)-1
    out = []
    while i >= 0 and maxends[i] > pos:
        a, b, target, t, strand, cid = blocks[i]
        if a <= pos < b:
            source = t + pos-a if strand == '+' else t+b-1-pos
            out.append((target, source, strand, cid))
        i -= 1
    return out
stats = Counter()
for row in rows:
    start = int(row['hg38_pos_C_1based'])-1
    x, y = hits(start), hits(start+1)
    if len(x) != 1 or len(y) != 1:
        stats['ambiguous_or_unmapped_bases'] += 1
    elif (x[0][0] != 'chr22' or y[0][0] != 'chr22' or x[0][2:] != y[0][2:]
          or abs(x[0][1]-y[0][1]) != 1):
        stats['different_contig_chain_strand_or_nonadjacent'] += 1
    else:
        stats['unique_adjacent_pair'] += 1
print('CHAIN', dict(stats), flush=True)
old_positions = {int(row['hg19_start_1based']) + offset for row in rows if row['status']=='mapped' for offset in (0,1)}
base = root/'data_raw/DV003_chr22'
files = {'Altai':'Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz', 'Denisova':'Vindija/VCF/Denisova/chr22_mq25_mapab100.vcf.gz', 'Vindija33.19':'Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz', 'Chagyrskaya':'Chagyrskaya/VCF/chr22.noRB.vcf.gz'}
for name, path in files.items():
    c = Counter(); found = set()
    with gzip.open(base/path,'rt') as stream:
        for line in stream:
            if line[0] == '#': continue
            fields = line.split('\t', 5)
            pos = int(fields[1])
            if pos not in old_positions: continue
            found.add(pos); c['records'] += 1
            ref = fields[3].upper()
            if len(ref) == 1 and ref in 'ACGT':
                c['assessable'] += 1
                c['match'] += ref == reference[pos-1]
            else: c['unresolved_ref'] += 1
    c['requested_positions'] = len(old_positions)
    c['missing_positions'] = len(old_positions-found)
    print('VCF',name,dict(c),flush=True)
