"""Map benchmark intervals through UCSC chain blocks, preserving ambiguous matches."""
import bisect
import csv
import gzip
from collections import Counter
from pathlib import Path

ROOT = Path('/project/6033734/homo_pilot')
CHAIN = Path('/project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz')
OUT = ROOT / 'results/tables/DV003_chr22_transfer.csv'

def fasta(path):
    with gzip.open(path, 'rt') as f:
        assert next(f).strip() == '>chr22'
        return ''.join(line.strip().upper() for line in f)

old = fasta(ROOT / 'data_raw/hg19_chr22.fa.gz')
new = fasta(ROOT / 'data_raw/hg38_chr22.fa.gz')
blocks = []
with gzip.open(CHAIN, 'rt') as stream:
    for raw in stream:
        parts = raw.split()
        if not parts:
            continue
        if parts[0] == 'chain':
            _, _, target, _, target_strand, target_start, _, query, query_size, query_strand, query_start, _, chain_id = parts
            t, q = int(target_start), int(query_start)
            query_size = int(query_size)
            active = target == 'chr22' and query == 'chr22' and target_strand == '+'
            continue
        size = int(parts[0])
        if active:
            start = q if query_strand == '+' else query_size - q - size
            end = start + size
            blocks.append((start, end, t, query_strand, chain_id, size))
        t += size
        q += size
        if len(parts) == 3:
            t += int(parts[1])
            q += int(parts[2])
blocks.sort()
starts = [block[0] for block in blocks]
prefix_end = []
max_end = 0
for block in blocks:
    max_end = max(max_end, block[1])
    prefix_end.append(max_end)

def candidates(start, end):
    i = bisect.bisect_right(starts, start) - 1
    hits = []
    while i >= 0 and prefix_end[i] > start:
        bstart, bend, tstart, strand, chain_id, size = blocks[i]
        if bstart <= start and end <= bend:
            source = tstart + start - bstart if strand == '+' else tstart + bend - end
            hits.append((source, strand, chain_id))
        i -= 1
    return hits

counts = Counter()
with gzip.open(ROOT / 'logs/DV-003_benchmark_queue.tsv.gz', 'rt') as source, OUT.open('w', newline='') as dest:
    reader = csv.DictReader(source, delimiter='\t')
    writer = csv.writer(dest)
    writer.writerow(['hg38_pos_C_1based', 'hg19_start_1based', 'strand', 'chain_id', 'status', 'hg19_reference', 'hg38_reference'])
    for row in reader:
        pos = int(row['hg38_pos_C_1based'])
        hits = candidates(pos - 1, pos + 1)
        status = 'no_contiguous_pair' if not hits else 'ambiguous' if len(hits) > 1 else 'mapped'
        src, strand, cid = hits[0] if len(hits) == 1 else ('', '', '')
        source_seq = old[src:src+2] if len(hits) == 1 else ''
        target_seq = new[pos-1:pos+1]
        if strand == '-':
            source_seq = source_seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        if len(hits) == 1:
            counts['bases_compared'] += 2
            counts['bases_match'] += sum(a == b for a, b in zip(source_seq, target_seq))
        counts[status] += 1
        writer.writerow([pos, src + 1 if src != '' else '', strand, cid, status, source_seq, target_seq])
print(dict(counts))
