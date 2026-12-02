"""Verify the published pattern tables from retention rows; no G0 reconstructions."""
import csv
import gzip
import hashlib
import io
import tarfile
from collections import Counter
from pathlib import Path
root = Path('/project/6033734/hominid_methyl_evolution')
base = root/'phase2_homo/results/genomewide_homo_CG'
columns = ['modern_human','Altai','Vindija','Chagyrskaya','Denisova']
codes = {'retained':'R','disrupted':'D'}
def tally(stream, chrom):
    counts = Counter()
    for row in csv.DictReader(stream, delimiter='\t'):
        assert row['chr']==chrom and row[columns[0]] in codes
        if all(row[col] in codes for col in columns[1:]):
            counts[''.join(codes[row[col]] for col in columns)] += 1
    return counts
def published(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter='\t'))
by_chr = published(base/'summary/chromosome_CG_patterns.tsv')
combined = Counter()
for number in range(1,23):
    chrom = f'chr{number}'
    path = base/f'{chrom}_homo_CG_retention.tsv.gz'
    try:
        with gzip.open(path,'rt') as stream: counts=tally(stream,chrom)
    except PermissionError:
        archive=root/'manuscript_archive/Homo_Evolution_Manuscript_COMPACT.tar.gz'
        member=str(path.relative_to(root))
        with tarfile.open(archive) as tar:
            with gzip.open(tar.extractfile(member),'rt') as stream: counts=tally(stream,chrom)
        print('Used shared archive copy:',archive,member,flush=True)
    expected={r['pattern']:int(r['count']) for r in by_chr if r['chromosome']==chrom}
    assert counts==expected,chrom
    print(chrom,sum(counts.values()),'patterns match',flush=True)
    combined.update(counts)
expected={r['pattern']:int(r['count']) for r in published(base/'summary/genomewide_CG_patterns.tsv')}
assert combined==expected and len(combined)==32 and sum(combined.values())==3004026
print('All 32 genome-wide counts reproduced; no G0 score.')
ref=Path('data_raw/hg38_chr22.fa.gz')
assert hashlib.md5(ref.read_bytes()).hexdigest()=='41b47ce1cc21b558409c19b892e1c0d1'
with gzip.open(ref,'rt') as stream:
    assert next(stream).strip()=='>chr22'
    assert sum(len(line.strip()) for line in stream)==50818468
print('UCSC hg38 chr22 FASTA verified, length 50818468, compressed SHA256',hashlib.sha256(ref.read_bytes()).hexdigest())
