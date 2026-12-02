"""Freeze the four chr22 original MPI-EVA inputs and inspect masks and original calls."""
import gzip
import hashlib
import subprocess
from collections import Counter
from pathlib import Path

import config

base = config.DATA_RAW / 'DV003_chr22'
chain = Path('/project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz')
vcfs = sorted(base.rglob('*.vcf.gz'))
assert len(vcfs) == 4 and not list(base.rglob('*.part'))
for path in [*sorted(base.rglob('*')),chain,config.DATA_RAW/'hg38_chr22.fa.gz']:
    if path.is_file():
        with path.open('rb') as f:
            print('SHA256',hashlib.file_digest(f,'sha256').hexdigest(),path)
with gzip.open(chain,'rb') as f:
    print('Chain uncompressed SHA256',hashlib.file_digest(f,'sha256').hexdigest())
for mask in sorted(base.rglob('*.bed.gz')):
    intervals = covered = last_end = 0
    with gzip.open(mask,'rt') as f:
        for row in f:
            chrom, start, end, *_ = row.split()
            start, end = int(start),int(end)
            assert chrom in ('22','chr22') and last_end <= start < end
            intervals += 1
            covered += end-start
            last_end = end
    print('MASK',mask,'intervals',intervals,'covered bases',covered)
for path in vcfs:
    header = subprocess.check_output(['bcftools','view','-h',path],text=True)
    sample = subprocess.check_output(['bcftools','query','-l',path],text=True).strip()
    print('VCF',path,'sample',sample)
    for line in header.splitlines():
        if line.startswith(('##FORMAT=<ID=GQ,','##reference=','##FORMAT=<ID=GT,')):
            print(line)
    out = subprocess.check_output(['bcftools','query','-t','22:20000001-20100000','-f',r'[%GT\t%GQ\n]',path],text=True)
    tally = Counter()
    qualities = []
    for line in out.splitlines():
        gt, gq = line.split('\t')
        tally['records'] += 1
        tally['missing_gt'] += '.' in gt
        if gq == '.':
            tally['missing_gq'] += 1
        else:
            qualities.append(float(gq))
    print('hg19 22:20000001-20100000 field inspection',dict(tally),'observed GQ',len(qualities),'range',(min(qualities),max(qualities)) if qualities else None)
