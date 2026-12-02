"""List hg38 chromosome 22 reference CpGs with their repeat-mask status."""
import csv
import gzip
import hashlib
import os
from pathlib import Path

ROOT = Path('/project/6033734/homo_pilot')
REFERENCE = ROOT / 'data_raw/hg38_chr22.fa.gz'
EXPECTED = '05f9d97d6fbfd08a44ca45b50837ca2ae9c471f35ba79dffec04d2cb5eaaf695'
OUTPUT = ROOT / 'data_work/chr22_reference_cpg.tsv.gz'
TEMP = OUTPUT.with_suffix(OUTPUT.suffix + '.tmp')
with REFERENCE.open('rb') as stream:
    assert hashlib.file_digest(stream, 'sha256').hexdigest() == EXPECTED
with gzip.open(REFERENCE, 'rt') as stream:
    assert next(stream).strip() == '>chr22'
    sequence = ''.join(line.strip() for line in stream)
assert len(sequence) == 50818468
count = repeat_count = 0
try:
    with gzip.open(TEMP, 'wt', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('chrom', 'pos_C_1based', 'pos_G_1based', 'repeat_masked'))
        for index in range(len(sequence)-1):
            pair = sequence[index:index+2]
            if pair.upper() != 'CG':
                continue
            masked = not pair.isupper()
            writer.writerow(('chr22', index+1, index+2, int(masked)))
            count += 1
            repeat_count += masked
    if OUTPUT.exists():
        raise FileExistsError(OUTPUT)
    os.link(TEMP, OUTPUT)
finally:
    TEMP.unlink(missing_ok=True)
print(f'CpG pairs: {count}; repeat-masked pairs: {repeat_count}; file: {OUTPUT}', flush=True)
