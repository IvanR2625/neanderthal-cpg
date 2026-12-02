"""Count each disrupted benchmark CpG once. Run on Nibi with the pilot Slurm wrapper."""
import csv
import gzip
import hashlib
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import config

SHARED = Path('/project/def-vasilisa/hominid_methyl_evolution/phase2_homo')
TABLE = SHARED / 'results/genomewide_homo_CG/chr22_homo_CG_retention.tsv.gz'
BCF = SHARED / 'data/archaic_genomewide/individuals_highcov.22.bcf'
GENOMES = ('modern_human', 'Altai', 'Vindija', 'Chagyrskaya', 'Denisova')


def site_class(pair):
    changes = set()
    for original, bases in zip('CG', pair, strict=True):
        if not bases or set(bases) - set('ACGT'):
            return 'unresolved'
        changes.update(original + base for base in bases if base != original)
    if not changes:
        return 'unchanged'
    transitions = changes & {'CT', 'GA'}
    if not transitions:
        return 'other_only'
    return 'mixed' if changes - transitions else 'transition_only'


def run():
    fasta = config.DATA_RAW / 'hg38_chr22.fa.gz'
    assert hashlib.sha256(fasta.read_bytes()).hexdigest() == '05f9d97d6fbfd08a44ca45b50837ca2ae9c471f35ba79dffec04d2cb5eaaf695'
    assert hashlib.sha256(TABLE.read_bytes()).hexdigest() == 'dd37af63ec628d653b80a8c98d177fc447f2c9fc58ac8b61e2016a108cbfd224'
    with gzip.open(fasta, 'rt') as f:
        assert next(f).strip() == '>chr22'
        seq = ''.join(line.strip() for line in f).upper()
    with gzip.open(TABLE, 'rt') as f:
        rows = [row for row in csv.DictReader(f, delimiter='\t') if all(row[g] in ('retained','disrupted') for g in GENOMES)]
    starts = [int(row['pos_C']) for row in rows]
    assert len(set(starts)) == len(rows) == 52380
    assert all(row['chr']=='chr22' and int(row['pos_G'])==x+1 for row,x in zip(rows,starts))
    positions = {p for x in starts for p in (x,x+1)}
    with tempfile.TemporaryDirectory() as tmp:
        targets = Path(tmp)/'positions.tsv'
        targets.write_text(''.join(f'chr22\t{p}\n' for p in sorted(positions)))
        data = subprocess.check_output(['bcftools','query','-s','Vindija33.19','-T',targets,'-f',r'%POS\t%REF\t%ALT[\t%GT]\n',BCF],text=True)
    calls = {}
    for line in data.splitlines():
        raw,ref,alt,gt = line.split('\t')
        pos = int(raw)
        assert pos not in calls and ref == seq[pos-1:pos-1+len(ref)]
        alleles = [ref]+alt.split(',')
        ids = gt.replace('|','/').split('/')
        calls[pos] = [alleles[int(i)] for i in ids] if len(ids)==2 and all(i.isdigit() and int(i)<len(alleles) for i in ids) else []
    assert positions == calls.keys()
    for genome,expected in [('modern_human',5889),('Vindija',5935)]:
        counts = Counter()
        for r,x in zip(rows,starts):
            if r[genome] == 'disrupted':
                pair = (seq[x-1],seq[x]) if genome=='modern_human' else (calls[x],calls[x+1])
                counts[site_class(pair)] += 1
        assert sum(counts.values()) == expected and not (counts['unchanged'] or counts['unresolved'])
        print(genome, 'disrupted pairs',expected,dict(counts),'transition-only fraction',counts['transition_only']/expected,'fraction with any transition',(counts['transition_only']+counts['mixed'])/expected)
    print('Mixed sites reported separately. Each fraction counts a pair at most once.')

if __name__ == '__main__':
    run()
