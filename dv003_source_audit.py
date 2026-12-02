"""Read-only hg38 genotype source audit. Print audit evidence to Slurm stdout."""
import gzip
import hashlib
from collections import Counter
from pathlib import Path
import subprocess

shared = Path('/project/6033734/hominid_methyl_evolution/phase2_homo/data')
for chrom in range(1, 23):
    folder = 'archaic_chr21' if chrom == 21 else 'archaic_genomewide'
    path = shared / folder / f'individuals_highcov.{chrom}.bcf'
    with path.open('rb') as f:
        print('BCF', path, hashlib.file_digest(f, 'sha256').hexdigest())
    header = subprocess.check_output(['bcftools', 'view', '-h', path], text=True)
    for line in header.splitlines():
        if line.startswith(('##liftOver', '##originalFile', '##targetRef', '##FORMAT', '##FILTER', '#CHROM', f'##contig=<ID=chr{chrom},')):
            print(line)
    ref = (shared/'reference/hg38_chr21.fa.gz' if chrom == 21 else Path(f'data_raw/hg38_chr{chrom}.fa.gz'))
    if not ref.exists():
        continue
    with ref.open('rb') as f:
        print('Audit FASTA', ref, hashlib.file_digest(f, 'sha256').hexdigest())
    with gzip.open(ref, 'rt') as f:
        assert next(f).split()[0] == f'>chr{chrom}'
        seq = ''.join(line.strip().upper() for line in f)
    names = header.split('#CHROM')[-1].strip().split('\t')[8:]
    assert len(names) == 4
    metrics = [Counter() for _ in names]
    pairs = Counter()
    previous = 0
    previous_c = 0
    total_pairs = seq.count('CG')
    counts = Counter()
    fmt = r'%CHROM\t%POS\t%REF[\t%GT]\n'
    with subprocess.Popen(['bcftools','query','-f',fmt,path], stdout=subprocess.PIPE,text=True) as p:
        for line in p.stdout:
            contig, position, allele, *gts = line.rstrip().split('\t')
            assert contig == f'chr{chrom}' and len(gts) == len(names)
            pos = int(position)
            counts['records'] += 1
            counts['out_of_order'] += pos < previous
            counts['duplicate_positions'] += pos == previous
            previous = pos
            target = seq[pos-1:pos-1+len(allele)]
            mismatch = target != allele
            counts['ref_mismatches'] += mismatch
            if mismatch:
                counts['reverse_complement_matches'] += allele.translate(str.maketrans('ACGT','TGCA'))[::-1] == target
            cyt = seq[pos-1:pos+1] == 'CG'
            gua = pos >= 2 and seq[pos-2:pos] == 'CG'
            if cyt:
                previous_c = pos
            if gua and previous_c == pos-1:
                pairs['both_records'] += 1
            if not (cyt or gua):
                continue
            pairs['record_positions'] += 1
            for m,gt in zip(metrics,gts):
                alleles = gt.replace('|','/').split('/')
                key = 'explicit_missing' if '.' in alleles else 'called'
                m[key] += 1
                if key == 'called':
                    m['heterozygous'] += len(set(alleles)) > 1
                    m['hom_ref'] += all(a=='0' for a in alleles)
        if p.wait():
            raise RuntimeError('bcftools query failed')
    print('RECORDS shared REF',chrom,dict(counts),'mismatch_rate',counts['ref_mismatches']/counts['records'])
    if counts['duplicate_positions'] or counts['out_of_order']:
        print('Pair/coverage totals withheld for ambiguous order or repeated positions')
        continue
    print('PAIR',chrom,'reference_CpGs',total_pairs,dict(pairs),'one_or_both_absent',total_pairs-pairs['both_records'])
    for name,m in zip(names,metrics):
        print('SAMPLE',chrom,name,dict(m),'CpG_base_denominator',2*total_pairs,'called_fraction',m['called']/(2*total_pairs))
