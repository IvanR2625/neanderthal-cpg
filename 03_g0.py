"""Provisional DV-002 chromosome 22 reproduction check."""
import csv
import gzip
import hashlib
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

shared = Path('/project/6033734/hominid_methyl_evolution/phase2_homo')
source = shared/'results/genomewide_homo_CG/chr22_homo_CG_retention.tsv.gz'
bcf = shared/'data/archaic_genomewide/individuals_highcov.22.bcf'
ref = Path('data_raw/hg38_chr22.fa.gz')
labels = {'retained','disrupted'}
assert hashlib.sha256(source.read_bytes()).hexdigest()=='dd37af63ec628d653b80a8c98d177fc447f2c9fc58ac8b61e2016a108cbfd224'
assert hashlib.sha256(ref.read_bytes()).hexdigest()=='05f9d97d6fbfd08a44ca45b50837ca2ae9c471f35ba79dffec04d2cb5eaaf695'
with gzip.open(ref,'rt') as reader:
    assert next(reader).strip()=='>chr22'
    seq=''.join(line.strip().upper() for line in reader)
header=subprocess.check_output(['bcftools','view','-h',bcf],text=True)
assert len(seq)==50818468 and 'ID=chr22,length=50818468,assembly=hg38.fa' in header
with gzip.open(source,'rt') as reader:
    rows=[r for r in csv.DictReader(reader,delimiter='\t') if all(r[g] in labels for g in ['modern_human','Altai','Vindija','Chagyrskaya','Denisova'])]
starts=[int(r['pos_C']) for r in rows]
assert len(rows)==len(set(starts))==52380
assert all(r['chr']=='chr22' and int(r['pos_G'])==pos+1 and 1<=pos<len(seq) for r,pos in zip(rows,starts))
positions=sorted(set(starts)|{pos+1 for pos in starts})
calls={}
with TemporaryDirectory() as tmp:
    targets=Path(tmp)/'sites.tsv'
    targets.write_text(''.join(f'chr22\t{p}\n' for p in positions))
    output=subprocess.check_output(['bcftools','query','-T',targets,'-s','Vindija33.19','-f','%POS\t%REF\t%ALT[\t%GT]\n',bcf],text=True)
for line in output.splitlines():
    raw,reference,alt,gt=line.split('\t')
    pos=int(raw)
    if pos in calls: raise ValueError(f'Ambiguous duplicate BCF record at {pos}')
    if reference != seq[pos-1:pos-1+len(reference)]: raise ValueError(f'BCF/reference conflict at {pos}')
    alleles=[reference]+alt.split(',')
    indexes=gt.replace('|','/').split('/')
    calls[pos]=[alleles[int(x)] for x in indexes] if len(indexes)==2 and all(x.isdigit() and int(x)<len(alleles) for x in indexes) else []
def classify(pair):
    if any(not a or any(b not in ('A','C','G','T') for b in a) for a in pair): return 'unresolved'
    if all(set(a)=={b} for a,b in zip(pair,'CG')): return 'retained'
    if any(b not in a for a,b in zip(pair,'CG')): return 'disrupted'
    return 'unresolved'
counts=Counter()
subs=Counter()
examples=[]
for row,pos in zip(rows,starts):
    for genome,pair in [('modern_human',[[seq[pos-1]],[seq[pos]]]),('Vindija',[calls.get(pos,[]),calls.get(pos+1,[])])]:
        expected=row[genome]
        observed=classify(pair)
        counts[genome,expected,observed]+=1
        if observed!=expected and len(examples)<20: examples.append((genome,pos,expected,observed))
        if expected==observed=='disrupted':
            for bases,ancestor in zip(pair,'CG'):
                for allele in bases:
                    if allele!=ancestor: subs[genome,ancestor+allele]+=1
def save(name,cols,records):
    with (Path('results/tables')/name).open('w',newline='') as handle:
        w=csv.writer(handle);w.writerow(cols);w.writerows(records)
save('G0_provisional_confusion.csv',['genome','published','reconstructed','pairs'],[(g,e,o,counts[g,e,o]) for g in ['modern_human','Vindija'] for e in sorted(labels) for o in ['retained','disrupted','unresolved']])
save('G0_provisional_examples.csv',['genome','pos_C','published','reconstructed'],examples)
print('A: 52380 unique selected chr22 keys; zero missing or duplicate keys. Missing BCF positions:',len(set(positions)-calls.keys()))
passed=True
for g in ['modern_human','Vindija']:
    for e in sorted(labels):
        n=sum(counts[g,e,o] for o in ['retained','disrupted','unresolved'])
        print(g,e,counts[g,e,e],n)
        passed &= counts[g,e,e]/n>=.99
    agree=sum(counts[g,e,e] for e in labels)
    den=sum(n for (genome,_),n in subs.items() if genome==g)
    ts=subs[g,'CT']+subs[g,'GA']
    print(g,'full agreement',agree,len(rows),'transition copies',ts,den,'fraction',ts/den,'soft expectation met',ts/den>=.75)
    passed &= agree/len(rows)>=.99 and ts/den>=.5
print('PROVISIONAL G0', 'PASS' if passed else 'STOP')
