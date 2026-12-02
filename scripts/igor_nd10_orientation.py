"""Compare Skov source and reconciled phase with informative ND10 markers."""
import csv
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

root, output = map(Path, sys.argv[1:3])
shared = root.parent / 'hominid_methyl_evolution/phase2_homo'
hap = {'hap1': 0, 'hap2': 1}
bases = set('ACGT')
markers = defaultdict(lambda: defaultdict(set))
with (shared/'data/introgression/hg38_HGDP_SNPS.txt').open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['snptype'] == 'DAV' and r['ND'] == 'ND10':
            a, d = r['ancestralbase'], r['derivedbases']
            if a in bases and d in bases and a != d:
                markers[r['chrom']][int(r['pos'])].add((a,d))
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as f:
    people = {r['sample'] for r in csv.DictReader(f) if r['selection_group'] != 'Yoruba'}
with output.open('x', newline='') as f, tempfile.TemporaryDirectory() as tmp:
    writer = csv.writer(f, delimiter='\t')
    writer.writerow('chrom sample start0 end0 source_copy reconciled_copy informative source_support source_opposite reconciled_support reconciled_opposite'.split())
    target = Path(tmp)/'sites.tsv'
    for number in range(1,23):
        chrom = f'chr{number}'
        intervals = []
        with (shared/f'results/genotype_validation/{chrom}_reconciled_introgression_segments.tsv').open() as stream:
            for r in csv.DictReader(stream, delimiter='\t'):
                start,end = int(r['start']),int(r['end'])
                if r['sample'] in people and float(r['mean_prob']) >= .95 and end-start >= 50000:
                    intervals.append((start+10000,end-10000,r))
        intervals.sort(key=lambda v:v[:2])
        counts = [Counter() for _ in intervals]
        positions = {p:next(iter(v)) for p,v in markers[chrom].items() if len(v)==1}
        if not positions or not intervals:
            continue
        with target.open('w') as stream:
            for p in sorted(positions):
                stream.write(f'{chrom}\t{p}\n')
        subdir = 'chr21/original' if number==21 else 'genomewide'
        panel = shared/f'data/HGDP_genotypes/{subdir}/hgdp1kgp_{chrom}.filtered.SNV_INDEL.phased.shapeit5.bcf'
        args = ['bcftools','query','-s',','.join(sorted(people))]
        names = subprocess.check_output([*args,'-l',str(panel)],text=True).splitlines()
        if set(names) != people:
            raise ValueError(f'Unexpected panel samples on {chrom}')
        seen = set()
        cursor = 0
        active = []
        with subprocess.Popen([*args,'-T',str(target),'-f',r'%POS\t%REF\t%ALT[\t%GT]\n',str(panel)],stdout=subprocess.PIPE,text=True) as proc:
            for line in proc.stdout:
                p,ref,alt,*genotypes = line.rstrip('\n').split('\t')
                p = int(p)
                a,d = positions[p]
                if {ref,alt} != {a,d} or p in seen:
                    continue
                seen.add(p)
                while cursor < len(intervals) and intervals[cursor][0] < p:
                    active.append(cursor)
                    cursor += 1
                active = [i for i in active if p <= intervals[i][1]]
                grouped = defaultdict(list)
                for i in active:
                    grouped[intervals[i][2]['sample']].append(i)
                calls = dict(zip(names,genotypes,strict=True))
                for sample, ids in grouped.items():
                    # Skip all overlaps so only one tract supplies ancestry at the site.
                    if len(ids) != 1 or calls[sample] not in ('0|1','1|0'):
                        continue
                    i = ids[0]
                    r = intervals[i][2]
                    if r['ancestry'] != 'Neanderthal' or r['phase_status'] not in ('AGREE','REVERSE'):
                        continue
                    copy = calls[sample].split('|').index('0' if ref==d else '1')
                    counts[i].update(n=1, source=int(copy==hap[r['haplotype']]),
                                     reconciled=int(copy==hap[r['inferred_VCF_haplotype']]))
            if proc.wait():
                raise RuntimeError(f'Panel query failed on {chrom}')
        for (start,end,r),c in zip(intervals,counts):
            if r['ancestry']=='Neanderthal' and r['phase_status'] in ('AGREE','REVERSE'):
                writer.writerow((chrom,r['sample'],start,end,r['haplotype'],r['inferred_VCF_haplotype'],
                                 c['n'],c['source'],c['n']-c['source'],c['reconciled'],c['n']-c['reconciled']))
        f.flush()
        print(chrom,sum(c['n'] for c in counts),flush=True)
