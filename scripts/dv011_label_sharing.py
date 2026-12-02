"""Diagnostic sharing at biallelic panel SNPs with a Yoruba-rare Vindija allele."""
import csv
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

root, output = map(Path, sys.argv[1:3])
shared = Path('/project/6033734/hominid_methyl_evolution/phase2_homo')
metadata = root / 'logs/hgdp_wgs_20190516_metadata.tsv'
with metadata.open() as stream:
    yoruba = {r['sample'] for r in csv.DictReader(stream, delimiter='\t')
              if r['population'].casefold() == 'yoruba'}
with (root/'results/tables/T2_pilot_individuals_genomewide.csv').open() as stream:
    primary = {r['sample'] for r in csv.DictReader(stream) if r['selection_group'] != 'Yoruba'}

def query(*args):
    return subprocess.check_output(['bcftools','query',*map(str,args)], text=True)

counts = defaultdict(Counter)
with tempfile.TemporaryDirectory() as temporary:
    targets = Path(temporary) / 'markers.tsv'
    for chrom in range(1, 23):
        archaic_dir = 'archaic_chr21' if chrom == 21 else 'archaic_genomewide'
        archaic = shared / 'data' / archaic_dir / f'individuals_highcov.{chrom}.bcf'
        vindija = [name for name in query('-l', archaic).splitlines() if name.casefold() == 'vindija33.19']
        if len(vindija) != 1:
            raise ValueError(f'Expected one explicitly named Vindija sample in {archaic}')
        subdir = 'chr21/original' if chrom == 21 else 'genomewide'
        panel = shared / f'data/HGDP_genotypes/{subdir}/hgdp1kgp_chr{chrom}.filtered.SNV_INDEL.phased.shapeit5.bcf'
        panel_samples = query('-l',panel).splitlines()
        y = yoruba.intersection(panel_samples)
        if not y or not primary.issubset(panel_samples):
            raise ValueError(f'Missing phased participants on chromosome {chrom}')
        with (shared/f'results/genotype_validation/chr{chrom}_reconciled_introgression_segments.tsv').open() as stream:
            tracts = [r for r in csv.DictReader(stream,delimiter='\t')
                      if r['sample'] in primary and r['ancestry']=='Neanderthal'
                      and r['phase_status'] in ('AGREE','REVERSE')
                      and float(r['mean_prob'])>=.95 and int(r['end'])-int(r['start'])>=50000]
        if not tracts:
            continue
        label = f'chr{chrom}'
        intervals = [(int(r['start'])+10000,int(r['end'])-10000,r) for r in tracts]
        markers = {}
        variants = query('-s',vindija[0],'-f',r'%POS\t%REF\t%ALT[\t%GT]\n',archaic)
        for line in variants.splitlines():
            position, ref, alt, gt = line.split('\t')
            if ref in ('A','C','G','T') and alt in ('A','C','G','T'):
                if gt in ('0/0','0|0','1/1','1|1'):
                    markers[int(position),ref,alt] = gt[0]
        with targets.open('w') as stream:
            for pos in sorted({key[0] for key in markers}):
                stream.write(f'{label}\t{pos}\n')
        if not markers:
            continue
        requested = sorted(primary | y)
        # bcftools supplies the actual output sample order for the same selection.
        selected = query('-s',','.join(requested),'-l',panel).splitlines()
        seen = set()
        start_index = 0
        active = []
        intervals.sort(key=lambda item:(item[0],item[1],item[2]['sample']))
        with subprocess.Popen(['bcftools','query','-s',','.join(requested),'-T',str(targets),
                '-f',r'%POS\t%REF\t%ALT[\t%GT]\n',str(panel)],text=True,stdout=subprocess.PIPE) as proc:
            for line in proc.stdout:
                pos_text, ref, alt, *genotypes = line.rstrip('\n').split('\t')
                pos = int(pos_text)
                key = (pos,ref,alt)
                allele = markers.get(key)
                if allele is None or key in seen:
                    continue
                seen.add(key)
                calls = dict(zip(selected,genotypes,strict=True))
                observed = [a for sample in y for a in calls[sample].replace('|','/').split('/') if a in ('0','1')]
                if not observed or observed.count(allele)*100 >= len(observed):
                    continue
                while start_index < len(intervals) and intervals[start_index][0] < pos:
                    active.append(intervals[start_index]); start_index += 1
                active = [item for item in active if pos <= item[1]]
                for lo,hi,tract in active:
                    gt = calls[tract['sample']].split('|')
                    if len(gt)!=2 or any(a not in ('0','1') for a in gt):
                        continue
                    hap = {'hap1':0,'hap2':1}[tract['inferred_VCF_haplotype']]
                    c = counts[chrom,tract['sample'],lo,hi,tract['phase_status'],hap+1]
                    c.update({'n':1,'intro_shared':int(gt[hap]==allele),'opp_shared':int(gt[1-hap]==allele)})
            if proc.wait():
                raise RuntimeError(f'Panel query failed on chromosome {chrom}')
with output.open('x', newline='') as stream:
    writer = csv.writer(stream,delimiter='\t')
    writer.writerow(('chrom','sample','trimmed_start0','trimmed_end0','phase_status','hap','n','intro_shared','opp_shared'))
    for key,c in sorted(counts.items()):
        writer.writerow((*key,c['n'],c['intro_shared'],c['opp_shared']))
