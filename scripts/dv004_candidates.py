"""Create outcome-blind eligible candidate list for the kinship calculation."""
import csv
import re
import subprocess
from pathlib import Path

root = Path('/project/6033734/homo_pilot')
shared = Path('/project/6033734/hominid_methyl_evolution/phase2_homo')
panel = shared/'data/HGDP_genotypes/genomewide/hgdp1kgp_chr22.filtered.SNV_INDEL.phased.shapeit5.bcf'
samples = set(subprocess.check_output(['bcftools','query','-l',str(panel)],text=True).splitlines())
listing = (root/'logs/hgdp_gvcf_listing.html').read_text()
available = set(re.findall(r'href="(HGDP\d+)\.hgdp_wgs\.20190516\.vcf\.gz"',listing))
labels = {'French':'French', 'Han':'Han', 'PapuanHighlands':'Papuan', 'PapuanSepik':'Papuan', 'Yoruba':'Yoruba'}
segments = set()
with (shared/'data/introgression/hg38_HGDP_segments.txt').open() as stream:
    for row in csv.DictReader(stream,delimiter='\t'):
        if row['pop'] in labels:
            segments.add(row['name'])
candidates = {}
with (root/'logs/hgdp_wgs_20190516_metadata.tsv').open() as stream:
    for row in csv.DictReader(stream,delimiter='\t'):
        name, pop = row['sample'], row['population']
        if pop in labels and name in samples and name in available and (pop == 'Yoruba' or name in segments):
            if name in candidates and candidates[name] != pop:
                raise ValueError(f'Conflicting population for {name}')
            candidates[name] = pop
with (root/'data_work/dv004_candidates.tsv').open('w',newline='') as stream:
    w=csv.writer(stream,delimiter='\t',lineterminator='\n'); w.writerow(['sample','population','selection_group'])
    for name,pop in sorted(candidates.items()): w.writerow([name,pop,labels[pop]])
with (root/'data_work/dv004_candidates.keep').open('w') as stream:
    stream.write('#IID\n'); stream.writelines(name+'\n' for name in sorted(candidates))
for group in sorted(set(labels.values())):
    print(group, sum(labels[pop] == group for pop in candidates.values()))
