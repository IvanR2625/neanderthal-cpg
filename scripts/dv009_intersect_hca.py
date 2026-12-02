"""Intersect HCA pairs with DV-009 primary intervals; no genotype outcomes."""
import argparse,bisect,csv,gzip
from collections import Counter,defaultdict
from pathlib import Path

def intersect(sites, intervals):
    sites=sorted(set(sites)); seen=set(); groups=defaultdict(list)
    for r in intervals:
        if r['primary_neanderthal']!='1': continue
        a,b=int(r['start0']),int(r['end0'])
        if a>=b or r['opposite_control_eligible']!='1': raise ValueError('Invalid paired interval')
        groups[(r['sample'],r['hap'])].append((a,b))
    for (sample,hap),values in sorted(groups.items()):
        merged=[]
        for a,b in sorted(values):
            if merged and a<=merged[-1][1]: merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
            else: merged.append((a,b))
        for a,b in merged:
            for pos in sites[bisect.bisect_left(sites,a+1):bisect.bisect_right(sites,b-1)]:
                key=(sample,pos)
                if key in seen: raise ValueError(f'Duplicate or conflicting pair {key}')
                seen.add(key)
                yield (sample,pos,hap,'Neanderthal',a,b)

def main():
    p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True);p.add_argument('--hca',type=Path,required=True);p.add_argument('--intervals',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    opener=gzip.open if args.hca.suffix=='.gz' else open
    with opener(args.hca,'rt') as f: sites=[int(r['position']) for r in csv.DictReader(f,delimiter='\t') if r['GQ30']=='HCA']
    with args.intervals.open() as f: rows=[r for r in csv.DictReader(f,delimiter='\t') if int(r['chrom'])==args.chrom]
    results=list(intersect(sites,rows));counts=Counter(r[0] for r in results)
    with gzip.open(args.output,'xt',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','hg38_C_1based','inferred_VCF_haplotype','ancestry','trimmed_start0','trimmed_end0']);w.writerows(results)
    print('chr',args.chrom,'candidate intersections',len(results),'by individual',dict(sorted(counts.items())))
if __name__=='__main__':main()
