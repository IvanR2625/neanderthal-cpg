"""Map chr22 hg38 reference CpG pairs to original hg19 coordinate pairs.

Writes a diagnostic mapping table only, with no genotype or disruption counts.
Each base must have exactly one chain match, on chr22, same chain and strand,
and the resulting positions must be adjacent. Ambiguous sites remain in output.
"""
import bisect, csv, gzip, os
from collections import Counter
from pathlib import Path
root=Path('/project/6033734/homo_pilot')
chain=Path('/project/6033734/hominid_methyl_evolution/phase3_methylation/data/reference/hg19ToHg38.over.chain.gz')
blocks=[]
with gzip.open(chain,'rt') as f:
    for line in f:
        p=line.split()
        if not p: continue
        if p[0]=='chain':
            _,_,target,_,ts,ta,_,query,qs,strand,qa,_,cid=p
            if ts!='+': raise ValueError('Unexpected target strand')
            t,q,qs=int(ta),int(qa),int(qs)
            continue
        size=int(p[0])
        if query=='chr22':
            a=q if strand=='+' else qs-q-size
            blocks.append((a,a+size,target,t,strand,cid))
        t+=size; q+=size
        if len(p)==3: t+=int(p[1]);q+=int(p[2])
blocks.sort(); starts=[x[0] for x in blocks]; maxends=[]; mx=0
for a,b,*_ in blocks:
    mx=max(mx,b);maxends.append(mx)
def hits(pos):
    i=bisect.bisect_right(starts,pos)-1; out=[]
    while i>=0 and maxends[i]>pos:
        a,b,target,t,strand,cid=blocks[i]
        if a<=pos<b: out.append((target,t+pos-a if strand=='+' else t+b-1-pos,strand,cid))
        i-=1
    return out
out=root/'data_work/DV006_chr22_pair_mapping.tsv.gz'; tmp=Path(str(out)+'.tmp')
if out.exists() or tmp.exists(): raise FileExistsError(out)
counts=Counter()
try:
 with gzip.open(Path('/project/6033734/hominid_methyl_evolution/phase2_homo/results/ancestral_CG/chr22_unique_ancestral_CG.tsv.gz'),'rt',newline='') as f, gzip.open(tmp,'wt',newline='') as g:
    reader=csv.DictReader(f,delimiter='\t'); w=csv.writer(g,delimiter='\t',lineterminator='\n')
    w.writerow(['hg38_C_1based','hg38_G_1based','reference_status','mapping_status','hg19_for_C_1based','hg19_for_G_1based','strand','chain_id'])
    for row in reader:
        a=int(row['CG_start_pos1']); b=int(row['CG_end_pos1'])
        if b!=a+1: raise ValueError('Non-adjacent hg38 CpG')
        x,y=hits(a-1),hits(b-1)
        if len(x)!=1 or len(y)!=1: status='unmapped_or_ambiguous'; extra=['','','','']
        elif x[0][0]!='chr22' or y[0][0]!='chr22' or x[0][2:]!=y[0][2:] or abs(x[0][1]-y[0][1])!=1:
            status='different_contig_chain_strand_or_nonadjacent';extra=['','','','']
        else:
            status='unique_adjacent';extra=[x[0][1]+1,y[0][1]+1,x[0][2],x[0][3]]
        counts[status]+=1;w.writerow([a,b,row['reference_CG_status'],status,*extra])
 os.link(tmp,out)
finally:
 tmp.unlink(missing_ok=True)
print('Mapping only, not an eligibility or biological result:',dict(counts))
