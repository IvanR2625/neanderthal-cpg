"""Apply DV-007 bounds to seeded chr22 non-CpG controls (pipeline test only)."""
import bisect,csv,gzip,subprocess,sys,json
from collections import Counter,defaultdict
from pathlib import Path
from dv007_position_rules import classify
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1]; chrom=int(sys.argv[2]); controls=Path(sys.argv[3]); fasta=Path(sys.argv[4]); output_dir=Path(sys.argv[5]); output_dir.mkdir(parents=True,exist_ok=True)
with gzip.open(controls,'rt') as f:rows=[r for r in csv.DictReader(f,delimiter='\t') if r['sample']==sample]
targets=sorted({int(r['position']) for r in rows})
with gzip.open(fasta,'rt') as f:
 if next(f).strip()!=f'>chr{chrom}':raise ValueError('wrong FASTA')
 refseq=''.join(x.strip().upper() for x in f)
regions=output_dir/f'chr{chrom}_noncpg_regions_{sample}.tsv'
with regions.open('x') as f:
 if targets:
  a=last=targets[0]
  for p in targets[1:]:
   if p-last<=1000:last=p
   else:f.write(f'chr{chrom}\t{a}\t{last}\n');a=last=p
  f.write(f'chr{chrom}\t{a}\t{last}\n')
def query(path,fmt,select=None):
 if not targets:return []
 cmd=['bcftools','query','-R',str(regions)]
 if select:cmd+=['-s',select]
 return subprocess.check_output(cmd+['-f',fmt,str(path)],text=True).splitlines()
def covering(lines,kind):
 out=defaultdict(list);seen=set()
 for line in lines:
  p=line.split('\t');start=int(p[0]);ref=p[1];end=int(p[3]);k=tuple(p)
  if k in seen:continue
  seen.add(k)
  if end<start or start<1 or start+len(ref)-1>len(refseq):raise ValueError('invalid span')
  if refseq[start-1:start-1+len(ref)]!=ref.upper():raise ValueError(f'STOP {kind} REF mismatch at {start}')
  for pos in targets[bisect.bisect_left(targets,start):bisect.bisect_right(targets,end)]:out[pos].append(p)
 return out
fmtg='%POS\\t%REF\\t%ALT\\t%END[\\t%GT\\t%GQ]\\n';fmtb='%POS\\t%REF\\t%ALT\\t%END[\\t%GT]\\n'
g=covering(query(root/f'data_raw/DV005_gvcf/{sample}.hgdp_wgs.20190516.vcf.gz',fmtg),'gVCF')
bcf=Path('/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes') / ('chr21/original' if chrom == 21 else 'genomewide') / f'hgdp1kgp_chr{chrom}.filtered.SNV_INDEL.phased.shapeit5.bcf'
b=covering(query(bcf,fmtb,sample),'panel')
out=output_dir/f'chr{chrom}_noncpg_position_{sample}.tsv';stats=defaultdict(Counter)
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','position','ancestry','haplotype','archaic','status','intro_L','intro_U','opp_L','opp_U','panel_agree','gvcf_evidence_json','panel_evidence_json'])
 for r in rows:
  pos=int(r['position']);hap={'hap1':0,'hap2':1}[r['intro_haplotype']];anc=r['ancestry'];gr=g.get(pos,[]);pr=b.get(pos,[])
  def complex_record(p):return len(p[1])!=1 or any(len(a)!=1 or a not in ('A','C','G','T') for a in ([] if p[2]=='.' else p[2].split(',')))
  overlap=any(complex_record(p) for p in gr+pr)
  if len(gr)>1 and not overlap:raise ValueError(f'STOP multiple gVCF records {pos}')
  if len(gr)==1:
   p=gr[0];alts=[] if p[2]=='.' else p[2].split(',');start=int(p[0]);actual=p[1].upper()
   if start!=pos and not overlap:
    if alts:raise ValueError('STOP nonreference span')
    actual=refseq[pos-1]
   gv={'ref':actual,'alts':alts,'gt':p[4],'gq':p[5],'callable':True,'complex_overlap':overlap}
  else:gv={'ref':refseq[pos-1],'alts':[],'gt':'./.','gq':None,'callable':False,'complex_overlap':overlap}
  panel=[{'ref':p[1].upper(),'alts':[] if p[2]=='.' else p[2].split(','),'gt':p[4],'complex_overlap':complex_record(p)} for p in pr]
  result=classify(r['archaic_base'],gv,panel,hap);status=result['status'];c=stats[anc];c['positions']+=1
  if status=='UNC':c['UNC']+=1
  else:
   c['n']+=1
   for key in ('intro_L','intro_U','opp_L','opp_U'):c[key]+=result[key]
   c['agree' if result['panel_agree'] else ('unassigned' if status=='unassigned' else 'gvcf_governed')]+=1
  w.writerow([sample,pos,anc,r['intro_haplotype'],r['archaic_base'],status,*[result.get(k,'') for k in ('intro_L','intro_U','opp_L','opp_U','panel_agree')],json.dumps(gv,sort_keys=True,separators=(',',':')),json.dumps(panel,sort_keys=True,separators=(',',':'))])
summary=output_dir/f'chr{chrom}_noncpg_summary_{sample}.tsv';keys=['positions','n','agree','gvcf_governed','unassigned','UNC','intro_L','intro_U','opp_L','opp_U']
with summary.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry',*keys,'intro_U_minus_L'])
 for anc,c in sorted(stats.items()):
  if c['agree']+c['gvcf_governed']+c['unassigned']!=c['n'] or c['n']+c['UNC']!=c['positions'] or c['intro_L']>c['intro_U'] or c['opp_L']>c['opp_U'] or c['intro_U']>c['n'] or c['opp_U']>c['n']:raise AssertionError('STOP control arithmetic')
  w.writerow([sample,anc,*[c[k] for k in keys],c['intro_U']-c['intro_L']])
print(sample,'chr22 control pipeline processed',len(targets),'positions; no genome-wide gate scored')
