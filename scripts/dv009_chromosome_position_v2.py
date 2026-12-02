"""DV-007 chr22 end-to-end position test, not a genome-wide biological result."""
import bisect,csv,gzip,subprocess,sys,json
from collections import Counter,defaultdict
from pathlib import Path
from dv007_position_rules import classify
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1]; chrom=int(sys.argv[2]); input_pairs=Path(sys.argv[3]); fasta=Path(sys.argv[4]); output_dir=Path(sys.argv[5]); output_dir.mkdir(parents=True,exist_ok=True)
with gzip.open(input_pairs,'rt') as f:
 pairs=[r for r in csv.DictReader(f,delimiter='\t') if r['sample']==sample]
targets=sorted({int(r['hg38_C_1based'])+d for r in pairs for d in (0,1)})
with gzip.open(fasta,'rt') as f:
 if next(f).strip()!=f'>chr{chrom}':raise ValueError('wrong FASTA')
 reference=''.join(x.strip().upper() for x in f)
regions=output_dir/f'chr{chrom}_regions_{sample}.tsv'
with regions.open('x') as f:
 for pos in targets:f.write(f'chr{chrom}\t{pos}\t{pos}\n')

def query(path,fmt):
 return subprocess.check_output(['bcftools','query','-s',sample,'-R',str(regions),'-f',fmt,str(path)],text=True).splitlines() if targets else []
def covering(lines,kind):
 result=defaultdict(list);seen=set()
 for line in lines:
  p=line.split('\t'); pos=int(p[0]);ref=p[1];alt=p[2];end=int(p[3])
  record=tuple(p)
  if record in seen:continue
  seen.add(record)
  if end<pos or pos<1 or pos+len(ref)-1>len(reference):raise ValueError('invalid record span')
  if reference[pos-1:pos-1+len(ref)]!=ref.upper():raise ValueError(f'STOP: {kind} REF mismatch at {pos}')
  a=bisect.bisect_left(targets,pos);b=bisect.bisect_right(targets,end)
  for t in targets[a:b]:result[t].append(p)
 return result
if targets:
 g=covering(query(root/f'data_raw/DV005_gvcf/{sample}.hgdp_wgs.20190516.vcf.gz','%POS\\t%REF\\t%ALT\\t%END[\\t%GT\\t%GQ]\\n'),'gVCF')
 b=covering(query(Path('/project/6033734/hominid_methyl_evolution/phase2_homo/data/HGDP_genotypes') / ('chr21/original' if chrom == 21 else 'genomewide') / f'hgdp1kgp_chr{chrom}.filtered.SNV_INDEL.phased.shapeit5.bcf','%POS\\t%REF\\t%ALT\\t%END[\\t%GT]\\n'),'panel')
else:g={};b={}
out=output_dir/f'chr{chrom}_position_{sample}.tsv';counts=defaultdict(Counter)
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','position','ancestry','haplotype','archaic','status','intro_L','intro_U','opp_L','opp_U','panel_agree','gvcf_evidence_json','panel_evidence_json'])
 for pair in pairs:
  start=int(pair['hg38_C_1based']); hap={'hap1':0,'hap2':1}[pair['inferred_VCF_haplotype']]; ancestry=pair['ancestry']
  for off,archaic in ((0,'C'),(1,'G')):
   pos=start+off; grecs=g.get(pos,[]);precs=b.get(pos,[])
   def complex_record(p):return len(p[1])!=1 or any(len(a)!=1 or a not in ('A','C','G','T') for a in ([] if p[2]=='.' else p[2].split(',')))
   overlap=any(complex_record(p) for p in grecs+precs)
   if len(grecs)>1 and not overlap:raise ValueError(f'STOP: multiple conflicting gVCF records at {pos}')
   if len(grecs)==1:
    r=grecs[0];rp=int(r[0]);alts=[] if r[2]=='.' else r[2].split(',')
    # A reference block encodes the genotype at each covered reference base.
    if rp!=pos and not overlap:
     if alts:raise ValueError('STOP: non-reference span not resolved')
     actual_ref=reference[pos-1]
    else:actual_ref=r[1].upper()
    gv={'ref':actual_ref,'alts':alts,'gt':r[4],'gq':r[5],'callable':True,'complex_overlap':overlap}
   else:gv={'ref':reference[pos-1],'alts':[],'gt':'./.','gq':None,'callable':False,'complex_overlap':overlap}
   panel=[{'ref':p[1].upper(),'alts':[] if p[2]=='.' else p[2].split(','),'gt':p[4],'complex_overlap':complex_record(p)} for p in precs]
   result=classify(archaic,gv,panel,hap);status=result['status'];c=counts[ancestry];c['positions']+=1
   if status=='UNC':c['UNC']+=1
   if status!='UNC':
    c['n']+=1
    for k in ('intro_L','intro_U','opp_L','opp_U'):c[k]+=result[k]
    c['agree' if result['panel_agree'] else ('unassigned' if status=='unassigned' else 'gvcf_governed')]+=1
   w.writerow([sample,pos,ancestry,pair['inferred_VCF_haplotype'],archaic,status,*[result.get(k,'') for k in ('intro_L','intro_U','opp_L','opp_U','panel_agree')],json.dumps(gv,sort_keys=True,separators=(',',':')),json.dumps(panel,sort_keys=True,separators=(',',':'))])
summary=output_dir/f'chr{chrom}_summary_{sample}.tsv'
with summary.open('x',newline='') as f:
 keys=['positions','n','agree','gvcf_governed','unassigned','UNC','intro_L','intro_U','opp_L','opp_U'];w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry',*keys,'intro_U_minus_L'])
 for ancestry,c in sorted(counts.items()):
  if c['agree']+c['gvcf_governed']+c['unassigned']!=c['n']:raise AssertionError('STOP: class counts do not sum to n')
  if any(c[k]>c['n'] for k in ('intro_L','intro_U','opp_L','opp_U')) or c['intro_L']>c['intro_U'] or c['opp_L']>c['opp_U'] or c['n']+c['UNC']!=c['positions']:raise AssertionError('STOP: arithmetic')
  w.writerow([sample,ancestry,*[c[k] for k in keys],c['intro_U']-c['intro_L']])
print(sample,'chr22 pipeline test processed',len(targets),'positions; no genome-wide gate scored')
