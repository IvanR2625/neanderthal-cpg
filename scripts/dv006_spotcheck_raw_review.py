"""Independently retrieve raw sample records with bcftools and samtools."""
import bisect,csv,gzip,math,os,subprocess
from pathlib import Path
root=Path('/project/6033734/homo_pilot'); raw=root/'data_raw/DV003_chr22'
paths={'Vindija33.19':('Vindija/VCF/Vindija33.19/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Vindija33.19/chr22_mask.bed.gz'),'Altai':('Vindija/VCF/Altai/chr22_mq25_mapab100.vcf.gz','Vindija/FilterBed/Altai/chr22_mask.bed.gz'),'Chagyrskaya':('/project/6033734/homo_pilot/data_work/DV006_Chagyrskaya_chr22.bgz.vcf.gz','Chagyrskaya/FilterBed/chr22_mask.bed.gz')}
with (root/'results/tables/DV006_handcheck_sample.tsv').open() as f:samples=list(csv.DictReader(f,delimiter='\t'))
wanted={int(x['position']) for x in samples};maps={}
with gzip.open(root/'data_work/DV006_chr22_pair_mapping.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  p=int(r['hg38_C_1based'])
  if p in wanted:maps[p]=r
if len(wanted)!=200 or len(maps)!=200 or any(r['mapping_status']!='unique_adjacent' for r in maps.values()):raise SystemExit('STOP: sample missing/ambiguous mapping requires manual resolution')
oldpos=sorted({int(m[f'hg19_for_{s}_1based']) for m in maps.values() for s in ('C','G')})
regfile=root/'data_work/DV006_spotcheck_regions.tsv'
regions=''.join(f'22\t{p}\t{p}\n' for p in oldpos)
if regfile.exists():
 if regfile.read_text()!=regions:raise ValueError('Existing region file differs')
else:regfile.write_text(regions)
def fasta_map(path,positions):
 args=[f'chr22:{p}-{p}' for p in positions]
 text=subprocess.check_output(['samtools','faidx',str(path),*args],text=True)
 out={};key=None
 for line in text.splitlines():
  if line.startswith('>'):key=int(line.split(':')[1].split('-')[0]);out[key]=''
  else:out[key]+=line.upper()
 if set(out)!=set(positions) or any(len(v)!=1 for v in out.values()):raise ValueError('FASTA query incomplete')
 return out
hg19=fasta_map(root/'data_work/DV006_hg19_chr22.fa',oldpos)
newpos=sorted({p+x for p in wanted for x in (0,1)})
hg38=fasta_map(root/'data_work/DV006_hg38_chr22.fa',newpos)
records={};masks={}
for name,(vcf,bed) in paths.items():
 rawq=subprocess.check_output(['bcftools','query','-R',str(regfile),'-f','%POS\\t%REF\\t%ALT[\\t%GT\\t%GQ]\\n',str(raw/vcf)],text=True)
 d={}
 for line in rawq.splitlines():
  p,ref,alt,gt,gq=line.split('\t');p=int(p)
  if p in d:raise ValueError('Duplicate source record')
  d[p]=(ref.upper(),alt.upper(),gt,gq)
 records[name]=d
 intervals=[]
 with gzip.open(raw/bed,'rt') as f:
  for line in f:
   chrom,a,b,*_=line.split();intervals.append((int(a),int(b)))
 intervals.sort(); masks[name]=(intervals,[a for a,b in intervals])
def covered(name,p):
 intervals,starts=masks[name];j=bisect.bisect_right(starts,p-1)-1
 return j>=0 and intervals[j][0]<=p-1<intervals[j][1]
order=['outside_mask','no_record','gq_low_or_missing','non_snv_or_ambiguous','ref_mismatch']
comp=str.maketrans('ACGT','TGCA')
def independently_call(name,m):
 result=[]
 for side,off in (('C',0),('G',1)):
  p=int(m[f'hg19_for_{side}_1based']);target=hg38[int(m['hg38_C_1based'])+off]; rec=records[name].get(p)
  if not covered(name,p):result.append(('outside_mask',None));continue
  if rec is None:result.append(('no_record',None));continue
  ref,alt,gt,gq=rec
  try:q=float(gq)
  except ValueError:q=float('nan')
  if not math.isfinite(q) or q<30:result.append(('gq_low_or_missing',None));continue
  alleles=[ref] if alt=='.' else [ref,alt]
  parts=gt.replace('|','/').split('/')
  if ref not in 'ACGT' or len(ref)!=1 or (alt!='.' and (len(alt)!=1 or alt not in 'ACGT')) or len(parts)!=2 or any(not x.isdigit() or int(x)>=len(alleles) for x in parts):result.append(('non_snv_or_ambiguous',None));continue
  lifted=ref if m['strand']=='+' else ref.translate(comp)
  if ref!=hg19[p] or target not in 'ACGT' or lifted!=target:result.append(('ref_mismatch',None));continue
  vals=[alleles[int(x)] for x in parts]
  if m['strand']=='-':vals=[x.translate(comp) for x in vals]
  result.append(('ok',vals))
 bad=[x[0] for x in result if x[0]!='ok']
 if bad:return min(bad,key=order.index)
 return 'intact' if result[0][1]==['C','C'] and result[1][1]==['G','G'] else 'nonintact'
def classify(v,a,c):
 if v not in ('intact','nonintact'):return v
 if v=='nonintact':return 'vindija_not_intact'
 if a=='intact' and c=='intact':return 'HCA'
 if (a=='intact' and c=='nonintact') or (c=='intact' and a=='nonintact'):return 'third_neanderthal_nonintact'
 if a=='intact' or c=='intact':return 'HCA'
 if a=='nonintact' and c=='nonintact':return 'no_second_neanderthal_intact'
 bad=[x for x in (a,c) if x not in ('intact','nonintact')]
 return min(bad,key=order.index) if bad else 'other'
out=root/'results/tables/DV006_spotcheck_raw_review.tsv';errors=0
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['group','hg38_position','expected','independent','vindija','altai','chagyrskaya','matches','reference_hg38','source_hg19','raw_records_by_genome'])
 for r in samples:
  pos=int(r['position']);m=maps[pos];calls=[independently_call(n,m) for n in paths];actual=classify(*calls);ok=actual==r['GQ30'];errors+=not ok
  a=int(m['hg19_for_C_1based']); b=int(m['hg19_for_G_1based'])
  evidence=';'.join(n+':'+','.join(str(covered(n,p))+'/'+str(records[n].get(p)) for p in (a,b)) for n in paths)
  w.writerow([r['group'],pos,r['GQ30'],actual,*calls,int(ok),hg38[pos]+hg38[pos+1],hg19[a]+hg19[b],evidence])
print('Independent bcftools/samtools record comparison:',len(samples),'positions;',errors,'disagreements; report',out)
if errors:raise SystemExit('STOP: disagreement; fix, rerun and resample')
