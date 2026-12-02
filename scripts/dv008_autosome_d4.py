"""Draft: per-autosome DV-006 D4 staging; not a full worker or publication step.

This produces D4 evidence and audit only. It must not be used as the wrapper's
full worker until chr22 parity, controls, callability and publication are tested.
"""
import argparse,bisect,csv,gzip,itertools,json,os
from collections import Counter,defaultdict
from pathlib import Path
from dv006_d4_rules import pair,decide
from dv008_chromosome_preflight import inspect

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--chrom',type=int,required=True);ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--source-manifest',type=Path,required=True);ap.add_argument('--catalogue',type=Path,required=True);ap.add_argument('--chain',type=Path,required=True);args=ap.parse_args()
 chrom=args.chrom;root=args.output;root.mkdir(parents=True,exist_ok=True)
 pre=inspect(chrom,args.input,args.source_manifest,args.catalogue)
 for key in ('hg19','hg38'):
  with gzip.open(args.input/f'{key}.fa.gz','rt') as f:
   if next(f).strip()!=f'>chr{chrom}':raise ValueError('FASTA contig')
   seq=''.join(line.strip().upper() for line in f)
  if key=='hg19':oldref=seq
  else:newref=seq
 blocks=[]
 with gzip.open(args.chain,'rt') as f:
  for line in f:
   p=line.split()
   if not p:continue
   if p[0]=='chain':
    _,_,dest,_,ts,ta,_,query,qs,strand,qa,_,cid=p
    if ts!='+':raise ValueError('Unexpected chain target strand')
    t,q,qs=int(ta),int(qa),int(qs);continue
   length=int(p[0])
   if query==f'chr{chrom}':
    start=q if strand=='+' else qs-q-length;blocks.append((start,start+length,dest,t,strand,cid))
   t+=length;q+=length
   if len(p)==3:t+=int(p[1]);q+=int(p[2])
 blocks.sort();starts=[b[0] for b in blocks];maxends=[];m=0
 for b in blocks:m=max(m,b[1]);maxends.append(m)
 def hits(pos):
  i=bisect.bisect_right(starts,pos)-1;found=[]
  while i>=0 and maxends[i]>pos:
   a,b,dest,t,strand,cid=blocks[i]
   if a<=pos<b:found.append((dest,t+pos-a if strand=='+' else t+b-1-pos,strand,cid))
   i-=1
  return found
 rows=[];requested=set();mapping_counts=Counter()
 with gzip.open(args.catalogue,'rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   pos=int(r['CG_start_pos1']);x,y=hits(pos-1),hits(pos)
   if len(x)!=1 or len(y)!=1:status='unmapped_or_ambiguous';data=None
   elif x[0][0]!=f'chr{chrom}' or y[0][0]!=f'chr{chrom}' or x[0][2:]!=y[0][2:] or abs(x[0][1]-y[0][1])!=1:status='nonadjacent_or_different_chain';data=None
   else:
    status='unique_adjacent';data=(x[0][1],y[0][1],x[0][2]);requested.update((data[0],data[1]))
   rows.append((pos,r['reference_CG_status'],status,data));mapping_counts[status]+=1
 if len(rows)!=pre['candidate_pairs']:raise ValueError('catalogue changed after preflight')
 names=('Vindija33.19','Altai','Chagyrskaya','Denisova');evidence_paths=[];reference_audit={};comp=str.maketrans('ACGT','TGCA')
 for name in names:
  mask=bytearray(len(oldref))
  with gzip.open(args.input/f'{name}.mask.bed.gz','rt') as f:
   for line in f:
    label,a,b,*_=line.split();a=int(a);b=int(b)
    if label not in (str(chrom),f'chr{chrom}') or not 0<=a<=b<=len(mask):raise ValueError('Invalid FilterBed interval')
    mask[a:b]=b'\x01'*(b-a)
  records={}
  with gzip.open(args.input/f'{name}.vcf.gz','rt') as f:
   for line in f:
    if line.startswith('#'):continue
    p=line.rstrip('\n').split('\t');pos=int(p[1])-1
    if pos not in requested:continue
    if pos in records:raise ValueError(f'Duplicate VCF position {pos+1}')
    if len(p)<10 or p[0] not in (str(chrom),f'chr{chrom}') or not 0<=pos<len(oldref):raise ValueError('VCF format or contig')
    fmt=dict(zip(p[8].split(':'),p[9].split(':')));ref=p[3].upper()
    records[pos]=(ref,p[4].upper(),fmt.get('GT','.'),fmt.get('GQ','.'),len(ref)==1 and ref in 'ACGT' and oldref[pos]==ref)
  out=root/f'chr{chrom}.{name}.d4_evidence.tsv.gz';tmp=Path(str(out)+'.tmp')
  if out.exists() or tmp.exists():raise FileExistsError(out)
  audit=Counter()
  try:
   with gzip.open(tmp,'wt',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['pos','strand','C_mask','C_ref','C_alt','C_gt','C_gq','C_source_ref_match','G_mask','G_ref','G_alt','G_gt','G_gq','G_source_ref_match'])
    for pos,stratum,status,data in rows:
     if data is None:continue
     a,b,strand=data;outfields=[]
     for src,target in ((a,pos-1),(b,pos)):
      rec=records.get(src);onmask=bool(mask[src])
      if rec is None:outfields += [int(onmask),'.','.','.','.',0];audit['no_record']+=1;continue
      ref,alt,gt,gq,source_match=rec;outfields += [int(onmask),ref,alt,gt,gq,int(source_match)]
      if len(ref)==1 and ref in 'ACGT':
       audit['source_assessable']+=1;audit['source_match']+=source_match
       if newref[target] in 'ACGT':
        audit['target_assessable']+=1;lifted=ref if strand=='+' else ref.translate(comp);audit['target_match']+=lifted==newref[target]
      else:audit['unassessable_ref']+=1
     w.writerow([pos,strand,*outfields])
   os.link(tmp,out)
  finally:tmp.unlink(missing_ok=True)
  reference_audit[name]=dict(audit);evidence_paths.append(out)
  for kind in ('source','target'):
   den=audit[kind+'_assessable'];num=audit[kind+'_match']
   if not den or num/den<.999:raise ValueError(f'STOP reference agreement {name} {kind}: {num}/{den}')
  del records,mask
 output=root/f'chr{chrom}.d4_status.tsv.gz';tmp=Path(str(output)+'.tmp');counts=defaultdict(Counter)
 if output.exists() or tmp.exists():raise FileExistsError(output)
 streams=[gzip.open(p,'rt') for p in evidence_paths]
 def e(r,s):return {'mask':r[s+'_mask']=='1','record':r[s+'_ref']!='.','gq':r[s+'_gq'],'ref':r[s+'_ref'],'alt':r[s+'_alt'],'gt':r[s+'_gt'],'source_ref_match':r[s+'_source_ref_match']=='1'}
 try:
  readers=[csv.DictReader(f,delimiter='\t') for f in streams]
  with gzip.open(tmp,'wt',newline='') as f:
   w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['chrom','position','reference_status','GQ30','GQ20','GQ40','mask_only']+[f'GQ30_{n}' for n in names])
   for pos,stratum,status,data in rows:
    if data is None:
     result={k:'mapping_failure' for k in ('GQ30','GQ20','GQ40','mask_only')};primary={n:'mapping_failure' for n in names}
    else:
     rs=[next(reader,None) for reader in readers]
     if any(r is None or int(r['pos'])!=pos for r in rs):raise ValueError('Evidence row mismatch')
     calls={}
     for mode,threshold in (('GQ30',30),('GQ20',20),('GQ40',40),('mask_only',None)):
      calls[mode]={n:pair(e(r,'C'),e(r,'G'),newref[pos-1],newref[pos],r['strand'],threshold) for n,r in zip(names,rs)}
     result={k:decide(v['Vindija33.19'],v['Altai'],v['Chagyrskaya']) for k,v in calls.items()};primary=calls['GQ30']
    for mode,value in result.items():counts[mode][value]+=1;counts[mode+'|'+stratum][value]+=1
    w.writerow([f'chr{chrom}',pos,stratum,*[result[k] for k in ('GQ30','GQ20','GQ40','mask_only')],*[primary[n] for n in names]])
   if any(next(r,None) is not None for r in readers):raise ValueError('Extra evidence rows')
  os.link(tmp,output)
 finally:
  for f in streams:f.close()
  tmp.unlink(missing_ok=True)
 audit={'preflight':pre,'mapping':dict(mapping_counts),'reference_audit':reference_audit,'counts':{k:dict(v) for k,v in counts.items()},'note':'D4 staging only; control/callability and output publication not performed'}
 with (root/f'chr{chrom}.d4_audit.json').open('x') as f:json.dump(audit,f,indent=2);f.write('\n')
 print('D4 staging complete; NOT full workflow or a gate.')
if __name__=='__main__':main()
