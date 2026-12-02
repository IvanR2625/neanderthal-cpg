"""Inspect individual chr22 gVCF record semantics without analysis outcomes."""
import collections,csv,gzip,json,sys
from pathlib import Path
root=Path('/project/6033734/homo_pilot');sample=sys.argv[1]
source=root/f'data_work/DV006_remote_extract/{sample}.chr22.vcf.gz'
c=collections.Counter();examples=[];last_pos=0;last_end=0
with gzip.open(source,'rt') as f:
 for line in f:
  if line.startswith('#'):continue
  p=line.rstrip('\n').split('\t')
  if len(p)!=10 or p[0]!='chr22':raise ValueError('Unexpected sample or contig')
  pos=int(p[1]);info=dict(x.split('=',1) if '=' in x else (x,'') for x in p[7].split(';'))
  end=int(info.get('END',pos));fmt=dict(zip(p[8].split(':'),p[9].split(':')))
  if end<pos:raise ValueError('END before POS')
  c['records']+=1;c['reference_blocks' if 'END' in info else 'single_record']+=1
  c['overlap_previous']+=pos<=last_end;c['out_of_order']+=pos<last_pos
  c['missing_gt']+='.' in fmt.get('GT','.');c['missing_gq']+=fmt.get('GQ','.')=='.'
  c['records_alt_present']+=p[4]!='.';c['records_filter_pass']+=p[6]=='PASS'
  if len(examples)<5 and (('END' in info and fmt.get('GT')=='0/0') or (p[4]!='.')):
   examples.append({'pos':pos,'end':end,'ref':p[3],'alt':p[4],'filter':p[6],'gt':fmt.get('GT'),'gq':fmt.get('GQ')})
  last_pos=pos;last_end=max(last_end,end)
result={'sample':sample,'counts':dict(c),'examples':examples}
out=root/f'results/tables/DV006_gvcf_structure_{sample}.json'
with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
print(json.dumps(result,sort_keys=True))
if c['out_of_order'] or c['overlap_previous']:raise SystemExit('STOP: overlapping or out-of-order records require investigation')
