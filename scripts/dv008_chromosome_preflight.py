"""Verify scratch source fingerprints and ancestral keys; not an analysis."""
import argparse,csv,gzip,hashlib,json
from collections import Counter
from pathlib import Path

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()

def inspect(chrom,inputs,manifest,catalogue):
 if chrom not in range(1,23):raise ValueError('Expected autosome 1–22')
 expected={f'{n}.{suffix}' for n in ('Altai','Denisova','Vindija33.19','Chagyrskaya') for suffix in ('vcf.gz','mask.bed.gz')}|{'hg19.fa.gz','hg38.fa.gz'}
 with manifest.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 if len(rows)!=len(expected) or {r['local_name'] for r in rows}!=expected:raise ValueError('Incomplete or duplicate manifest')
 for row in rows:
  path=inputs/row['local_name']
  if not path.is_file() or path.stat().st_size!=int(row['bytes']) or sha(path)!=row['sha256']:raise ValueError(f'Source mismatch: {path.name}')
  if not row['url'].startswith(('https://ftp.eva.mpg.de/','https://hgdownload.soe.ucsc.edu/')):raise ValueError('Unexpected source URL')
 keys=set();strata=Counter()
 with gzip.open(catalogue,'rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['chrom']!=f'chr{chrom}':raise ValueError('Catalogue contig mismatch')
   a,b=int(r['CG_start_pos1']),int(r['CG_end_pos1'])
   if a<1 or b!=a+1 or a in keys:raise ValueError('Catalogue key not unique and adjacent')
   keys.add(a);strata[r['reference_CG_status']]+=1
 for build in ('hg19','hg38'):
  with gzip.open(inputs/f'{build}.fa.gz','rt') as f:
   if next(f).strip()!=f'>chr{chrom}':raise ValueError(f'{build} FASTA contig mismatch')
 if not keys:raise ValueError('Empty ancestral catalogue')
 return {'chrom':chrom,'catalogue_path':str(catalogue),'catalogue_sha256':sha(catalogue),'candidate_pairs':len(keys),'descriptive_reference_strata':dict(strata),'source_files':len(rows),'status':'preflight_only_no_analysis'}

def main():
 p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True);p.add_argument('--input',type=Path,required=True);p.add_argument('--source-manifest',type=Path,required=True);p.add_argument('--catalogue',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 result=inspect(a.chrom,a.input,a.source_manifest,a.catalogue)
 with a.output.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
 print('Source/key preflight only; no biological analysis or gate.')
if __name__=='__main__':main()
