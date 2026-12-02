import csv,gzip,hashlib,json,subprocess,sys,tempfile,unittest
from pathlib import Path
class DraftD4(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name);self.i=self.root/'inputs';self.i.mkdir();self.o=self.root/'out';self.o.mkdir();self.cat=self.root/'catalogue.tsv.gz';self.chain=self.root/'chain.gz';self.manifest=self.root/'manifest.tsv'
  with gzip.open(self.chain,'wt') as f:f.write('chain 1 chr1 6 + 0 6 chr1 6 + 0 6 1\n6\n')
  with gzip.open(self.cat,'wt') as f:f.write('chrom\tCG_start_pos1\tCG_end_pos1\treference_CG_status\nchr1\t3\t4\tancestral_CG_retained\n')
  self.names={f'{n}.{s}' for n in ('Altai','Denisova','Vindija33.19','Chagyrskaya') for s in ('vcf.gz','mask.bed.gz')}|{'hg19.fa.gz','hg38.fa.gz'}
  for name in self.names:
   with gzip.open(self.i/name,'wt') as f:
    if name.endswith('.fa.gz'):f.write('>chr1\nAACGTT\n')
    elif name.endswith('.mask.bed.gz'):f.write('1\t0\t6\n')
    else:f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n1\t3\t.\tC\t.\t.\tPASS\t.\tGT:GQ\t0/0:40\n1\t4\t.\tG\t.\t.\tPASS\t.\tGT:GQ\t0/0:40\n')
  self.write_manifest()
 def tearDown(self):self.tmp.cleanup()
 def write_manifest(self):
  with self.manifest.open('w',newline='') as f:
   w=csv.writer(f,delimiter='\t');w.writerow(['local_name','url','sha256','bytes','UTC_download_time'])
   for name in sorted(self.names):
    p=self.i/name;w.writerow([name,'https://ftp.eva.mpg.de/test',hashlib.sha256(p.read_bytes()).hexdigest(),p.stat().st_size,'2026-11-22'])
 def run_worker(self):
  script=Path(__file__).with_name('dv008_autosome_d4.py')
  return subprocess.run([sys.executable,str(script),'--chrom','1','--input',str(self.i),'--output',str(self.o),'--source-manifest',str(self.manifest),'--catalogue',str(self.cat),'--chain',str(self.chain)],capture_output=True,text=True)
 def test_intact_pair(self):
  run=self.run_worker();self.assertEqual(run.returncode,0,run.stderr)
  with gzip.open(self.o/'chr1.d4_status.tsv.gz','rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
  self.assertEqual(rows[0]['GQ30'],'HCA');self.assertEqual(rows[0]['mask_only'],'HCA')
 def test_low_quality_primary_only(self):
  p=self.i/'Altai.vcf.gz'
  with gzip.open(p,'wt') as f:f.write('1\t3\t.\tC\t.\t.\tPASS\t.\tGT:GQ\t0/0:25\n1\t4\t.\tG\t.\t.\tPASS\t.\tGT:GQ\t0/0:25\n')
  p=self.i/'Chagyrskaya.vcf.gz'
  with gzip.open(p,'wt') as f:f.write('1\t3\t.\tC\t.\t.\tPASS\t.\tGT:GQ\t0/0:25\n1\t4\t.\tG\t.\t.\tPASS\t.\tGT:GQ\t0/0:25\n')
  self.write_manifest();run=self.run_worker();self.assertEqual(run.returncode,0,run.stderr)
  with gzip.open(self.o/'chr1.d4_status.tsv.gz','rt') as f:r=next(csv.DictReader(f,delimiter='\t'))
  self.assertEqual(r['GQ30'],'gq_low_or_missing');self.assertEqual(r['GQ20'],'HCA');self.assertEqual(r['mask_only'],'HCA')
if __name__=='__main__':unittest.main()
