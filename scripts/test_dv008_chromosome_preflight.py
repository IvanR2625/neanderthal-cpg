import csv,gzip,hashlib,tempfile,unittest
from pathlib import Path
from dv008_chromosome_preflight import inspect
class Preflight(unittest.TestCase):
 def setUp(self):
  self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name);self.inputs=self.root/'input';self.inputs.mkdir();self.manifest=self.root/'manifest.tsv';self.cat=self.root/'ancestral.tsv.gz'
  names={f'{n}.{s}' for n in ('Altai','Denisova','Vindija33.19','Chagyrskaya') for s in ('vcf.gz','mask.bed.gz')}|{'hg19.fa.gz','hg38.fa.gz'}
  with self.manifest.open('w',newline='') as f:
   w=csv.writer(f,delimiter='\t');w.writerow(['local_name','url','sha256','bytes','UTC_download_time'])
   for name in sorted(names):
    path=self.inputs/name
    with gzip.open(path,'wt') as h:h.write('>chr1\nACGT\n' if name.endswith('.fa.gz') else 'test\n')
    w.writerow([name,'https://ftp.eva.mpg.de/test',hashlib.sha256(path.read_bytes()).hexdigest(),path.stat().st_size,'2026-11-22'])
  with gzip.open(self.cat,'wt') as f:f.write('chrom\tCG_start_pos1\tCG_end_pos1\treference_CG_status\nchr1\t2\t3\tancestral_CG_retained\n')
 def tearDown(self):self.temp.cleanup()
 def run_check(self):return inspect(1,self.inputs,self.manifest,self.cat)
 def test_valid(self):self.assertEqual(self.run_check()['candidate_pairs'],1)
 def test_tamper(self):
  with (self.inputs/'Altai.vcf.gz').open('ab') as f:f.write(b'x')
  with self.assertRaises(ValueError):self.run_check()
 def test_duplicate(self):
  with gzip.open(self.cat,'at') as f:f.write('chr1\t2\t3\tancestral_CG_retained\n')
  with self.assertRaises(ValueError):self.run_check()
 def test_wrong_contig(self):
  with gzip.open(self.cat,'at') as f:f.write('chr2\t4\t5\tancestral_CG_retained\n')
  with self.assertRaises(ValueError):self.run_check()
if __name__=='__main__':unittest.main()
