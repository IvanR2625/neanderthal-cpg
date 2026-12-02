"""Expected per-position opportunities for chr22 workflow tests; no G1 gate."""
import csv,math
from pathlib import Path
root=Path('/project/6033734/homo_pilot');g=round(47000/29);mu=9.72e-8
p=-math.expm1(g*math.log1p(-mu));pn=-math.expm1(g*math.log1p(-mu/9.5))
def load(path):
 with path.open() as f:return {(r['sample'],r['ancestry']):r for r in csv.DictReader(f,delimiter='\t')}
cpg=load(root/'results/tables/DV007_chr22_position_summary_v3_all.tsv');non=load(root/'results/tables/DV007_chr22_noncpg_summary_all.tsv')
if set(cpg)!=set(non):raise ValueError('STOP unmatched CpG/control groups')
out=root/'results/tables/DV007_chr22_expected_test.tsv'
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample','ancestry','cpg_callable_positions','cpg_expected','noncpg_callable_positions','noncpg_expected','g_generations','p_cpg','p_noncpg'])
 for key in sorted(cpg):
  n=int(cpg[key]['n']);nn=int(non[key]['n'])
  w.writerow([*key,n,format(n*p,'.12g'),nn,format(nn*pn,'.12g'),g,format(p,'.12g'),format(pn,'.12g')])
print('Expected values saved for chr22 test only; G1 is not scored on one chromosome.')
