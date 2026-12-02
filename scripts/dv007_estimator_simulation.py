"""Frozen seed Poisson/Garwood simulation, independent of project outcomes."""
import csv
import numpy as np
from pathlib import Path
from dv007_estimators import event_probability,garwood
seed=20261117;g=1621;mu=9.72e-8;p=event_probability(mu,g);rng=np.random.default_rng(seed)
out=Path('/project/6033734/homo_pilot/results/tables/DV007_estimator_simulation.tsv')
with out.open('x',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['n','replicates','true_expected','coverage','mean_generations','seed'])
 for n in (300000,1000000):
  x=rng.poisson(n*p,size=10000);lo,hi=garwood(x);coverage=float(np.mean((lo<=n*p)&(n*p<=hi)))
  mean=float(np.mean(np.log1p(-x/n)/np.log1p(-mu)))
  w.writerow([n,len(x),n*p,coverage,mean,seed]);print(n,coverage,mean,flush=True)
  if not .94<=coverage<=.96 or abs(mean/g-1)>.01:raise SystemExit('STOP: simulation acceptance failed')
