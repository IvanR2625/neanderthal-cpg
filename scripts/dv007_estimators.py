"""Protocol estimator functions; no data inputs or hypothesis tests."""
import math
import numpy as np
from scipy.stats import chi2

def event_probability(mu,g):
 if not 0<=mu<1 or g<0:raise ValueError('invalid mutation rate or generations')
 return -math.expm1(g*math.log1p(-mu))
def expected_count(n,mu,g):
 if n<0:raise ValueError('negative opportunities')
 return n*event_probability(mu,g)
def garwood(count,alpha=.05):
 x=np.asarray(count)
 if np.any(x<0) or np.any(x!=np.floor(x)) or not 0<alpha<1:raise ValueError('invalid count or alpha')
 lo=np.where(x==0,0.,chi2.ppf(alpha/2,2*x)/2)
 hi=chi2.ppf(1-alpha/2,2*(x+1))/2
 return (float(lo),float(hi)) if x.ndim==0 else (lo,hi)
def implied_generations(fraction,mu):
 if not 0<mu<1 or not 0<=fraction<1:raise ValueError('invalid fraction or mutation rate')
 return math.log1p(-fraction)/math.log1p(-mu)
def bh(p):
 p=np.asarray(p,dtype=float)
 if p.ndim!=1 or not np.isfinite(p).all() or np.any((p<0)|(p>1)):raise ValueError('invalid p values')
 n=len(p)
 if not n:return p.copy()
 order=np.argsort(p,kind='stable');adj=np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1]
 out=np.empty(n);out[order]=np.minimum(adj,1);return out
def paired_block_bootstrap(x,n,reps=10000,seed=20261117):
 x=np.asarray(x);n=np.asarray(n)
 if x.ndim!=2 or x.shape!=n.shape or not len(x) or np.any(x<0) or np.any(n<0) or np.any(x>n) or reps<1:raise ValueError('invalid block tables')
 # Sum individuals within each block first; each sampled block moves together.
 bx=x.sum(axis=1);bn=n.sum(axis=1);rng=np.random.default_rng(seed);out=np.empty(reps)
 for j in range(reps):
  ids=rng.integers(0,len(bx),size=len(bx));den=bn[ids].sum()
  if den==0:raise ValueError('bootstrap replicate has no opportunities')
  out[j]=bx[ids].sum()/den
 return out
