import unittest
import numpy as np
from dv007_estimators import event_probability,expected_count,garwood,implied_generations,bh,paired_block_bootstrap
class Estimators(unittest.TestCase):
 def test_generations(self):self.assertEqual(round(47000/29),1621)
 def test_cpg_probability(self):self.assertAlmostEqual(event_probability(9.72e-8,1621),1.5755e-4,delta=1e-8)
 def test_noncpg_probability(self):self.assertAlmostEqual(event_probability(9.72e-8/9.5,1621),1.659e-5,delta=1e-8)
 def test_expectation(self):self.assertAlmostEqual(expected_count(300000,9.72e-8,1621),47.26,delta=.05)
 def test_garwood(self):
  lo,hi=garwood(47);self.assertAlmostEqual(lo,34.5,delta=.3);self.assertAlmostEqual(hi,62.5,delta=.3)
 def test_zero(self):self.assertEqual(garwood(0)[0],0)
 def test_extremes(self):
  self.assertAlmostEqual(event_probability(8e-8,round(44000/30)),1.17e-4,delta=1e-6)
  self.assertAlmostEqual(event_probability(1.3e-7,round(51000/25)),2.65e-4,delta=1e-6)
 def test_inversion(self):self.assertAlmostEqual(implied_generations(event_probability(9.72e-8,1621),9.72e-8),1621,places=8)
 def test_bh(self):np.testing.assert_allclose(bh([.04,.001,.03]),[.04,.003,.04])
 def test_shared_blocks(self):
  x=np.array([[1,0],[0,1]]);n=np.array([[10,10],[10,10]])
  np.testing.assert_allclose(paired_block_bootstrap(x,n,reps=20),.05)
if __name__=='__main__':unittest.main()
