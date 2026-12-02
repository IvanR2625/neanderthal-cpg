import unittest
from dv007_position_rules import classify,panel_decode
class Rules(unittest.TestCase):
 def setUp(self):
  self.panel=[{'ref':'C','alts':['A'],'gt':'0|0'}]
  self.het={'ref':'C','alts':['G'],'gt':'0|1','gq':99,'callable':True}
  self.hom={**self.het,'gt':'1/1','gq':92}
 def test_00512_C(self):
  r=classify('C',self.het,self.panel,0);self.assertEqual((r['status'],r['intro_L'],r['intro_U']),('unassigned',0,1))
 def test_00512_G(self):
  r=classify('G',self.het,self.panel,0);self.assertEqual((r['status'],r['intro_L'],r['intro_U']),('unassigned',0,1))
 def test_00513_C(self):
  r=classify('C',self.hom,self.panel,0);self.assertEqual((r['intro_L'],r['intro_U'],r['opp_L'],r['opp_U']),(1,1,1,1))
 def test_00513_G(self):
  r=classify('G',self.hom,self.panel,0);self.assertEqual((r['status'],r['intro_L'],r['intro_U']),('RET',0,0))
 def test_split_phase(self):
  rows=[{'ref':'C','alts':['A'],'gt':'1|0'},{'ref':'C','alts':['T'],'gt':'0|0'}]
  r=classify('C',{'ref':'C','alts':['A'],'gt':'0/1','gq':30,'callable':True},rows,0)
  self.assertEqual((r['intro_L'],r['intro_U'],r['opp_L'],r['opp_U']),(1,1,0,0))
 def test_split_conflict(self):
  rows=[{'ref':'C','alts':['A'],'gt':'1|0'},{'ref':'C','alts':['T'],'gt':'1|0'}]
  self.assertIsNone(panel_decode(rows))
  self.assertEqual(classify('C',{'ref':'C','alts':['A'],'gt':'0/1','gq':30,'callable':True},rows,0)['status'],'unassigned')
 def test_missing_gt_even_with_high_gq(self):self.assertEqual(classify('C',{**self.het,'gt':'./.','gq':99},self.panel,0)['status'],'UNC')
 def test_missing_gq(self):self.assertEqual(classify('C',{**self.het,'gq':None},self.panel,0)['status'],'UNC')
 def test_symbolic(self):self.assertEqual(classify('C',self.het,[{'ref':'C','alts':['*'],'gt':'0|0'}],0)['status'],'UNC')
 def test_homo_without_panel(self):self.assertEqual(classify('C',self.hom,[],0)['intro_L'],1)
 def test_unphased_heterozygote(self):self.assertEqual(classify('C',self.het,[{'ref':'C','alts':['G'],'gt':'0/1'}],0)['status'],'unassigned')
if __name__=='__main__':unittest.main()
