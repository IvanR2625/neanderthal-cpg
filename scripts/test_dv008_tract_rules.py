import unittest
from dv008_tract_rules import partition
class TractRules(unittest.TestCase):
 def t(self,a,b,h='hap1',anc='Neanderthal',tid='a'):return {'start':a,'end':b,'hap':h,'ancestry':anc,'tract_id':tid}
 def test_single(self):
  r=partition([self.t(0,10)]);self.assertTrue(r[0]['primary_neanderthal']);self.assertTrue(r[0]['opposite_control_eligible'])
 def test_same_hap_union(self):
  r=partition([self.t(0,10,tid='a'),self.t(5,15,tid='b')]);self.assertEqual(sum(x['end']-x['start'] for x in r if x['primary_neanderthal']),15);self.assertEqual(r[1]['contributing_tracts'],('a','b'))
 def test_different_ancestry(self):
  r=partition([self.t(0,10,tid='a'),self.t(5,15,anc='Denisova',tid='b')]);self.assertTrue(r[1]['ancestry_ambiguous']);self.assertFalse(r[1]['primary_neanderthal']);self.assertFalse(r[1]['descriptive_denisova'])
 def test_opposite(self):
  r=partition([self.t(0,10,tid='a'),self.t(5,7,h='hap2',tid='b')]);self.assertEqual(sum(x['end']-x['start'] for x in r if x['primary_neanderthal']),8);self.assertTrue(all(not x['opposite_control_eligible'] for x in r if x['both_haplotypes_introgressed']))
 def test_both_label(self):self.assertFalse(partition([self.t(0,5,anc='Both')])[0]['primary_neanderthal'])
 def test_denisova_separate(self):
  r=partition([self.t(0,5,anc='Denisova')])[0];self.assertFalse(r['primary_neanderthal']);self.assertTrue(r['descriptive_denisova'])
 def test_touching_not_overlap(self):
  r=partition([self.t(0,5,tid='a'),self.t(5,10,h='hap2',tid='b')]);self.assertTrue(all(not x['both_haplotypes_introgressed'] for x in r))
 def test_reject_duplicate_id(self):
  with self.assertRaises(ValueError):partition([self.t(0,5),self.t(4,9)])
 def test_reject_unknown(self):
  with self.assertRaises(ValueError):partition([self.t(0,5,anc='unknown')])
if __name__=='__main__':unittest.main()
