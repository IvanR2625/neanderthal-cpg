import unittest
from dv009_intersect_hca import intersect
class TestIntersection(unittest.TestCase):
 def row(self,**kw):
  return dict({'primary_neanderthal':'1','opposite_control_eligible':'1','start0':'10','end0':'15','sample':'a','hap':'hap1'},**kw)
 def test_pair_boundary(self):
  self.assertEqual([x[1] for x in intersect([10,11,12,13,14,15], [self.row()])],[11,12,13,14])
 def test_exclusion(self):self.assertEqual(list(intersect([11],[self.row(primary_neanderthal='0')])),[])
 def test_duplicates_fail(self):
  with self.assertRaises(ValueError):list(intersect([11],[self.row(),self.row(hap='hap2')]))
 def test_touching_intervals_preserve_spanning_pair(self):
  x=self.row(start0='10',end0='13');y=self.row(start0='13',end0='15')
  self.assertEqual([r[1] for r in intersect([13],[x,y])],[13])
 def test_excluded_gap_not_bridged(self):
  x=self.row(start0='10',end0='12');y=self.row(start0='13',end0='15')
  self.assertEqual(list(intersect([12],[x,y])),[])
 def test_unpaired_fails(self):
  with self.assertRaises(ValueError):list(intersect([11],[self.row(opposite_control_eligible='0')]))
if __name__=='__main__':unittest.main()
