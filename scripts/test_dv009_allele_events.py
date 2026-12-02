import unittest
from dv009_allele_events import event_kind,events
class TestEvents(unittest.TestCase):
 def test_kinds(self):
  self.assertEqual(event_kind('C','T'),'TS');self.assertEqual(event_kind('G','A'),'TS');self.assertEqual(event_kind('C','A'),'TV')
 def test_unassigned(self):self.assertEqual(events('C',{},[],0,'unassigned'),('UNASSIGNED','UNASSIGNED'))
 def test_phased(self):
  gv={'ref':'C','alts':['T'],'gt':'0/1'};p=[{'ref':'C','alts':['T'],'gt':'0|1'}]
  self.assertEqual(events('C',gv,p,1,'assigned_heterozygous'),('TS','RET'))
 def test_both_nonarchaic_different_types(self):
  gv={'ref':'C','alts':['T','A'],'gt':'1/2'}
  self.assertEqual(events('C',gv,[],0,'assigned_homo_or_both_nonarchaic'),('DISRUPTED_TYPE_UNRESOLVED',)*2)
if __name__=='__main__':unittest.main()
