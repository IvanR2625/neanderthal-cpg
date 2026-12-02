import unittest
from dv006_d4_rules import base,pair,decide
class D4(unittest.TestCase):
 def setUp(self):
  self.c={'mask':True,'record':True,'gq':'30','ref':'C','alt':'.','gt':'0/0','source_ref_match':True};self.g={**self.c,'ref':'G'}
 def b(self,**kw):return {**self.c,**kw}
 def test_mask(self):self.assertEqual(base(self.b(mask=False),'C','+')[0],'outside_mask')
 def test_no_record(self):self.assertEqual(base(self.b(record=False),'C','+')[0],'no_record')
 def test_gq_missing(self):self.assertEqual(base(self.b(gq='.'),'C','+')[0],'gq_low_or_missing')
 def test_gq_low(self):self.assertEqual(base(self.b(gq='29'),'C','+')[0],'gq_low_or_missing')
 def test_gq_boundary(self):self.assertEqual(base(self.c,'C','+')[0],'ok')
 def test_mask_only_missing_gq(self):self.assertEqual(base(self.b(gq='.'),'C','+',None)[0],'ok')
 def test_gq_nan(self):self.assertEqual(base(self.b(gq='nan'),'C','+')[0],'gq_low_or_missing')
 def test_indel(self):self.assertEqual(base(self.b(alt='CC'),'C','+')[0],'non_snv_or_ambiguous')
 def test_multiallelic(self):self.assertEqual(base(self.b(alt='A,T'),'C','+')[0],'non_snv_or_ambiguous')
 def test_symbolic(self):self.assertEqual(base(self.b(alt='<DEL>'),'C','+')[0],'non_snv_or_ambiguous')
 def test_missing_gt(self):self.assertEqual(base(self.b(gt='./.'),'C','+')[0],'non_snv_or_ambiguous')
 def test_partial_gt(self):self.assertEqual(base(self.b(gt='0/.'),'C','+')[0],'non_snv_or_ambiguous')
 def test_bad_index(self):self.assertEqual(base(self.b(gt='1/1'),'C','+')[0],'non_snv_or_ambiguous')
 def test_source_mismatch(self):self.assertEqual(base(self.b(source_ref_match=False),'C','+')[0],'ref_mismatch')
 def test_target_mismatch(self):self.assertEqual(base(self.c,'T','+')[0],'ref_mismatch')
 def test_reverse_complement(self):self.assertEqual(base(self.b(ref='G'),'C','-')[1],['C','C'])
 def test_intact(self):self.assertEqual(pair(self.c,self.g,'C','G','+'),'intact')
 def test_heterozygote(self):self.assertEqual(pair(self.b(alt='T',gt='0/1'),self.g,'C','G','+'),'nonintact')
 def test_vindija_nonintact(self):self.assertEqual(decide('nonintact','intact','intact'),'vindija_not_intact')
 def test_disagree(self):self.assertEqual(decide('intact','intact','nonintact'),'third_neanderthal_nonintact')
 def test_uncalled_third(self):self.assertEqual(decide('intact','intact','no_record'),'HCA')
 def test_no_second(self):self.assertEqual(decide('intact','nonintact','nonintact'),'no_second_neanderthal_intact')
 def test_ordered_second_failures(self):self.assertEqual(decide('intact','no_record','outside_mask'),'outside_mask')
 def test_mask_precedes_missing(self):self.assertEqual(base(self.b(mask=False,record=False),'C','+')[0],'outside_mask')
if __name__=='__main__':unittest.main()
