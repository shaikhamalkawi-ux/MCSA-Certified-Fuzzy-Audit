import unittest
from mcsa.decision import decision
class TestDecision(unittest.TestCase):
 def test_all(self):
  for effect in ('POSITIVE','NEGATIVE','REVERSIBLE','OUT_OF_SUPPORT','UNRESOLVED','WITHHELD'):
   self.assertEqual(decision('EMPTY',effect)['action'],'WITHHOLD_REVIEW')
   self.assertEqual(decision('UNRESOLVED',effect)['action'],'ABSTAIN_NUMERICAL')
  self.assertEqual(decision('NONEMPTY','POSITIVE')['action'],'REPORT_CONDITIONAL')
  self.assertEqual(decision('NONEMPTY','NEGATIVE')['action'],'REPORT_CONDITIONAL')
  self.assertEqual(decision('NONEMPTY','REVERSIBLE')['action'],'WITHHOLD_DIRECTION')
  self.assertEqual(decision('NONEMPTY','OUT_OF_SUPPORT')['action'],'ABSTAIN_SUPPORT')
  self.assertIn('SPARSE_MISSED_CONFLICT',decision('EMPTY','POSITIVE',grid_gate='NONEMPTY',mandatory=1)['flags'])
  self.assertIn('SINGLETON_EXCLUSION',decision('EMPTY','POSITIVE',mandatory=1)['flags'])
  self.assertIn('CONFLICT_UNLOCALIZED',decision('EMPTY','POSITIVE')['flags'])
if __name__=='__main__':unittest.main()
