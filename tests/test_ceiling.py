import unittest
from fractions import Fraction as F
from mcsa import Model,compatibility_margin
from mcsa.budget_ceiling import prediction_ceiling,verify_ceiling
class CeilingTest(unittest.TestCase):
 def test_saturation(self):
    m=Model([[1]],[[1],[1]],[1],[1.001],[.9,1.1],.001)
    E=prediction_ceiling(m,.01)
    self.assertTrue(verify_ceiling(m,.01,E))
    self.assertFalse(verify_ceiling(m,.01,E/2))
    a=compatibility_margin(m,E,.01,.09)
    b=compatibility_margin(m,E+1,.01,.09)
    self.assertEqual(a['status'],'EMPTY');self.assertEqual(b['status'],'EMPTY')
    self.assertLessEqual(a['tau_star_lower'],b['tau_star_upper'])
    self.assertLessEqual(b['tau_star_lower'],a['tau_star_upper'])
