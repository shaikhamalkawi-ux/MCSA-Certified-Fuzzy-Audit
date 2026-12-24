import unittest
from fractions import Fraction as F
from mcsa import Model,compatibility_margin
from mcsa.row_bound import pairwise_bound,verify_pairwise_bound,sqrt_up
class PairTests(unittest.TestCase):
    def test_sqrt(self):
        for a in [F(0),F(2),F(1,9),F(10**20,3)]:
            self.assertGreaterEqual(sqrt_up(a)**2,a)
        self.assertEqual(sqrt_up(F(0)),0)
    def test_conflicting_identical_rows(self):
        m=Model([[1]],[[1],[1]],[1],[1.001],[.9,1.1],.001)
        d=pairwise_bound(m,.15,.01)
        self.assertGreater(d['lower'],.099)
        self.assertEqual(d['floor'],0)
        self.assertTrue(verify_pairwise_bound(m,d['certificate']))
        bad=dict(d['certificate'],lower_exact='1')
        self.assertFalse(verify_pairwise_bound(m,bad))
        f=compatibility_margin(m,.15,.01,.09)
        self.assertEqual(f['status'],'EMPTY')
        self.assertLessEqual(F(d['certificate']['lower_exact']),F(f['threshold_certificate']['upper_exact']))
    def test_no_pair(self):
        m=Model([[1]],[[1]],[1],[1.001],[1],.001)
        self.assertTrue(verify_pairwise_bound(m,pairwise_bound(m,.1,.01)['certificate']))
