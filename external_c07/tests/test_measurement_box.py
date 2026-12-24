import unittest
from fractions import Fraction as F
from mcsa.measurement_box import box_decision
class TestMeasurementBox(unittest.TestCase):
    def test_cases(self):
        cases=[('0.1','0.1','0.2','0.1','ROBUST_COMMON'),('0.31','0.32','0.2','0.1','UNIVERSALLY_EMPTY'),('0.2','0.2','0.2','0.1','POSSIBLE_NO_COMMON'),('0.1','0.1','0.04','0.1','POSSIBLE_NO_COMMON'),('0.09','0.11','0.2','0.1','UNRESOLVED'),('0','0','0','0','ROBUST_COMMON'),('0.3','0.3','0.2','0.1','POSSIBLE_NO_COMMON')]
        for l,u,t,h,e in cases:self.assertEqual(box_decision(l,u,t,h)['status'],e)
    def test_quantifier_identity(self):
        # exact box with two residual components; corners attain max, clip attains min
        for a in range(-3,4):
            for b in range(-3,4):
                r=[F(a,4),F(b,4)];h=F(1,4);R=max(map(abs,r))
                corners=[max(abs(r[0]-x),abs(r[1]-y)) for x in (-h,h) for y in (-h,h)]
                self.assertEqual(max(corners),R+h)
                u=[max(-h,min(h,x)) for x in r]
                self.assertEqual(max(abs(x-y) for x,y in zip(r,u)),max(0,R-h))
    def test_invalid(self):
        for args in [('2','1','1','1'),('0','1','1','-1')]:
            with self.assertRaises(ValueError):box_decision(*args)
if __name__=='__main__':unittest.main()
