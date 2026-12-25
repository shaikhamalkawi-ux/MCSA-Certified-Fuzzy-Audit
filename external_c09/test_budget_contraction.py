"""Exact arithmetic regression for the budget-contraction inequality."""
from fractions import Fraction as F
from random import Random
import unittest
def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))
def add(a,b):return [x+y for x,y in zip(a,b)]
def J(P,y,b,lam):
    return sum((dot(x,b)-v)**2 for x,v in zip(P,y))/len(y)+lam*dot(b,b)
def maxabs(v):return max(map(abs,v))
def ratio(small,big):
    assert 0<=small<=big
    return small/big if big else F(1)
def contract(e1,e2,h1,h2):return min(ratio(e1,e2),ratio(h1,h2))
class BudgetContraction(unittest.TestCase):
    def test_rational_feasible_contraction(self):
        rng=Random(179319)
        q=lambda:F(rng.randint(-30,30),rng.randint(1,17))
        for _ in range(1000):
            p=rng.randint(1,5);P=[[q() for j in range(p)] for i in range(4)];Q=[[q() for j in range(p)] for i in range(6)]
            b=[q() for j in range(p)];d=[q() for j in range(p)];y=[q() for i in P];a=[q() for i in Q];lam=F(1,1000)
            j0=J(P,y,b,lam);assert j0>0
            e2=max(maxabs([dot(x,d) for x in P]),maxabs([dot(x,d) for x in Q]))
            h2=max(F(0),J(P,y,add(b,d),lam)/j0-1)
            e1=e2*F(rng.randrange(11),10);h1=h2*F(rng.randrange(11),10);alpha=contract(e1,e2,h1,h2);dd=[alpha*v for v in d]
            self.assertLessEqual(J(P,y,add(b,dd),lam),(1+h1)*j0)
            self.assertLessEqual(maxabs([dot(x,dd) for x in P]+[dot(x,dd) for x in Q]),e1)
            r=lambda v:maxabs([dot(x,add(b,v))-t for x,t in zip(Q,a)])
            self.assertLessEqual(r(dd),r(d)+(1-alpha)*e2)
    def test_zero_budget_cases(self):
        self.assertEqual(contract(F(0),F(0),F(1),F(2)),F(1,2))
        self.assertEqual(contract(F(0),F(1),F(0),F(0)),0)
        self.assertEqual(contract(F(0),F(0),F(0),F(0)),1)
if __name__=='__main__':unittest.main(verbosity=2)
