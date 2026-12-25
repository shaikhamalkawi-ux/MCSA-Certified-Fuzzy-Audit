import unittest,itertools,copy
from fractions import Fraction as F
import numpy as np
from mcsa import Model,audit_effect,verify_effect
from mcsa.core_sampling import *
class TestNew(unittest.TestCase):
    def test_effect(self):
        P=np.array([[1.,0],[1,1],[1,2],[1,3]])
        b=np.array([0.5,2.]); y=P@b
        model=Model(P,P,b,y,y,.001)
        a=[1.,1.];z=[1.,2.]
        r=audit_effect(model,.1,.05,a,z,1.,tau=.1)
        self.assertEqual(r['status'],'POSITIVE')
        self.assertTrue(verify_effect(model,.1,.05,a,z,1.,r,tau=.1))
        self.assertFalse(verify_effect(model,.1,.05,z,a,1.,r,tau=.1))
        t=copy.deepcopy(r);t['max_witness_lower']+=.1
        self.assertFalse(verify_effect(model,.1,.05,a,z,1.,t,tau=.1))
        neg=audit_effect(model,.1,.05,z,a,1.,tau=.1)
        self.assertEqual(neg['status'],'NEGATIVE')
        bad=Model(P,P,b,y,y+10,.001)
        r=audit_effect(bad,.1,.05,a,z,1.,tau=.1)
        self.assertEqual(r['status'],'WITHHELD')
        self.assertTrue(verify_effect(bad,.1,.05,a,z,1.,r,tau=.1))
    def test_coverage_exhaustive(self):
        C=[{0,2},{1,2,3},{4,5}];N=7
        for m in range(N+1):
            ss=list(itertools.combinations(range(N),m))
            truth=F(sum(any(c<=set(s) for c in C) for s in ss),len(ss))
            self.assertEqual(union_coverage(N,m,C),truth)
            l,u=bonferroni_bounds(N,m,C);self.assertTrue(l<=truth<=u)
            if m:
                ss=[set(range(i,i+m)) for i in range(N-m+1)]
                self.assertEqual(contiguous_coverage(N,m,C),F(sum(any(c<=s for c in C) for s in ss),len(ss)))
        for d in range(1,N+1):
            ss=[set(range(i,N,d)) for i in range(d)]
            self.assertEqual(shifted_grid_coverage(N,d,C),F(sum(any(c<=s for c in C) for s in ss),d))
        strata=[0]*3+[1]*4
        ss=[set(a+b) for a in itertools.combinations(range(3),2) for b in itertools.combinations(range(3,7),2)]
        self.assertEqual(union_coverage(N,4,C,strata=strata,draws={0:2,1:2}),F(sum(any(c<=s for c in C) for s in ss),len(ss)))
    def test_packing(self):
        self.assertEqual(packing_lower(3,[{0,1},{1,2},{0,2}],["1/2"]*3),2)
        with self.assertRaises(ValueError):packing_lower(3,[{0,1},{1,2}],[1,1])
if __name__=='__main__':unittest.main()
