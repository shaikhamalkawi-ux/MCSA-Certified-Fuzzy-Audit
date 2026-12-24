"""Regression and independent enumeration tests for paired audit bounds."""
import unittest,itertools,copy
import numpy as np
from fractions import Fraction as F
from bounds import avoid, pavoid, detection95,phase_count,distribution,violation,projected,residual_masks
from portfolio import union_count,clean
class NestedTests(unittest.TestCase):
    def test_probability(self):
        for n in range(1,11):
            for s in range(n+1):
                samples=list(itertools.combinations(range(n),s))
                for k in range(n+1):
                    count=sum(all(i>=k for i in sample) for sample in samples)
                    self.assertEqual(F(count,len(samples)),avoid(n,k,s))
    def test_two_strata(self):
        self.assertEqual(pavoid([5,6],[1,2],2),F(6,10)*F(6,15))
        self.assertEqual(detection95([5,6],[0,0]),None)
        self.assertEqual(detection95([751201],[2]),583227)
    def test_rejection(self):
        for n,k,s in [(1,-1,1),(0,1,0),(6,4,7)]:
            with self.assertRaises(ValueError):avoid(n,k,s)
    def test_rotation(self):
        n=239;rng=np.random.default_rng(42)
        for k in [0,1,2,9,120]:
            mask=np.zeros(n,bool);mask[rng.choice(n,k,replace=False)]=True
            g=np.linspace(0,n-1,128,dtype=int)
            brute=np.array([not mask[(g+j)%n].any() for j in range(n)])
            self.assertEqual(phase_count(mask),brute.sum())
            self.assertTrue(np.array_equal(clean(mask),brute))
    def test_witness_union(self):
        n=9;masks=[np.array([j in bad for j in range(n)]) for bad in [[1,4],[2,4],[1,7],[3,8]]]
        for s in range(1,n):
            samples=list(itertools.combinations(range(n),s))
            hits=sum(any(not m[list(S)].any() for m in masks) for S in samples)
            self.assertEqual(union_count(masks,s),F(hits,len(samples)))
    def test_exact_boundary(self):
        z=dict(Q=np.array([[1.],[2.],[2.]]),b=np.array([.125]),a=np.array([0.,.125,np.nextafter(.125,-np.inf)]))
        self.assertEqual(residual_masks(z,[F(1,8)])[0].tolist(),[False,False,True])
        self.assertEqual(violation(z,[0.],F(0),F(1,8)).tolist(),[False,False,True])
    def test_projection_without_stationarity(self):
        z=dict(P=np.array([[1.]]),y=np.array([1.]),Q=np.array([[1.],[1.],[1.]]),b=np.array([.5]),a=np.array([.5,2.,1.]),ix=np.array([0]))
        flags=projected(z,np.arange(3),[F(1,20)])[0]
        self.assertEqual(flags.tolist(),[False,True,False])
    def test_pointwise_gap(self):
        # Each row separately feasible. No common delta. The sandwich stays open.
        x=np.array([1,1]+[0]*126,bool);bad=np.zeros(128,bool)
        d=distribution(dict(lens=[128]),x,bad,'EMPTY')
        self.assertEqual(d['phase'],['0','1'])
    def test_analytic_case(self):
        n=237;x=np.zeros(n,bool);x[5:7]=True
        d=distribution(dict(lens=[n]),x,x,'EMPTY')
        self.assertEqual(d['curve'][2][1],d['curve'][2][2])
        self.assertEqual(d['phase'],['0','0'])
if __name__=='__main__':unittest.main()

