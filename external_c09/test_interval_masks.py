import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'external_c07'),str(HERE.parent)]
import numpy as np, unittest
from fractions import Fraction as F
from interval_masks import interval_masks,exact_masks
class IntervalTest(unittest.TestCase):
    def test_random_boundary_and_dyadic(self):
        rng=np.random.default_rng(73091)
        for _ in range(120):
            p=int(rng.integers(1,25));n=127
            q=rng.normal(size=(n,p));b=rng.normal(size=p);a=rng.normal(size=n)
            z=dict(Q=q,b=b,a=a)
            r=abs(q@b-a);levels=[F(0),F('.01'),F('.05'),F(float(r[0])),F(float(r[1])),F(float(r[2])),F(2)]
            e=exact_masks(z,levels);v=interval_masks(z,levels)
            self.assertTrue(all(np.array_equal(x,y) for x,y in zip(e,v)))
        z=dict(Q=np.array([[0.,0.],[.5,-.5],[.5,.5],[.5,.5]]),b=np.array([.5,.5]),a=np.array([0.,0.,.25,.25+2**-53]))
        levels=[F(0),F(1,4),F(1,2)]
        self.assertTrue(all(np.array_equal(x,y) for x,y in zip(exact_masks(z,levels),interval_masks(z,levels))))
if __name__=='__main__':unittest.main(verbosity=2)
