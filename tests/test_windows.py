import itertools, unittest, math, copy
from fractions import Fraction as F
import numpy as np
from mcsa import Model, reliability_window, verify_window, inner_window
class Windows(unittest.TestCase):
    def model(self,b=0,a=(1.5,1.),y=1.):
        return Model(np.zeros((1,1)),np.ones((2,1)),np.array([float(b)]),np.array([float(y)]),np.array(a,float),1.)
    def query(self,m):
        args=(m,1,1,[0],[1],1)
        w=reliability_window(*args)
        self.assertTrue(verify_window(*args,w))
        return args,w
    def test_finite(self):
        args,w=self.query(self.model())
        self.assertEqual(inner_window(w,1),(F(1,2),F(3,2)))
        self.assertEqual(inner_window(w,1,.25),(F(3,4),F(5,4)))
        self.assertIsNone(inner_window(w,1,.5))
        self.assertIsNone(inner_window(w,-1))
        for field,value in [('lower_exact','2'),('delta',[.2]),('kind','infinite')]:
            a=copy.deepcopy(w);a['loss']['1'][field]=value
            self.assertFalse(verify_window(*args,a))
        self.assertFalse(verify_window(*args[:-1],-1,w))
    def test_zero_only_and_infinity(self):
        args,w=self.query(self.model(b=1,y=0)) # allowable coefficients [0,1]
        self.assertEqual(w['loss']['1']['kind'],'finite')
        self.assertNotEqual(w['input']['status'],'REVERSIBLE')
        args,w=self.query(self.model(b=2,y=0))
        self.assertEqual(inner_window(w,1)[1],math.inf)
    def test_zero_feasibility(self):
        _,w=self.query(self.model(a=(.5,.5)))
        self.assertEqual(inner_window(w,1),(0,F(1,2)))
    def test_vertex_sharpness(self):
        # Closed form for two observations with common coefficient in [-1,1].
        # Test sup feasibility using vertices and inf loss using projected box points.
        for i,j in itertools.product(range(-4,5),repeat=2):
            a=np.array([i,j])/2
            for u in (.0,.125,.25,.5):
                def dist(x,hi):
                    return max(0,np.max(x)-hi,-1-np.min(x),np.ptp(x)/2)
                vertices=[a+v for v in itertools.product([-u,u],repeat=2)]
                self.assertEqual(max(dist(v,1) for v in vertices),dist(a,1)+u)
                b=min(max(a.mean(),-1),0)
                best=a+np.clip(b-a,-u,u)
                self.assertEqual(dist(best,0),max(0,dist(a,0)-u))
if __name__=='__main__':unittest.main()
