import sys,unittest,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'external_c09'))
import model_sensitivity
from joint_conflict import setup,cover
from compress_joint import compress
from bounds import subset,F
from mcsa import compatibility_margin,verify_certificate
import numpy as np
class Joint(unittest.TestCase):
    def test_pair(self):
        z=dict(P=np.array([[0.]]),y=np.array([1.]),b=np.array([0.]),Q=np.array([[1.],[1.],[1.]]),a=np.array([.125,-.125,0.]))
        e=F(1,8);t=F(1,32);eta=F(1,100)
        ids,q,r,need,b=setup(z,e,t)
        self.assertEqual(ids.tolist(),[0,1])
        self.assertEqual(cover([.125],q,r,need,b).tolist(),[True,False])
        self.assertEqual(cover([-.125],q,r,need,b).tolist(),[False,True])
        self.assertEqual(cover([0.],q,r,need,b).tolist(),[False,False])
        self.assertEqual(cover([.09375],q,r,need,b).tolist(),[True,False])
        m=subset(z,np.arange(3));j=compatibility_margin(m,e,eta,t)
        self.assertEqual(j['status'],'EMPTY');self.assertTrue(verify_certificate(m,j['threshold_certificate']))
        s=compress(z,np.arange(3),j['threshold_certificate'],t)
        self.assertTrue(s['strict_empty']);self.assertEqual(s['support_size'],2)
        bad=copy.deepcopy(s['certificate']);bad['lower_exact']='0'
        self.assertFalse(verify_certificate(subset(z,np.array(s['support_rows'])),bad))
    def test_contraction(self):
        # The direction can exceed the row's epsilon, because exact scaling toward zero
        # gives a row-specific witness; the base train cap is still verified.
        z=dict(P=np.array([[0.]]),y=np.array([1.]),b=np.array([0.]),Q=np.array([[1.]]),a=np.array([.125]))
        ids,q,r,need,b=setup(z,F(1,8),F(1,32))
        self.assertTrue(cover([.25],q,r,need,b)[0])
        self.assertFalse(cover([-.25],q,r,need,b)[0])
if __name__=='__main__':unittest.main(verbosity=2)
