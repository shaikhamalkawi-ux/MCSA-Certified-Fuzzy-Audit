import unittest,numpy as np
from fractions import Fraction as F
from bounds import subset
from mcsa import compatibility_margin,verify_certificate
from exchange import run
from check_exchange import validate
class AuditExtension(unittest.TestCase):
    def z(self):
        return dict(name='toy',family='synthetic',P=np.ones((2,1)),y=np.array([10.,-8.]),b=np.array([1.]),Q=np.ones((2,1)),a=np.array([.98,1.02]),ix=np.array([0]),lens=[2],tau=.01)
    def test_joint_conflict(self):
        z=self.z()
        for i in [0,1]:
            self.assertEqual(compatibility_margin(subset(z,np.array([i])),'.02','.01',F('.011'))['status'],'NONEMPTY')
        both=compatibility_margin(subset(z,np.arange(2)),'.02','.01',F('.011'))
        self.assertEqual(both['status'],'EMPTY')
        self.assertTrue(verify_certificate(subset(z,np.arange(2)),both['threshold_certificate']))
    def test_exchange(self):
        z=self.z();row=run(z);s=validate(z,row)
        self.assertEqual(row['status'],'EMPTY')
        self.assertGreaterEqual(len(s['rows']),1)
        self.assertLess(row['gap'],.0001)
    def test_wrong_bound_rejected(self):
        z=self.z();row=run(z)
        row['best_upper']='0'
        with self.assertRaises(AssertionError):validate(z,row)
if __name__=='__main__':unittest.main()

