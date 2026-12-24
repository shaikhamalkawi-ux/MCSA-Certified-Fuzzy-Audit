import copy, unittest, math
from fractions import Fraction as F
from mcsa import Model, compatibility_margin, check_feasibility, audit_sign, verify_certificate

class ContractTests(unittest.TestCase):
    def setUp(self):
        self.m=Model([[1],[1]],[[1]],[.125],[4.25,-3.75],[.125],1.)
    def test_new_protection(self):
        c=audit_sign(self.m,.25,.01,0)
        f=check_feasibility(self.m,.25,.01,.0625)
        d=audit_sign(self.m,.25,.01,0,.0625,feasibility=f)
        self.assertEqual((c['status'],f['status'],d['status']),('REVERSIBLE','NONEMPTY','PROTECTED'))
        self.assertTrue(verify_certificate(self.m,c['certificate']))
        self.assertTrue(verify_certificate(self.m,d['certificate']))
        self.assertLessEqual(c['upper'],-.124999)
        self.assertGreaterEqual(d['lower'],.0624999)
    def test_exact_boundary(self):
        m=Model([[1]],[[1]],[.125],[.25],[.25],1.)
        f=check_feasibility(m,0.,.01,.125)
        self.assertEqual(f['status'],'NONEMPTY');self.assertEqual(f['margin_lower_exact'],'0')
        self.assertEqual(f['margin_upper_exact'],'0')
    def test_empty_and_zero_nominal(self):
        m=Model([[1]],[[1]],[1.],[2.],[1.25],1.)
        f=check_feasibility(m,.01,.01,.1)
        self.assertEqual(f['status'],'EMPTY')
        self.assertEqual(audit_sign(m,.01,.01,0,.1,feasibility=f)['status'],'WITHHELD')
        z=Model([[1]],[[1]],[0.],[0.],[1.],1.)
        zf=check_feasibility(z,.5,.01,.9)
        self.assertEqual(zf['tau_star_lower'],1.);self.assertEqual(zf['status'],'EMPTY')
        self.assertEqual(audit_sign(z,.5,.01,0)['status'],'UNRESOLVED')
    def test_objective_active(self):
        m=Model([[1]],[[1],[1]],[1.],[1.001],[.985,.991],.001)
        f=compatibility_margin(m,.01,.01,.01)
        expected=.015-math.sqrt(.00001)
        self.assertLessEqual(f['tau_star_lower'],expected+1e-13)
        self.assertGreaterEqual(f['tau_star_upper'],expected-1e-13)
        self.assertEqual(f['status'],'EMPTY')
        self.assertLess(f['tau_star_upper']-f['tau_star_lower'],1e-6)
    def test_conflicting_rows(self):
        m=Model([[1]],[[1],[1]],[1.],[1.001],[.9895,1.0105],.001)
        f=compatibility_margin(m,.01,.01,.01)
        self.assertEqual(f['status'],'EMPTY')
        self.assertAlmostEqual(f['tau_star_lower'],.0105,places=9)
    def test_mutation_bound(self):
        r=check_feasibility(self.m,.25,.01,.0625)['threshold_certificate']
        altered=copy.deepcopy(r);altered['lower_exact']='1'
        self.assertFalse(verify_certificate(self.m,altered))
    def test_mutation_witness(self):
        r=check_feasibility(self.m,.25,.01,.0625)['threshold_certificate']
        altered=copy.deepcopy(r);altered['delta']=[10.]
        self.assertFalse(verify_certificate(self.m,altered))
    def test_mutation_multiplier(self):
        r=check_feasibility(self.m,.25,.01,.0625)['threshold_certificate']
        altered=copy.deepcopy(r);altered['dual']['mu']=[[0,'-1']]
        self.assertFalse(verify_certificate(self.m,altered))
    def test_model_binding(self):
        r=check_feasibility(self.m,.25,.01,.0625)['threshold_certificate']
        m=Model([[1],[1]],[[1]],[.125],[4.25,-3.75],[.25],1.)
        self.assertFalse(verify_certificate(m,r))
    def test_caller_cannot_override_gate(self):
        m=Model([[1]],[[1]],[1.],[2.],[1.25],1.)
        f=check_feasibility(m,.01,.01,.1);f['status']='NONEMPTY'
        self.assertEqual(audit_sign(m,.01,.01,0,.1,feasibility=f)['status'],'WITHHELD')
    def test_invalid_input(self):
        with self.assertRaises(ValueError):Model([[1]],[[1]],[1],[2],[1],0.)

if __name__=='__main__':unittest.main()
