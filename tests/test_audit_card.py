import copy,json,tempfile,unittest
from unittest.mock import patch
from pathlib import Path
import numpy as np
from mcsa import Model
from mcsa.audit_card import make_bundle,verify_bundle,decisions,load_csv,reissue_bundle
class AuditCard(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        m=Model(np.zeros((1,1)),np.ones((2,1)),np.zeros(1),np.ones(1),[1.5,1],1.)
        cls.bundle=make_bundle(m,1,1,[0],[1],1,"1","1/4",feature_names=["x"])
    def test_roundtrip(self):
        b=json.loads(json.dumps(self.bundle))
        self.assertTrue(verify_bundle(b))
        self.assertEqual(b["card"]["decisions"]["robust_sign"],"POSITIVE")
    def test_nominal_boundary(self):
        b=self.bundle["card"]["bounds"]
        self.assertEqual(decisions(b,"1/2")["gate"],"COMPATIBLE")
        self.assertEqual(decisions(b,"1/2")["sign"],"POSITIVE")
        self.assertEqual(decisions(b,"3/2")["sign"],"NO_UNIQUE_STRICT_SIGN")
        self.assertEqual(decisions(b,"1/4")["gate"],"INCOMPATIBLE")
        self.assertEqual(decisions(b,"1","1/2")["robust_sign"],"UNRESOLVED")
    def test_tamper(self):
        for path,v in [(("card","tau"),"2"),(("card","decisions","sign"),"NEGATIVE"),(("card","units"),None),(("card","model_sha256"),"bad"),(("window","loss","1","lower_exact"),"9"),(("model","a"),[9,8]),(("card","phi1"),[2]),(("card","causality"),"PROVEN")]:
            obj=copy.deepcopy(self.bundle);p=obj
            for k in path[:-1]:p=p[k]
            p[path[-1]]=v
            with self.subTest(path=path):self.assertFalse(verify_bundle(obj))
    def test_reissue_without_solver(self):
        with patch("mcsa.audit_card.reliability_window",side_effect=AssertionError("solver called")):
            b=reissue_bundle(self.bundle,"3/2","0")
            self.assertTrue(verify_bundle(b))
        self.assertEqual(b["window"],self.bundle["window"])
        for k in ("query_sha256","proof_sha256","ridge_lambda_exact"):
            self.assertEqual(b["card"][k],self.bundle["card"][k])
        self.assertNotEqual(b["card"]["report_sha256"],self.bundle["card"]["report_sha256"])
        self.assertEqual(b["card"]["decisions"]["sign"],"NO_UNIQUE_STRICT_SIGN")
    def test_legacy_upgrade_and_integrity(self):
        legacy=copy.deepcopy(self.bundle)
        for k in ("ridge_lambda_exact","query_sha256","proof_sha256","report_sha256"):
            del legacy["card"][k]
        legacy["card"]["schema"]="mcsa-audit-card/1.0"
        self.assertTrue(verify_bundle(legacy))
        upgraded=reissue_bundle(legacy,legacy["card"]["tau"],legacy["card"]["xi"])
        self.assertEqual(upgraded,self.bundle)
        for k,v in [("report_sha256","0"*64),("query_sha256","0"*64),("proof_sha256","0"*64),("ridge_lambda_exact","2"),("label","changed"),("fit_rows",True)]:
            altered=copy.deepcopy(upgraded);altered["card"][k]=v
            with self.subTest(k=k):
                self.assertFalse(verify_bundle(altered))
                with self.assertRaises(ValueError):reissue_bundle(altered,1)
    def test_false_sign_guard(self):
        with self.assertRaises(ValueError):decisions(self.bundle["card"]["bounds"],"-1")
    def test_csv_separation(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"x.csv";p.write_text("role,response,x\nfit,1,1\nfit,2,2\naudit,100,1\n")
            m,n=load_csv(p,.5);p.write_text("role,response,x\nfit,1,1\nfit,2,2\naudit,-100,1\n")
            m2,n2=load_csv(p,.5);np.testing.assert_array_equal(m.beta,m2.beta);self.assertEqual(n,n2)
            for row in ("test,1,1","audit,NaN,1","audit,1,","audit,1,1,2"):
                p.write_text("role,response,x\nfit,1,1\n"+row+"\n")
                with self.assertRaises(ValueError):load_csv(p,.5)
if __name__=="__main__":unittest.main()
