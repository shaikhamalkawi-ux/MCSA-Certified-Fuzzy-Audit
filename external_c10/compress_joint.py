"""Compress a threshold dual support without optimizing: exact sparse multiplier remapping."""
import sys,json,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'external_c09'))
import model_sensitivity as m9
from mcsa import verify_certificate
from mcsa.core import _Exact,_cert
from bounds import subset,F
import numpy as np

def compress(z,where,c,t):
    where=np.array(where);n=len(z['P']);m=len(where)
    assert len(set(where))==m and verify_certificate(subset(z,where),c)
    # Constraint order: P, -P, Q, -Q, Q (positive residual), -Q (negative residual).
    used=sorted(set((int(i)-2*n)%m for i,w in c['dual']['mu'] if i>=2*n and F(w)>0))
    assert used
    newwhere=where[used];k=len(used);mapping={j:i for i,j in enumerate(used)}
    mu=[]
    for i,w in c['dual']['mu']:
        if F(w)==0:continue
        if i<2*n:j=i
        else:
            block,loc=divmod(i-2*n,m);assert block in range(4)
            j=2*n+block*k+mapping[loc]
        mu.append([j,w])
    dual={**c['dual'],'mu':mu}
    model=subset(z,newwhere);ex=_Exact(model,F(c['epsilon']),F(c['eta']))
    lo,up=_cert(ex,'threshold',None,None,np.array(c['delta']),dual)
    new={**c,'model_sha256':model.fingerprint(),'dual':dual,'lower_exact':str(lo),'upper_exact':str(up)}
    assert verify_certificate(model,new)
    return dict(support_rows=newwhere.tolist(),support_size=k,certificate=new,strict_empty=lo>t,margin=float(lo-t))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--arts-registry',type=Path,required=True);p.add_argument('--base',type=Path,required=True);p.add_argument('--joint',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--verify',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    from sensitivity_c10 import baseline
    for name in ('F16_SpecialOddMSine2','ARTS_0.1Hz'):
        m9.set_design('linear');z=m9.load_case(name,a.root,a.arts_registry);b=json.loads((a.base/(name+'__linear.json')).read_text());baseline(z,b)
        for pth in sorted(a.joint.glob(name+'__*.json')):
            j=json.loads(pth.read_text())
            old=next(g for g in b['gates'] if F(g['eps'])==F(j['eps']) and F(g['eta'])==F(j['eta']))[j['scope']]
            assert j['subset_cert']==old['cert']
            t=F(j['tau']);r=compress(z,old['where'],old['cert'],t)
            r.update(case=name,eps=j['eps'],scope=j['scope'],tau=j['tau'],cardinality_minimal=bool(j['status']=='JOINT_ONLY' and r['strict_empty'] and r['support_size']==2))
            target=a.out/pth.name
            if a.verify:assert json.loads(target.read_text())==r
            else:target.write_text(json.dumps(r,indent=2))
            print('REPLAY' if a.verify else 'COMPRESSED',name,j['eps'],r['support_size'],r['strict_empty'],r['margin'],r['cardinality_minimal'],flush=True)
