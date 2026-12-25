"""C10 exploratory exact individual feasibility coverage for four frozen subset-EMPTY gates.
If every row is feasible independently but a full-set certificate is EMPTY, joint-only
incompatibility follows. Proposals are not evidence unless checked exactly.
"""
from pathlib import Path
import sys,json,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'external_c09'))
import model_sensitivity as m9
import numpy as np
from fractions import Fraction as F
from mcsa import Model,compatibility_margin,verify_certificate
from mcsa.core import _Exact,_dyad,_add,_mul,_fvec
from bounds import subset
from interval_masks import interval_masks

CASES={'F16_SpecialOddMSine2':[('0.05','full')],'ARTS_0.1Hz':[(e,'calibrated') for e in ('0.01','0.05','0.10')]}
def setup(z,e,t):
    # Exact r only for nonnominal rows; nominal rows are covered by delta=0.
    ids=np.flatnonzero(interval_masks(z,[t])[0])
    q=_dyad(z['Q'][ids]);r=_fvec(_add(_mul(q,_dyad(z['b'])),_dyad(z['a'][ids]),True)) if len(ids) else []
    need=[abs(x)-t for x in r];assert all(x>0 for x in need)
    assert all(x<=e for x in need), 'individual scalar exclusions would contradict known C09 branch'
    dummy=Model(z['P'],np.zeros((1,len(z['b']))),z['b'],z['y'],np.zeros(1),.001)
    base=_Exact(dummy,e,F('.01'))
    return ids,q,r,need,base
def cover(d,q,r,need,base):
    assert base.accept(d), 'direction must satisfy exact C0'
    ch=_fvec(_mul(q,_dyad(d))) if len(r) else []
    return np.array([(x<=-n if y>0 else x>=n) for x,y,n in zip(ch,r,need)],bool)
def run(z,b,eps,scope,saved=None):
    e=F(eps);t=F(z['tau'] if scope=='full' else z['td'])
    old=next(g for g in b['gates'] if F(g['eps'])==e and F(g['eta'])==F('.01'))[scope]
    assert old['state']=='EMPTY' and old['proof']=='subset'
    model=subset(z,np.array(old['where']))
    cert=old['cert'];assert verify_certificate(model,cert) and F(cert['lower_exact'])>t and F(cert['epsilon'])==e
    ids,q,r,need,base=setup(z,e,t)
    seen=np.zeros(len(ids),bool);directions=[];failure=None;unresolved=[]
    if saved is None:
        for _ in range(min(len(ids),2048)):
            left=np.flatnonzero(~seen)
            if not len(left):break
            # exact largest unserved deficit; no case-level threshold selection.
            k=max(left,key=lambda k:need[k]);row=int(ids[k])
            M=subset(z,np.array([row]));s=compatibility_margin(M,eps,'0.01',t);c=s['threshold_certificate'];assert verify_certificate(M,c)
            if s['status']=='EMPTY':
                assert F(c['lower_exact'])>t
                failure={'row':row,'cert':c};break
            if s['status']!='NONEMPTY':
                unresolved.append({'row':row,'cert':c});break
            d=c['delta'];assert _Exact(M,e,F('.01')).accept(d,t)
            flags=cover(d,q,r,need,base);assert flags[k]
            new=int((flags&~seen).sum());seen|=flags
            directions.append({'seed_row':row,'delta':list(d),'newly_covered':new})
    else:
        for rec in saved['directions']:
            d=rec['delta'];row=rec['seed_row'];assert row in ids
            assert _Exact(subset(z,np.array([row])),e,F('.01')).accept(d,t)
            flags=cover(d,q,r,need,base)
            new=int((flags&~seen).sum());assert new==rec['newly_covered'];seen|=flags
            directions.append(rec)
        failure=saved['individual_empty'];unresolved=saved['unresolved_proposals']
        if failure:
            M=subset(z,np.array([failure['row']]));c=failure['cert']
            assert verify_certificate(M,c) and F(c['lower_exact'])>t
        for u in unresolved:
            assert verify_certificate(subset(z,np.array([u['row']])),u['cert'])
    status='JOINT_ONLY' if seen.all() else ('INDIVIDUAL_EMPTY' if failure else 'UNRESOLVED')
    assert not(status=='JOINT_ONLY' and failure)
    return dict(case=z['name'],eps=eps,eta='.01',scope=scope,tau=float(t),eligible_rows=len(z['a']),nominal_rows=int(len(z['a'])-len(ids)),misses=len(ids),covered_misses=int(seen.sum()),uncovered_misses=int((~seen).sum()),directions=directions,individual_empty=failure,unresolved_proposals=unresolved,subset_size=len(old['where']),subset_cert=cert,status=status)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--arts-registry',type=Path,required=True);p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--verify',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    for name,tests in CASES.items():
        m9.set_design('linear');z=m9.load_case(name,a.root,a.arts_registry)
        b=json.loads((a.base/(name+'__linear.json')).read_text())
        # Match the *entire* represented record and training fingerprint, not a selected subset.
        import sensitivity_c10 as s10
        s10.baseline(z,b)
        for eps,scope in tests:
            fn=a.out/(name+'__'+eps+'__'+scope+'.json')
            saved=json.loads(fn.read_text()) if a.verify else None
            doc=run(z,b,eps,scope,saved)
            if saved is not None:assert doc==saved
            else:fn.write_text(json.dumps(doc,allow_nan=False,indent=2))
            print('REPLAY' if a.verify else 'RESULT',name,eps,scope,doc['status'],doc['eligible_rows'],doc['misses'],doc['covered_misses'],len(doc['directions']),flush=True)
