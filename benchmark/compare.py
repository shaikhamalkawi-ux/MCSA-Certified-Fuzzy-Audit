"""Matched estimand comparison: train-only admissible effects vs measured-record audit,
and singleton exclusions. All comparisons use represented exact arrays."""
import sys,json,pathlib,time
from fractions import Fraction as F
import numpy as np
from mcsa import Model,audit_effect,verify_effect
from mcsa.core import _Exact
from mcsa.core_sampling import contain
from math import comb
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
for f in sorted(root.glob('*.json')):
    if (out/f.name).exists():continue
    doc=json.loads(f.read_text());r=doc['report'];z=np.load(f.with_suffix('.npz'))
    P,Q,b,y,a=z['P'],z['Q'],z['b'],z['y'],z['a']
    train=Model(P,P,b,y,y,.001);full=Model(P,Q,b,y,a,.001)
    e=_Exact(full,.05,.01);counts=[]
    for t in r['tau']:
        T=F(str(t));k=sum(abs(res)>T+e.eps for res in e.rf);N=len(Q);m=len(z['grid'])
        # detection by uniform random subset containing at least one mandatory row
        p=1-F(comb(N-k,m),comb(N,m)) if m<=N-k else F(1)
        counts.append({'tau':t,'mandatory_singletons':k,'uniform_detection_lower':float(p)})
    compare=[]
    for c in doc['certificates']:
        if c['kind']!='effect' or c['scope']!='full':continue
        res=audit_effect(train,.05,.01,c['phi0'],c['phi1'],c['h'])
        assert verify_effect(train,.05,.01,c['phi0'],c['phi1'],c['h'],res)
        fullres=c['result'];fs=fullres['status'];ts=res['status']
        # If both results are conclusive, nested set cannot contradict protected train-only direction.
        assert not (ts=='POSITIVE' and fs in ('NEGATIVE','REVERSIBLE') or ts=='NEGATIVE' and fs in ('POSITIVE','REVERSIBLE'))
        compare.append({'feature':c['feature'],'training_only':ts,'full':fs,'phi0':c['phi0'],'phi1':c['phi1'],'h':c['h'],'result':res})
    (out/f.name).write_text(json.dumps({'case':f.stem,'singleton_bounds':counts,'comparisons':compare},allow_nan=False))
    print(f.stem,'mandatory', [c['mandatory_singletons'] for c in counts],[(c['training_only'],c['full']) for c in compare],flush=True)
