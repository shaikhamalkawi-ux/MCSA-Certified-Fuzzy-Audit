"""Stress replay, with inactive simulated constraints appended to a real seed.
Requires primary audit reports. Chunked memory. This is not a cold optimization.
"""
from fractions import Fraction as F
from time import perf_counter
import sys, json, csv
from pathlib import Path
import numpy as np
import pandas as pd
from run import basis
from mcsa import Model, verify_effect, verify_certificate
from mcsa.core import _dyad, _max, _add, _mul

def peak(pair):
    return _max((pair[0].ravel(),pair[1]))

def stress(root,family):
    file=root/'audits'/('hydraulic_4_'+family)
    d=json.loads(file.with_suffix('.json').read_text())
    z=np.load(file.with_suffix('.npz'))
    r=d['report']
    raw=pd.read_csv(root/'hydraulic.csv')
    X=((raw[r['features']].to_numpy()-r['input_mean'])/r['input_sd'])[z['train_ids']]
    phi=basis(family,X)
    assert np.array_equal(phi(X),z['P'])
    m=Model(z['P'],z['Q'],z['b'],z['y'],z['a'],.001)
    t=next(c['certificate'] for c in d['certificates'] if c['scope']=='full' and c['kind']=='threshold')
    q=next(c for c in d['certificates'] if c['scope']=='full' and c.get('feature')=='temp_degC')
    assert verify_certificate(m,t)
    assert verify_effect(m,.05,.01,q['phi0'],q['phi1'],q['h'],q['result'],tau=q['tau'])
    assert q['result']['status']=='NEGATIVE'
    ds=[t['delta']]+[q['result'][k]['delta'] for k in ('min_certificate','negmax_certificate')]
    rng=np.random.default_rng(9126)
    n=len(z['a'])
    D=_dyad(np.array(ds).T)
    max_d=F(0);max_r=F(0)
    t0=perf_counter()
    for end in (10000,100000,1000000):
        while n<end:
            k=min(end-n,8192)
            Q=phi(rng.uniform(-.05,.05,(k,X.shape[1])))
            a=Q@z['b']
            Qd=_dyad(Q)
            shifts=_mul(Qd,D)
            max_d=max(max_d,peak(shifts))
            resid,exp=_add(_mul(Qd,_dyad(z['b'])),_dyad(a),True)
            max_r=max(max_r,peak(_add((resid[:,None],exp),shifts)))
            n+=k
        # Lower bounds survive restriction. Each seed witness still attains
        # its upper bound on the expanded data. No new solver call is needed.
        assert max_d<=F(1,20) and max_r<=min(F(t['upper_exact']),F(str(q['tau'])))
        yield dict(family=family,seed=len(z['a']),rows=n,synthetic=n-len(z['a']),
                   elapsed_s=perf_counter()-t0,added_displacement_exact=str(max_d),
                   added_residual_exact=str(max_r),verified_status=q['result']['status'])
if __name__=='__main__':
    root=Path(sys.argv[1])
    with (root/'stream_stress.csv').open('w') as f:
        w=None
        for fam in ['affine','tsk']:
            for rec in stress(root,fam):
                if w is None:
                    w=csv.DictWriter(f,fieldnames=rec);w.writeheader()
                w.writerow(rec);f.flush();print(rec,flush=True)
