"""Replay the published pressure example against the prepared UCI hydraulic data.
Use study/prepare_pressure.py for the standalone download, or pass hydraulic.csv
from the complete benchmark. No optimization or private evidence is needed.
"""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from fractions import Fraction as F
from mcsa import Model,verify_window,inner_window
from mcsa.core import _Exact
from run import fit

def verify(path):
    obj=json.loads(Path(__file__).with_name('pressure_certificate.json').read_text())
    df=pd.read_csv(path)
    assert len(df)==2205 and np.array_equal(df.record,np.arange(len(df)))
    x=df[['pressure_bar','flow_l_min','temp_degC']].values
    y=df.target.values
    ix=np.linspace(0,1322,384,dtype=int)
    X=(x-x[ix].mean(0))/x[ix].std(0)
    Y=(y-y[ix].mean())/y[ix].std()
    A=np.c_[np.ones(len(x)),X]
    b=np.array(obj['beta'])
    assert np.max(np.abs(fit(A[ix],Y[ix])-b))<1e-12
    anchor=ix[np.argmin(np.sum(X[ix]**2,axis=1))]
    v=A[anchor].copy();u=v.copy();u[1]+=.25
    m=Model(A[ix],A[1764:],b,Y[ix],Y[1764:],.001)
    if m.fingerprint()!=obj['window']['threshold']['model_sha256']:
        raise ValueError('Representation differs. Check the source version, numeric stack and feature preparation.')
    w=obj['window']
    assert verify_window(m,.05,.01,v,u,.25,w)
    lo,hi=inner_window(w,1)
    assert lo<hi and inner_window(w,1,.004) is None
    tau=F(obj['wide'])
    cal=abs(A[1323:1764]@b-Y[1323:1764])
    assert abs(float(tau)-max(cal))<1e-12
    e=_Exact(m,.05,.01)
    for k,s in [('min_certificate',-1),('negmax_certificate',1)]:
        delta=w['input'][k]['delta']
        assert e.accept(delta,tau) and s*(F(b[1])+F(delta[1]))>0
    print('PASS: hydraulic pressure at training row',anchor,
          'positive inner interval (approx. endpoints)',float(lo),float(hi),
          'strict reversal at',float(tau))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    verify(Path(sys.argv[1]))
