"""Run from source checkout with repo, study and benchmark on PYTHONPATH."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from run import basis
from mcsa import Model, reliability_window,verify_window

def candidates(root,r,z):
    domain=r['domain']
    data=pd.read_csv(root/(domain+'.csv'))
    ix=z['train_ids']; records=data.record.to_numpy()[ix]
    X=((data[r['features']].to_numpy(float)-r['input_mean'])/r['input_sd'])[ix]
    phi=basis(r['family'],X)
    assert np.array_equal(phi(X),z['P'])
    i0=np.argmin((X*X).sum(1))
    assert np.array_equal(X[i0],r['anchor'])
    for j in (0,X.shape[1]-1):
        x=X[i0].copy();y=x.copy();y[j]+=.25
        yield dict(feature=r['features'][j],anchor_type='reference',anchor_id=int(ix[i0]),h=.25,supported=True,
                   phi0=phi(x)[0].tolist(),phi1=phi(y)[0].tolist())
    used=[0,3,4] if domain=='battery' else [0,1,2]
    key=int(domain=='hydraulic')
    for label,ids in zip(('low','middle','high'),np.array_split(np.argsort(X[:,key],kind='stable'),3)):
        i=ids[np.argmin(np.sum((X[ids]-np.median(X[ids],axis=0))**2,axis=1))]
        if domain=='battery': mask=records!=records[i]
        if domain=='hydraulic':mask=abs(records-records[i])>10
        if domain=='solar':mask=np.asarray(abs(pd.to_datetime(records)-pd.Timestamp(records[i]))>pd.Timedelta('1D'))
        x=X[i].copy()
        for j in used:
            for h in (.10,.25,.50):
                y=x.copy(); y[j]+=h
                counts=[int(np.sum(mask&(np.sum((X-a)**2,axis=1)<=1.))) for a in (x,y)]
                inside=bool(y[j]<=np.max(X[:,j]))
                yield dict(feature=r['features'][j],anchor_type=label,anchor_id=int(ix[i]),h=h,
                           supported=inside and min(counts)>=3,in_range=inside,neighbours=counts,
                           phi0=phi(x)[0].tolist(),phi1=phi(y)[0].tolist())

def one(f):
    root=f.parent.parent
    out=root/'windows'/f.name
    d=json.loads(f.read_text());r=d['report'];z=np.load(f.with_suffix('.npz'))
    m=Model(z['P'],z['Q'],z['b'],z['y'],z['a'],.001)
    t=next(k['certificate'] for k in d['certificates'] if k['kind']=='threshold' and k['scope']=='full')
    refs=json.loads((root/'inputs'/f.name).read_text())['comparisons']
    if out.exists():
        old=json.loads(out.read_text())
        assert len(old)==29
    else:old=None
    rows=[]
    for n,row in enumerate(candidates(root,r,z)):
        if old:
            assert all(row[k]==old[n][k] for k in row)
        if row['supported']:
            args=(m,.05,.01,row['phi0'],row['phi1'],row['h'])
            res=reliability_window(*args,threshold=t,inputs=refs[n]['result'] if n<2 else None) if not old else dict(threshold=t,input=old[n]['input'],loss=old[n]['loss'])
            assert verify_window(*args,res)
            row.update(input=res['input'],loss=res['loss'])
        rows.append(row)
    if not old:out.write_text(json.dumps(rows,allow_nan=False))
    print(f.stem,sum(int(r['supported']) for r in rows),'verified',flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1]);(root/'windows').mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[2])) as pool:
        list(pool.map(one,sorted((root/'audits').glob('*.json'))))
