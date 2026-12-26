"""Retrospective pad-2 POA sensitivity. Keep both sensors for raw eligibility.
Example: python repo/study/pv_sensitivity.py native results --workers 2
"""
from pathlib import Path
import argparse,json,hashlib
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import pandas as pd
import numpy as np
from run import run,replay,FAMILIES
from solar_quality import SOURCE
FEATURES=['poa_W_m2','ambient_degC','module_degC']
def prepare(raw,root,dest):
    def read(file,columns):
        f=raw/f'9068_{file}_data_20240101_20250430.csv'
        assert hashlib.sha256(f.read_bytes()).hexdigest()==SOURCE[file]
        keys=[str(c) for c in columns]
        x=pd.read_csv(f,usecols=lambda k:k=='measured_on' or k.split('_')[-1] in keys,parse_dates=True,index_col='measured_on')
        x.columns=[int(c.split('_')[-1]) for c in x.columns]
        assert x.index.is_unique and x.index.floor('5min').equals(x.index)
        return x[columns]
    p=[149724,149726];t=[149728,149729,149731];b=149727;ac=[150143,150144]
    s=read('irradiance',p).join(read('environment',[b]+t),how='inner').join(read('ac_power',ac),how='inner')
    s=s.replace([np.inf,-np.inf],np.nan).dropna()
    assert len(s)==135784
    hours=s.index.floor('h')
    ok=s[b].between(-60,65)&s[t].ge(-60).all(axis=1)&s[t].le(120).all(axis=1)&s[p].ge(-50).all(axis=1)&s[p].le(2000).all(axis=1)
    ok &= s[[149724,149728,149729]].ne(0).any(axis=1)&s[[149726,149727,149731]].ne(0).any(axis=1)
    g=s.groupby(hours);v=g.mean()
    good=ok.groupby(hours).all() & g.size().eq(12) & s[t].ne(0).groupby(hours).any().all(axis=1)
    flat=g[p].nunique().eq(1)
    primary=good & v[p].mean(axis=1).ge(100)&~flat.any(axis=1)
    final=good & v[149726].ge(100) & ~flat[149726]
    expected=pd.read_csv(root/'solar.csv',index_col='record',parse_dates=True)
    assert expected.index.equals(v.index[primary])
    v=v[final]
    z=pd.DataFrame({'poa_W_m2':v[149726],'ambient_degC':v[b],'module_degC':v[t].mean(axis=1),
                    'target':v[ac].sum(axis=1),'record':v.index.astype(str),'group':np.minimum(4,(v.index.year-2024)*4+(v.index.month-1)//3)})
    common=z.index.intersection(expected.index)
    for k in FEATURES[1:]+['target','group']:np.testing.assert_allclose(z.loc[common,k],expected.loc[common,k],atol=1e-9,rtol=0)
    new=z.loc[~z.index.isin(common)]
    def dist(a):
        return dict(n=len(a),period=a.groupby('group').size().to_dict(),power_kW=[float(a.target.min()),float(a.target.median()),float(a.target.max())])
    excl=pd.read_csv(root/'pv_flat_hour_detail.csv',index_col='hour',parse_dates=True)
    removed=excl.index[excl.reason.ne('eligible')]
    assert len(removed)==810
    info=dict(all=dist(z),primary=dist(expected),added=dist(new),lost=dist(expected.loc[~expected.index.isin(common)]),
              common=len(common),recovered_constant_pad1=len(removed.intersection(new.index)))
    print(json.dumps(info),flush=True)
    z.to_csv(dest/'pv_pad2.csv',index=False)
    (dest/'population.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
def task(args):
    dest,fold,family,verify=args
    if not verify:run('pv_pad2',dest/'pv_pad2.csv',dest,fold,family,FEATURES)
    return replay(dest/f'pv_pad2_{fold}_{family}.json')
def main():
    p=argparse.ArgumentParser();p.add_argument('raw',type=Path);p.add_argument('results',type=Path)
    p.add_argument('--workers',type=int,default=1);p.add_argument('--verify',action='store_true')
    args=p.parse_args()
    root=args.results;dest=root/'pv_sensitivity';dest.mkdir(exist_ok=True)
    if not args.verify:prepare(args.raw,root,dest)
    jobs=[(dest,f,m,args.verify) for f in [0,1,4] for m in FAMILIES]
    with ProcessPoolExecutor(args.workers) as pool:n=sum(pool.map(task,jobs))
    gates=[];effects=[];fits=[]
    for _,fold,family,_ in jobs:
        old=json.loads((root/'audits'/f'solar_{fold}_{family}.json').read_text())['report']
        new=json.loads((dest/f'pv_pad2_{fold}_{family}.json').read_text())['report']
        base=dict(fold=fold,family=family)
        fits.append(dict(**base,n_before=old['audit_rows'],n_after=new['audit_rows'],rmse_before=old['rmse'],rmse_after=new['rmse'],nrmse_before=old['nrmse'],nrmse_after=new['nrmse']))
        for j,label in enumerate(['95th','max']):
            a,b=(r['states']['full']['gates'][j] for r in [old,new])
            gates.append(dict(**base,envelope=label,before=a,after=b))
        for e,f in zip(old['effects'],new['effects']):
            if e['scope']!='full':continue
            assert e['feature']==f['feature'] and f['scope']=='full'
            effects.append(dict(**base,feature=e['feature'],before=e['status'],after=f['status'],nominal_flip=e['nominal']*f['nominal']<0,
                                certified_flip={e['status'],f['status']}=={'POSITIVE','NEGATIVE'}))
    summary=dict(population=json.loads((dest/'population.json').read_text()),fits=len(jobs),replayed=n)
    for key,data in [('gates',gates),('effects',effects),('fits',fits)]:
        t=pd.DataFrame(data);t.to_csv(dest/(key+'.csv'),index=False)
        if key=='fits':continue
        summary[key]=dict(changed=int((t.before!=t.after).sum()),n=len(t),transitions=dict(Counter(t.before+' -> '+t.after)))
        if key=='effects':summary[key].update(nominal_flips=int(t.nominal_flip.sum()),certified_flips=int(t.certified_flip.sum()))
    (dest/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
if __name__=='__main__':main()
