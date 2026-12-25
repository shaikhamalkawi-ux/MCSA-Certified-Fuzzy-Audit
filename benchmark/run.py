"""Fit fixed bases; certify grid and complete finite audit records (no solver verdict trusted)."""
import argparse, pathlib, time, json
import numpy as np,pandas as pd
from mcsa import Model, compatibility_margin,audit_effect,verify_effect,verify_certificate
from mcsa.core import _Exact,_solve
from fractions import Fraction as F
from scipy.optimize import linprog
from scipy.spatial.distance import cdist
FAMILIES=['affine','quadratic','hinge_spline','rbf','tsk']
def eq_indices(n,k):return np.unique(np.linspace(0,n-1,min(n,k),dtype=int))
def basis(name,x):
    knots=np.quantile(x,[.25,.5,.75],axis=0)
    ix=eq_indices(len(x),6); centers=x[ix]; dist=cdist(x,centers,'sqeuclidean')
    scale=max(float(np.median(dist)),.1)
    def phi(z):
        z=np.atleast_2d(z); one=np.ones((len(z),1))
        if name=='affine':return np.c_[one,z]
        if name=='quadratic':return np.c_[one,z,z*z]
        if name=='hinge_spline':return np.c_[one,z,*[np.maximum(z-k,0) for k in knots]]
        if name=='rbf':return np.c_[one,z,np.exp(-cdist(z,centers,'sqeuclidean')/scale)]
        if name=='tsk':
            c=centers[[0,2,4]]
            w=np.exp(-cdist(z,c,'sqeuclidean')/scale);w/=w.sum(1,keepdims=True)
            lin=np.c_[one,z];return np.concatenate([lin*w[:,i:i+1] for i in range(3)],axis=1)
        raise ValueError(name)
    return phi
def fit(P,y):return np.linalg.solve(P.T@P/len(P)+.001*np.eye(P.shape[1]),P.T@y/len(y))
def rowset(d,fold):
    groups=sorted(d.group.unique());g={x:i%5 for i,x in enumerate(groups)}
    labels=d.group.map(g)
    # Forward-only addendum. KIT grouping is by stress parameter, not time.
    if fold==4:return labels.isin([0,1,2]),labels.eq(3),labels.eq(4)
    # Hydraulic and solar are ordered blocks; no splitting of blocks.
    return labels.isin([(fold+2)%5,(fold+3)%5,(fold+4)%5]),labels.eq((fold+1)%5),labels.eq(fold)
def run(domain,path,out,fold,family,features):
    d=pd.read_csv(path)
    train,cal,audit=rowset(d,fold)
    x=d[features].to_numpy(float);y=d.target.to_numpy(float)
    ix=np.flatnonzero(train);ix=ix[eq_indices(len(ix),384)];ci=np.flatnonzero(cal);ai=np.flatnonzero(audit)
    # Standardization based on the actual fitting rows, identically across families.
    mu=x[ix].mean(0);sd=x[ix].std(0);sd[sd==0]=1
    ym=y[ix].mean();ys=y[ix].std();assert ys>0
    X=(x-mu)/sd;Y=(y-ym)/ys;zp=X[ix];phi=basis(family,zp);P=phi(zp);b=fit(P,Y[ix])
    base=basis('affine',zp);baseb=fit(base(zp),Y[ix]);res=np.abs(base(X[ci])@baseb-Y[ci])
    taus=[float(np.quantile(res,.95)),float(res.max())]
    Q=phi(X[ai]);a=Y[ai];grid=eq_indices(len(Q),128)
    # one common anchor from fitting rows, same query across all families
    anchor=zp[np.argmin((zp*zp).sum(1))]
    queries=[]
    for j in sorted(set([0,len(features)-1])):
        ep=anchor.copy();ep[j]+=.25
        support=bool((ep>=zp.min(0)).all() and (ep<=zp.max(0)).all() and np.min(np.linalg.norm(zp-ep,axis=1))<=1.)
        queries.append((j,anchor,ep,support))
    allstates={};effects=[];certs=[];t0=time.perf_counter()
    for label,g in [('grid',grid),('full',np.arange(len(Q)))]:
        M=Model(P,Q[g],b,Y[ix],a[g],.001)
        threshold=_solve(_Exact(M,.05,.01),"threshold")
        ver=verify_certificate(M,threshold['certificate']);assert ver
        certs.append({'kind':'threshold','scope':label,'certificate':threshold['certificate']})
        gates=[compatibility_margin(M,.05,.01,t,threshold=threshold) for t in taus]
        allstates[label]={'threshold_lower':threshold['lower'],'threshold_upper':threshold['upper'],'gates':[f['status'] for f in gates]}
        for j,v,w,support in queries:
            q={'scope':label,'feature':features[j],'supported':support,'nominal':float((phi(w)[0]-phi(v)[0])@b/.25)}
            if support:
                effect=audit_effect(M,.05,.01,phi(v)[0],phi(w)[0],.25,tau=taus[-1],feasibility=gates[-1])
                assert verify_effect(M,.05,.01,phi(v)[0],phi(w)[0],.25,effect,tau=taus[-1])
                q.update({k:effect[k] for k in ['status','lower','upper','min_witness_upper','max_witness_lower'] if k in effect})
                certs.append({'kind':'effect','scope':label,'feature':features[j],'phi0':phi(v)[0].tolist(),'phi1':phi(w)[0].tolist(),'h':.25,'tau':taus[-1],'result':effect})
            else:q['status']='OUT_OF_SUPPORT'
            effects.append(q)
    pred=Q@b
    # exact nested verdict check, with unresolved allowed.
    for g,f in zip(allstates['grid']['gates'],allstates['full']['gates']):
        assert not(g=='EMPTY' and f=='NONEMPTY')
    report=dict(domain=domain,fold=fold,family=family,features=features,p=int(P.shape[1]),train_rows=len(ix),train_population=int(train.sum()),calibration_rows=len(ci),audit_rows=len(ai),grid_rows=len(grid),train_groups=sorted(map(int,d.loc[train,'group'].unique())),cal_groups=sorted(map(int,d.loc[cal,'group'].unique())),audit_groups=sorted(map(int,d.loc[audit,'group'].unique())),input_mean=mu.tolist(),input_sd=sd.tolist(),output_mean=float(ym),output_sd=float(ys),tau=taus,rmse=float(np.sqrt(np.mean((pred-a)**2))*ys),mae=float(np.mean(np.abs(pred-a))*ys),nrmse=float(np.sqrt(np.mean((pred-a)**2))),seconds=time.perf_counter()-t0,states=allstates,effects=effects,anchor=anchor.tolist(),solver_free_checks=len(certs))
    prefix=out/f'{domain}_{fold}_{family}'
    np.savez_compressed(str(prefix)+'.npz',P=P,Q=Q,b=b,y=Y[ix],a=a,grid=grid,train_ids=ix,cal_ids=ci,audit_ids=ai)
    pathlib.Path(str(prefix)+'.json').write_text(json.dumps({'report':report,'certificates':certs},allow_nan=False))
    print(domain,fold,family,'rows',len(ai),'NRMSE',round(report['nrmse'],4),'gates',allstates['grid']['gates'],allstates['full']['gates'],'effects',[e['status'] for e in effects],round(report['seconds'],2),flush=True)
def replay(file):
    x=json.loads(file.read_text());z=np.load(file.with_suffix('.npz'));report=x['report']
    for c in x['certificates']:
        g=z['grid'] if c['scope']=='grid' else np.arange(len(z['a']))
        m=Model(z['P'],z['Q'][g],z['b'],z['y'],z['a'][g],.001)
        if c['kind']=='threshold':assert verify_certificate(m,c['certificate'])
        else:assert verify_effect(m,.05,.01,c['phi0'],c['phi1'],c['h'],c['result'],tau=c['tau'])
    return len(x['certificates'])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=pathlib.Path);a.add_argument('out',type=pathlib.Path);a.add_argument('--domain',default='all');a.add_argument('--verify',action='store_true');a.add_argument('--folds',type=int,default=2);a.add_argument('--fold-list',nargs='+',type=int);a.add_argument('--families',nargs='+',default=FAMILIES);ns=a.parse_args();ns.out.mkdir(parents=True,exist_ok=True)
    if ns.verify:
        docs=sorted(ns.out.glob('*.json'));print("Exact replay",len(docs),sum(replay(f) for f in docs),"certificates",flush=True)
    else:
        for domain in ['hydraulic','battery','solar']:
            f=ns.root/(domain+'.csv')
            if not f.exists() or ns.domain not in ('all',domain):continue
            d=pd.read_csv(f);features=[c for c in d if c not in ['target','record','group','check']]
            for fold in (ns.fold_list if ns.fold_list else range(ns.folds)):
                for family in ns.families:
                    run(domain,f,ns.out,fold,family,features)
