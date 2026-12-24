"""C05 frozen external grouped study. Original MCSA code; fetch own raw files from cited source."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import argparse,hashlib,json,re,time
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.io import loadmat
from sklearn.ensemble import ExtraTreesRegressor
from mcsa import Model,compatibility_margin,audit_sign,verify_certificate
from mcsa.core import _Exact
from mcsa.row_bound import pairwise_bound,verify_pairwise_bound
EPS=[.01,.05,.10];LAM=.001;ETA=.01
FEATURES=['log_k','travel','log_v']
def sha_blob(b):return hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()
def sample(root):
    manifest=json.loads((root/'source_manifest.json').read_text());rows=[];records=[]
    for rec in manifest['files']:
        p=root/rec['name'];b=p.read_bytes();assert len(b)==rec['size'] and sha_blob(b)==rec['sha']
        k,v=map(int,re.fullmatch(r'k(\d+)Nm_v(\d+)\.mat',p.name).groups());a=loadmat(p)
        t=a['t'].ravel();f=a['Fnorm'].ravel()
        assert len(t)==len(f) and np.isfinite(t).all() and np.isfinite(f).all() and np.all(np.diff(t)>0)
        ids=np.linspace(0,len(t)-1,128,dtype=int);assert len(set(ids))==128
        for i in ids:rows.append(dict(k=k,v=v,rec=p.stem,index=int(i),t=float(t[i]),log_k=np.log(k),log_v=np.log(v),travel=(t[i]-t[0])*v/1000,force=f[i]))
        records.append(dict(file=p.name,k=k,v=v,sha=rec['sha'],native=len(t),eligible=len(t),sampled=len(ids),t0=t.min(),t1=t.max(),dt_median=np.median(np.diff(t))))
    return pd.DataFrame(rows),records
def scaling(tr):
    x=tr[FEATURES].to_numpy();y=tr.force.to_numpy();s=(x.mean(0),x.std(0),y.mean(),y.std())
    assert np.min(s[1])>0 and s[3]>0;return s
def transform(df,s):
    mu,sd,m,ySD=s;x=(df[FEATURES].to_numpy()-mu)/sd
    w=np.exp(-.5*(x[:,2,None]-np.array([-1,0,1]))**2);w/=w.sum(1)[:,None]
    X=np.column_stack([np.ones(len(x)),x]);return (w[:,:,None]*X[:,None,:]).reshape(len(x),12),(df.force.to_numpy()-m)/ySD,x
def ridge(P,y):return np.linalg.solve(P.T@P/len(P)+LAM*np.eye(P.shape[1]),P.T@y/len(P))
def rmse(y,z):return float(np.sqrt(np.mean((y-z)**2)))
def job(arg):
    df,k,v,out=arg;tr=df[df.k!=k];ad=df[(df.k==k)&(df.v==v)];te=df[(df.k==k)&(df.v!=v)]
    assert [len(tr),len(ad),len(te)]==[768,128,256]
    assert not(set(tr.rec)&set(ad.rec) or set(tr.rec)&set(te.rec) or set(ad.rec)&set(te.rec))
    s=scaling(tr);P,y,x=transform(tr,s);Q,a,_=transform(ad,s);T,yt,xt=transform(te,s);b=ridge(P,y)
    cal=[]
    for g in sorted(tr.rec.unique()):
        ti=tr[tr.rec!=g];val=tr[tr.rec==g];si=scaling(ti);Pi,yi,_=transform(ti,si);Qi,_,_=transform(val,si)
        cal.append(float(np.max(np.abs((Qi@ridge(Pi,yi)*si[3]+si[2]-val.force.to_numpy())/s[3]))))
    tau=max(cal);tf=F(float(tau));m=Model(P,Q,b,y,a,LAM)
    label=f'k{k}_v{v}';np.savez_compressed(out/f'model_{label}.npz',P=P,Q=Q,beta=b,y=y,a=a,lam=LAM,T=T,yt=yt,tau=tau,train_ids=tr.index.to_numpy(),audit_ids=ad.index.to_numpy(),test_ids=te.index.to_numpy())
    lx=np.column_stack([np.ones(len(x)),x]);lt=np.column_stack([np.ones(len(xt)),xt]);et=ExtraTreesRegressor(n_estimators=200,min_samples_leaf=3,max_features=1.,random_state=20261224,n_jobs=1).fit(x,y)
    metrics=dict(k=k,v=v,train=768,audit=128,test=256,train_sd=float(s[3]),tau=tau,tsk=rmse(yt,T@b),mean=rmse(yt,np.zeros(len(yt))),ridge=rmse(yt,lt@ridge(lx,y)),extra_trees=rmse(yt,et.predict(xt)),calibration=cal)
    gates=[];signs=[];count=0
    for eps in EPS:
        e=_Exact(m,eps,ETA);f=compatibility_margin(m,eps,ETA,tf);c=f['threshold_certificate'];assert verify_certificate(m,c);count+=1
        pair=pairwise_bound(m,eps,ETA);pc=pair['certificate'];assert verify_pairwise_bound(m,pc);count+=1
        assert F(pc['lower_exact'])<=F(c['upper_exact'])
        row={k0:v0 for k0,v0 in f.items() if k0!='threshold_certificate'}
        row.update(k=k,v=v,eps=eps,R=float(e.R),tau=tau,nominal_misses=sum(abs(q)>tf for q in e.rf),scalar_misses=sum(abs(q)>tf+e.eps for q in e.rf),scalar_floor=pair['floor'],pair_lower=pair['lower'],pair_improved=F(pc['lower_exact'])>F(pc['floor_exact']),pair_empty=F(pc['lower_exact'])>tf,threshold_gap=f['tau_star_upper']-f['tau_star_lower'])
        gates.append(dict(row=row,certificate=c,pair_certificate=pc))
        if eps!=.05:continue
        for j in [1,2,3,5,6,7,9,10,11]:
            p=audit_sign(m,eps,ETA,j); d=audit_sign(m,eps,ETA,j,tf,feasibility=f)
            for z in [p,d]:
                if z.get('certificate') is not None:assert verify_certificate(m,z['certificate']);count+=1
            signs.append(dict(k=k,v=v,j=j,beta=float(b[j]),prediction=p,joint=d))
    (out/f'cert_{label}.json').write_text(json.dumps(dict(gates=gates,signs=signs,metrics=metrics,certificates_replayed=count),indent=2,allow_nan=False))
    print(label,[g['row']['status'] for g in gates],[(z['prediction']['status'],z['joint']['status']) for z in signs],count,flush=True)
    return gates,signs,metrics,count
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    df,rec=sample(args.inputs);pd.DataFrame(rec).to_csv(args.out/'source_integrity.csv',index=False);df.to_csv(args.out/'sampled_rows.csv',index=False)
    jobs=[(df,int(k),int(v),args.out) for k in sorted(df.k.unique()) for v in sorted(df.v.unique())]
    with ProcessPoolExecutor(max_workers=args.workers) as ex: results=list(ex.map(job,jobs))
    gates=[g['row'] for a,_,_,_ in results for g in a];signs=[dict(k=z['k'],v=z['v'],j=z['j'],beta=z['beta'],prediction=z['prediction']['status'],joint=z['joint']['status']) for _,b,_,_ in results for z in b]
    metrics=[c for _,_,c,_ in results];pd.DataFrame(gates).to_csv(args.out/'external_gates.csv',index=False);pd.DataFrame(signs).to_csv(args.out/'external_signs.csv',index=False);pd.DataFrame(metrics).to_csv(args.out/'external_predictions.csv',index=False)
    print('TOTAL',sum(r['native'] for r in rec),len(df),len(gates),len(signs),'exact replays',sum(x[3] for x in results),flush=True)
if __name__=='__main__':main()
