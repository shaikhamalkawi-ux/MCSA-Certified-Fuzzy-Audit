"""C06 frozen study. Original code: no source arrays distributed publicly."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import argparse,hashlib,json,zipfile
from pathlib import Path
from io import BytesIO
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.io import loadmat
from sklearn.ensemble import ExtraTreesRegressor
from mcsa import Model,compatibility_margin,audit_sign,verify_certificate
from mcsa.core import _Exact
from mcsa.measurement_box import box_decision
LAM=.001; ETA=.01; EPS=[.01,.05,.10]; H=['.01','.05','.10']
HASHES={'airfoil_original.xlsx':'83f628a348ab1a5d420a24cfa57ddf13499e63bbe0af43874a06700f40e2a8c6','EMPS.zip':'f0e575c2aba2cb1e236516eefb17674b7e1e4a28de6bfcdc5b5ad68193ef9f59'}
def sample(root):
    for name,sha in HASHES.items():assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha
    df=pd.read_excel(root/'airfoil_original.xlsx',sheet_name='Data_4Inputs_1Output')
    a=df.to_numpy(float);assert a.shape==(1503,5);ok=np.isfinite(a).all(1)&(a[:,0]>0)&(a[:,2]>0)
    nat=[];air=[];emp=[]
    for c in sorted(set(a[ok,2])):
        ix=np.where(ok&(a[:,2]==c))[0];sel=ix[np.linspace(0,len(ix)-1,min(128,len(ix)),dtype=int)]
        nat.append({'dataset':'NASA','group':str(c),'native':len(ix),'eligible':len(ix),'sampled':len(sel)})
        for i in sel:
            f,angle,chord,v,y=a[i];air.append(dict(group=str(c),row=int(i),x0=angle,x1=chord,x2=np.log(f),x3=v,y=y,ref=np.nan))
    with zipfile.ZipFile(root/'EMPS.zip') as z:
        for file,k,nblock,nrow in [('DATA_EMPS.mat','train',6,64),('DATA_EMPS_PULSES.mat','validation',2,128)]:
            d=loadmat(BytesIO(z.read(file)));t,qg,qm,vir=[d[x].ravel() for x in ['t','qg','qm','vir']]
            assert len(t)==24841 and np.all(np.diff(t)>0)
            vel=np.r_[np.nan,np.diff(qg)/np.diff(t)]
            good=np.isfinite(np.column_stack([t,qg,qm,vir,vel])).all(1)
            ids=np.flatnonzero(good)
            for j,ix in enumerate(np.array_split(ids,nblock)):
                sel=ix[np.linspace(0,len(ix)-1,nrow,dtype=int)]
                group=k+str(j);nat.append({'dataset':'EMPS','group':group,'native':len(ix)+(1 if j==0 else 0),'eligible':len(ix),'sampled':len(sel)})
                for i in sel:emp.append(dict(group=group,row=int(i),x0=qg[i],x1=vel[i],x2=vir[i],y=qm[i],ref=qg[i]))
    return pd.DataFrame(air),pd.DataFrame(emp),pd.DataFrame(nat)
def scale(tr,features):
    a=tr[features].to_numpy();y=tr.y.to_numpy();s=(a.mean(0),a.std(0),y.mean(),y.std())
    assert np.min(s[1])>0 and s[3]>0
    return s
def trans(df,s,features):
    mu,sd,m,ys=s;x=(df[features].to_numpy()-mu)/sd
    w=np.exp(-.5*(x[:,2,None]-np.array([-1,0,1]))**2);w/=w.sum(1)[:,None]
    X=np.column_stack([np.ones(len(x)),x]);return (w[:,:,None]*X[:,None,:]).reshape(len(x),-1),(df.y.to_numpy()-m)/ys,x
def ridge(P,y):return np.linalg.solve(P.T@P/len(P)+LAM*np.eye(P.shape[1]), P.T@y/len(P))
def rmse(y,z):return float(np.sqrt(np.mean((y-z)**2)))
def job(arg):
    dataset,label,tr,ad,te,features,out=arg
    assert not(set(tr.group)&set(ad.group) or set(tr.group)&set(te.group) or set(ad.group)&set(te.group))
    s=scale(tr,features);P,y,x=trans(tr,s,features);Q,a,_=trans(ad,s,features);T,yt,xt=trans(te,s,features);b=ridge(P,y)
    cal=[]
    for g in sorted(tr.group.unique()):
        ti=tr[tr.group!=g];va=tr[tr.group==g];si=scale(ti,features);Pi,yi,_=trans(ti,si,features);Qi,_,_=trans(va,si,features)
        cal.append({'group':g,'max_resid':float(np.max(np.abs((Qi@ridge(Pi,yi)*si[3]+si[2]-va.y.to_numpy())/s[3])))})
    tau=max(z['max_resid'] for z in cal);tf=F(float(tau));m=Model(P,Q,b,y,a,LAM)
    np.savez_compressed(out/f'model_{label}.npz',P=P,Q=Q,beta=b,y=y,a=a,lam=LAM,T=T,yt=yt,tau=tau)
    lx=np.column_stack([np.ones(len(x)),x]);lt=np.column_stack([np.ones(len(xt)),xt])
    et=ExtraTreesRegressor(n_estimators=200,min_samples_leaf=3,max_features=1.,random_state=20261224,n_jobs=1).fit(x,y)
    metrics=dict(dataset=dataset,fold=label,train=len(tr),audit=len(ad),test=len(te),train_groups=sorted(tr.group.unique()),audit_groups=sorted(ad.group.unique()),test_groups=sorted(te.group.unique()),train_sd=float(s[3]),tau=tau,tsk=rmse(yt,T@b),mean=rmse(yt,np.zeros(len(yt))),ridge=rmse(yt,lt@ridge(lx,y)),extra_trees=rmse(yt,et.predict(xt)),ref_nrmse=rmse(yt,(te.ref.to_numpy()-s[2])/s[3]) if dataset=='EMPS' else None,calibration=cal)
    gates=[];signs=[];count=0
    for eps in EPS:
        e=_Exact(m,eps,ETA);f=compatibility_margin(m,eps,ETA,tf);c=f['threshold_certificate'];assert verify_certificate(m,c);count+=1
        row={k:v for k,v in f.items() if k!='threshold_certificate'}
        row.update(dataset=dataset,fold=label,eps=eps,R=float(e.R),tau=tau,coverage=float(sum(abs(q)<=tf for q in e.rf)/m.m))
        box=[box_decision(c['lower_exact'],c['upper_exact'],tf,h) for h in H]
        gates.append({'row':row,'certificate':c,'box':box})
        if eps!=.05:continue
        robust=box[1]['status']=='ROBUST_COMMON'
        # Need the relevant set feasibility certificates for expanded/contracted queries.
        fi=fo=None
        if robust:
            # Same exact threshold certificate establishes both gates; calculate proper feasibility result for each tau.
            fi=compatibility_margin(m,eps,ETA,tf-F('.05'))
            fo=compatibility_margin(m,eps,ETA,tf+F('.05'))
            for ff in (fi,fo): assert ff['status']=='NONEMPTY' and verify_certificate(m,ff['threshold_certificate']);count+=1
            gates[-1]['box_thresholds']=[fi['threshold_certificate'],fo['threshold_certificate']]
        for j in [j for j in range(m.p) if j%(len(features)+1)!=0]:
            p=audit_sign(m,eps,ETA,j);d=audit_sign(m,eps,ETA,j,tf,feasibility=f)
            rec=dict(dataset=dataset,fold=label,j=j,beta=float(b[j]),prediction=p,joint=d,robust_sign='NOT_CERTIFIED')
            if robust:
                # Protection on union suffices; reversal by same common witness suffices.
                o=audit_sign(m,eps,ETA,j,tf+F('.05'),feasibility=fo)
                i=audit_sign(m,eps,ETA,j,tf-F('.05'),feasibility=fi)
                rec.update(outer=o,inner=i,robust_sign='UNIVERSAL_PROTECTION' if o['status']=='PROTECTED' else ('UNIVERSAL_REVERSAL_WITNESS' if i['status']=='REVERSIBLE' else 'NOT_CERTIFIED'))
            for key in ['prediction','joint','outer','inner']:
                z=rec.get(key,{})
                if z.get('certificate') is not None:assert verify_certificate(m,z['certificate']);count+=1
            signs.append(rec)
    (out/f'cert_{label}.json').write_text(json.dumps(dict(gates=gates,signs=signs,metrics=metrics,certificates_replayed=count),indent=2,allow_nan=False))
    print(label, [g['row']['status'] for g in gates], [g['box'][1]['status'] for g in gates],count,flush=True)
    return gates,signs,metrics,count
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    a,e,nat=sample(args.inputs);nat.to_csv(args.out/'source_integrity.csv',index=False);a.to_csv(args.out/'sampled_nasa.csv',index=False);e.to_csv(args.out/'sampled_emps.csv',index=False)
    jobs=[];ag=sorted(a.group.unique(),key=float)
    for j,g in enumerate(ag):
        h=ag[(j+1)%len(ag)];jobs.append(('NASA',f'A{j}',a[~a.group.isin([g,h])],a[a.group==h],a[a.group==g],['x0','x1','x2','x3'],args.out))
    for j in range(2):jobs.append(('EMPS',f'E{j}',e[e.group.str.startswith('train')],e[e.group==f'validation{j}'],e[e.group==f'validation{1-j}'],['x0','x1','x2'],args.out))
    with ProcessPoolExecutor(max_workers=args.workers) as ex:res=list(ex.map(job,jobs))
    gates=[];boxes=[];signs=[];metrics=[]
    for g,s,m,c in res:
        for z in g:
            gates.append(z['row'])
            for v in z['box']:boxes.append({**{k:z['row'][k] for k in ['dataset','fold','eps']},**v})
        for z in s:signs.append({**{k:z[k] for k in ['dataset','fold','j','beta','robust_sign']},**{k:z.get(k,{}).get('status','NOT_TESTED') for k in ['prediction','joint','outer','inner']}})
        metrics.append(m)
    for name,rows in [('gates',gates),('boxes',boxes),('signs',signs),('metrics',metrics)]:pd.DataFrame(rows).to_csv(args.out/f'{name}.csv',index=False)
    print('TOTAL',len(gates),len(boxes),len(signs),'certificates',sum(z[3] for z in res),flush=True)
if __name__=='__main__':main()
