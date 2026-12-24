"""Rebuild nested, grouped validation records from the four original data sources."""
import os
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[name]='1'
from pathlib import Path
import numpy as np, pandas as pd, hashlib, zipfile, re, json
from io import BytesIO
from scipy.io import loadmat
from darus_read import prep_record
ROOT=Path(__file__).resolve().parent
def grid(n,k=128):
    assert n>=k
    return np.linspace(0,n-1,k,dtype=int)
def design(x):
    w=np.exp(-.5*(x[:,2,None]-np.array([-1,0,1]))**2)
    w/=w.sum(1)[:,None]
    return (w[:,:,None]*np.column_stack([np.ones(len(x)),x])[:,None,:]).reshape(len(x),-1)
def fit(rows):
    x=rows[:,:-1]; y=rows[:,-1]
    s=(x.mean(0),x.std(0),float(y.mean()),float(y.std()))
    assert s[1].min()>0 and s[3]>0
    P,y=transform(rows,s)
    b=np.linalg.solve(P.T@P/len(P)+.001*np.eye(P.shape[1]), P.T@y/len(P))
    return P,y,b,s
def transform(rows,s):
    return design((rows[:,:-1]-s[0])/s[1]),(rows[:,-1]-s[2])/s[3]
def stack(xs):return np.vstack(xs)
def tasks(root,family):
    if family=='Silverbox':
        from silver import silver
        yield from silver(root)
        return
    raw={}; group={}; ids={}; jobs=[]
    if family=='NASA':
        folder=root/'transfer';p=folder/'airfoil_original.xlsx'
        if p.exists():
            assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads((ROOT/'transfer_manifest.json').read_text())['NASA']['sha256']
            d=pd.read_excel(p,sheet_name='Data_4Inputs_1Output').to_numpy(float)
        else: d=np.loadtxt(folder/'airfoil_self_noise.dat')[:,[0,1,2,3,5]]
        assert d.shape==(1503,5) and np.isfinite(d).all() and (d[:,[0,2]]>0).all()
        for i,c in enumerate(sorted(set(d[:,2]))):
            z=d[d[:,2]==c]
            raw[str(c)]=np.column_stack([z[:,1],z[:,2],np.log(z[:,0]),z[:,3],z[:,4]])
        keys=list(raw)
        for i in range(6):
            a=keys[(i+1)%6]
            jobs.append(('A'+str(i),[q for q in keys if q not in (keys[i],a)],[a],[keys[i]]))
    if family=='EMPS':
        p=root/'transfer'/'EMPS.zip'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads((ROOT/'transfer_manifest.json').read_text())['EMPS']['sha256']
        with zipfile.ZipFile(p) as z:
            for file,name,blocks in [('DATA_EMPS.mat','train',6),('DATA_EMPS_PULSES.mat','validation',2)]:
                d=loadmat(BytesIO(z.read(file)))
                t,qg,qm,vir=[d[x].ravel() for x in ['t','qg','qm','vir']]
                assert len(t)==24841 and np.all(np.diff(t)>0)
                rows=np.column_stack([qg[1:],np.diff(qg)/np.diff(t),vir[1:],qm[1:]])
                assert np.isfinite(rows).all()
                for i,b in enumerate(np.array_split(rows,blocks)):
                    raw[name+str(i)]=b
                    if name=='train':ids[name+str(i)]=grid(len(b),64)
        for i in range(2):
            jobs.append(('E'+str(i),['train'+str(t) for t in range(6)],['validation'+str(i)],['validation'+str(1-i)]))
    if family=='DaRUS':
        for z in sorted(json.loads((ROOT/'darus_manifest.json').read_text()),key=lambda z:z['filename']):
            key=z['filename']; p=root/'darus'/(key+'.bin')
            d,info=prep_record(p if p.exists() else root/'darus'/key,z)
            group[key]=int(d.group.iloc[0])
            raw[key]=d[['command','position','velocity','force']].to_numpy()
        assert len(raw)==26 and sum(map(len,raw.values()))==286305
        bins=[[k for k in raw if group[k] in sorted(set(group.values()))[j::3]] for j in range(3)]
        for j in range(3): jobs.append(('D'+str(j),bins[j],bins[(j+1)%3],bins[(j+2)%3]))
    if family=='Lyon':
        for z in json.loads((ROOT/'source_manifest.json').read_text())['files']:
            p=root/'lyon'/z['name']; f=p.read_bytes()
            assert len(f)==z['size'] and hashlib.sha1(('blob %d\0'%len(f)).encode()+f).hexdigest()==z['sha']
            k,v=map(int,re.fullmatch(r'k(\d+)Nm_v(\d+)\.mat',p.name).groups())
            d=loadmat(p);t=d['t'].ravel();y=d['Fnorm'].ravel()
            assert np.isfinite(y).all() and np.all(np.diff(t)>0)
            raw[f'k{k}_v{v}']=np.column_stack([np.full(len(t),np.log(k)),(t-t[0])*v/1000,np.full(len(t),np.log(v)),y])
        assert sum(map(len,raw.values()))==2362329
        for name in sorted(raw,key=lambda x:tuple(map(int,re.findall(r'\d+',x)))):
            k=name.split('_')[0]
            jobs.append((name,[t for t in raw if t.split('_')[0]!=k],[name],[t for t in raw if t.split('_')[0]==k and t!=name]))
    assert raw
    for key,arr in raw.items():
        ids.setdefault(key,grid(len(arr)))
        group.setdefault(key,key)
    short={k:raw[k][ids[k]] for k in raw}
    cache={}
    for name,tr,ad,te in jobs:
        assert not(set(group[k] for k in tr)&set(group[k] for k in ad+te)) and not(set(ad)&set(te))
        if tuple(tr) not in cache:
            P,y,b,s=fit(stack([short[k] for k in tr]))
            vals=[]
            for g in sorted(set(group[k] for k in tr)):
                inn=[k for k in tr if group[k]!=g]; val=[k for k in tr if group[k]==g]
                _,_,bi,si=fit(stack([short[k] for k in inn]))
                def err(block):
                    M=design((block[:,:-1]-si[0])/si[1])
                    return float(np.max(np.abs(M@bi*si[3]+si[2]-block[:,-1]))/s[3])
                small=max(err(short[v]) for v in val)
                full=max([small]+[err(block) for v in val for block in np.array_split(raw[v],max(1,len(raw[v])//60000))])
                vals.append((str(g),small,full))
            cache[tuple(tr)]=P,y,b,s,vals
        P,y,b,s,vals=cache[tuple(tr)]
        tau=max(z[1] for z in vals); t_all=max(z[2] for z in vals)
        lens=[len(raw[k]) for k in ad]; ix=np.concatenate([ids[k]+int(offset) for k,offset in zip(ad,np.cumsum([0]+lens[:-1]))])
        Q,a=transform(stack([raw[k] for k in ad]),s)
        old=root/'models'/f'model_{name}.npz'
        error=0.
        if old.exists():
            with np.load(old) as z:
                qa=z['ya'] if 'ya' in z else z['a']
                error=max(float(np.max(np.abs(x-v))) for x,v in [(P,z['P']),(y,z['y']),(b,z['beta']),(Q[ix],z['Q']),(a[ix],qa),(tau,z['tau'])])
                assert error < 1e-8, (name,error)
                P,y,b=z['P'],z['y'],z['beta']
                Q[ix],a[ix]=z['Q'],qa
                tau=float(z['tau'])
        t_all=max(tau,t_all)
        yield dict(name=name,family=family,P=P,y=y,b=b,Q=Q,a=a,ix=ix,lens=lens,tau=tau,td=t_all,validation=vals,training=tr,audit=ad,test=te,sd=s[3],archive=old.exists(),error=error)
if __name__=='__main__':
    import sys
    for fam in ['NASA','EMPS','DaRUS','Lyon']:
        for z in tasks(Path(sys.argv[1]),fam):
            r=np.abs(z['Q']@z['b']-z['a'])
            print(z['name'],len(r),'err',format(z['error'],'.2g'), 'env',round(z['tau'],5),round(z['td'],5),'max',round(max(r),5),'miss',sum(r>z['tau']),'must',[(r>z['tau']+e).sum().item() for e in [.01,.05,.10]],flush=True)

