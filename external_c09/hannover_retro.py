"""Historical Hannover R7-to-native extension. This cohort is NOT independent."""
import os,sys
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[s]='1'
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'external_c08'),str(HERE.parent/'external_c07'),str(HERE.parent)]
import numpy as np,pandas as pd,json,hashlib,gc,argparse,zipfile,io
from scipy.io import loadmat
from prepare import design,grid
from run import fold,flags
from verify import replay
from window import compare
from collections import Counter
COLS=['displacement','normal','rate8','rate32']
def hashit(b):return hashlib.sha256(b).hexdigest()

def read(r5,volumes):
    lock=json.loads((r5/'PROTOCOL_LOCK.json').read_text());p=r5/'source/canonical_inputs.csv'
    assert hashit(p.read_bytes())==lock['source_register_sha256'];reg=pd.read_csv(p);assert sorted(reg.texture)==lock['texture_ids']
    D=pd.read_csv(r5/'results/finite_rows.csv',float_precision='round_trip').set_index('row_id')
    raw={};logs=[]
    for vol,part in reg.groupby('volume'):
        b=(volumes/vol).read_bytes()
        assert len(b)==part.volume_bytes.iloc[0] and hashit(b)==part.volume_sha256.iloc[0]
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            for r in part.itertuples():
                member=r.source_delivery_location.split('::')[1];buf=z.read(member)
                assert len(buf)==r.source_bytes and hashit(buf)==r.source_sha256
                a=loadmat(io.BytesIO(buf));x,n,y,t=[np.asarray(a[c]).ravel() for c in ['Displacement','Force_normal','Force_tang','time']]
                N=len(t);assert len(x)==len(n)==len(y)==N and np.isfinite(t).all() and (np.diff(t)>0).all()
                i=np.arange(32,N);f=np.column_stack([x[i],n[i],(x[i]-x[i-8])/(t[i]-t[i-8]),(x[i]-x[i-32])/(t[i]-t[i-32]),y[i]])
                ok=np.isfinite(f).all(1);v=f[ok];native=i[ok];ix=grid(len(v));old=D[D.texture==r.texture]
                assert np.array_equal(native[ix],old.source_row) and np.array_equal(v[ix],old[COLS+['force']].to_numpy())
                assert np.array_equal(t[native[ix]],old.time)
                raw[int(r.texture)]=v
                logs.append(dict(texture=int(r.texture),native_rows=N,eligible_rows=len(v),grid_rows=128,source_sha256=r.source_sha256,volume=vol,volume_sha256=r.volume_sha256,sample_rows_exact=True))
                print('NATIVE PASS',r.texture,N,len(v),flush=True)
    assert len(raw)==23 and sum(map(len,raw.values()))==13938284 and sum(x['native_rows'] for x in logs)==13939020
    return raw,D,lock,logs

def build_fold(f,raw,D,lock,r5,r7):
    g=lock['folds'][f];tr,ad,te=[g[k] for k in ('train','audit','test')]
    a=np.load(r5/'states'/f'fold{f}.npz',allow_pickle=False);b=np.load(r7/'states'/f'hannover_{f}.npz',allow_pickle=False)
    assert np.array_equal(a['P'],b['P']) and np.array_equal(a['Pt'],b['Q']) and np.array_equal(a['beta'],b['beta'])
    P,y,beta=b['P'],b['y'],b['beta'];mu,sd,ym,ys=a['Xmean'],a['Xstd'],float(a['Ymean']),float(a['Ystd'])
    fit=lambda X,Y:np.linalg.solve(X.T@X/len(Y)+.001*np.eye(X.shape[1]),X.T@Y/len(Y))
    make=lambda v:design((v[:,:-1]-mu)/sd)
    lens=[len(raw[k]) for k in ad]
    ix=np.concatenate([grid(n)+off for n,off in zip(lens,np.cumsum([0]+lens[:-1]))])
    Q=np.empty((sum(lens),len(beta)));Y=np.empty(sum(lens));o=0
    for k in ad:
        v=raw[k]
        for x in range(0,len(v),65536):
            w=v[x:x+65536];sl=slice(o+x,o+x+len(w));Q[sl]=make(w);Y[sl]=(w[:,-1]-ym)/ys
        o+=len(v)
    errors=[float(np.max(abs(Q[ix]-b['Q']))),float(np.max(abs(Y[ix]-b['ya'])))]
    assert max(errors)<1e-10
    # Match the exact historical grid representation; in practice expected equal.
    Q[ix]=b['Q'];Y[ix]=b['ya']
    c=pd.read_csv(r7/'results/nested_group_calibration.csv',float_precision='round_trip')
    c=c[(c.family=='hannover')&(c['fold']==f)]
    dt=D.loc[b['train_ids']];val=[]
    for k in tr:
        t=dt[dt.texture!=k];v=dt[dt.texture==k];im=t[COLS].mean().to_numpy();isd=t[COLS].std(ddof=0).to_numpy();iy=t.force.mean();iys=t.force.std(ddof=0)
        assert min(isd)>0 and iys>0
        p=design((t[COLS].to_numpy()-im)/isd);ib=fit(p,(t.force.to_numpy()-iy)/iys)
        p=design((v[COLS].to_numpy()-im)/isd);small=float(max(abs((p@ib*iys+iy-v.force.to_numpy())/ys)))
        stored=float(c[c.group==k].max_residual.iloc[0]);assert abs(stored-small)<1e-10
        full=stored
        for chunk in np.array_split(raw[k],1+len(raw[k])//65536):
            pred=design((chunk[:,:-1]-im)/isd)@ib*iys+iy
            full=max(full,float(max(abs((pred-chunk[:,-1])/ys))))
        val.append([str(k),stored,full])
    tau=float(b['tau']);assert abs(max(v[1] for v in val)-tau)<1e-10
    td=max(tau,max(v[2] for v in val))
    # Full held-out test errors, same fixed model and archived linear comparator.
    sums=np.zeros(3);nn=0
    for k in te:
        for w in np.array_split(raw[k],1+len(raw[k])//65536):
            x=(w[:,:-1]-mu)/sd;yy=(w[:,-1]-ym)/ys
            for j,pred in enumerate([design(x)@beta,np.column_stack([np.ones(len(w)),x])@a['linear_beta'],np.zeros(len(w))]):
                sums[j]+=float(np.sum((pred-yy)**2))
            nn+=len(w)
    sc=dict(zip(['tsk','linear','mean'],np.sqrt(sums/nn).tolist()));sc.update(test_rows=nn,feature='native tangential force; current displacement, normal force, backwards 8/32 displacement rates')
    return dict(name=f'Hannover_R7_fold{f}',family='Hannover_retrospective',P=P,y=y,b=beta,Q=Q,a=Y,ix=ix,lens=lens,tau=tau,td=td,validation=val,training=tr,audit=ad,test=te,sd=ys,archive=True,error=max(errors),scores=sc)

def main(a):
    raw,D,lock,logs=read(a.r5,a.volumes);a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(logs).to_csv(a.out/'Hannover_source_replay.csv',index=False)
    old=pd.read_csv(a.r7/'results/nonvacuity_gate.csv')
    for f in range(3):
        dest=a.out/f'Hannover_R7_fold{f}.json'
        if dest.exists():continue
        z=build_fold(f,raw,D,lock,a.r5,a.r7);print('FROZEN',z['name'],len(z['a']),z['tau'],z['td'],z['scores'],z['error'],flush=True)
        m=flags(z);doc=json.loads(json.dumps(fold(z,m),allow_nan=False));c=Counter();replay(z,doc,m,c);doc['verification']=dict(c)
        for g in doc['gates']:
            r=old[(old.family=='hannover')&(old['fold']==f)&(np.isclose(old.eps,float(g['eps'])))]
            assert len(r)==1 and r.status.iloc[0]==g['sparse']['state']+'_EXACT'
        doc['temporal_sampling']=compare(z,m,doc);dest.write_text(json.dumps(doc,indent=2,allow_nan=False));print('PASS',z['name'],dict(c),flush=True)
        del z,m,doc;gc.collect()
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser();p.add_argument('--r5',type=Path,required=True);p.add_argument('--r7',type=Path,required=True);p.add_argument('--volumes',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
