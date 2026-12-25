"""C08 locked Stage A, using C07 exact verifier. Run without -O."""
import os,sys
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[s]='1'
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'external_c07'/'extension'),str(HERE.parent/'external_c07'),str(HERE.parent)]
from data import make
from run import fold,flags
from verify import replay
from window import compare
import numpy as np,pandas as pd,hashlib,json
from scipy.io import loadmat
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import argparse

def a1(root,amplitude):
    name=f'FSM{amplitude}'
    folder=root/'fsm-benchmark-data'/'data'
    def read(split,nr):
        u,y=[np.load(folder/f'{ch}_{amplitude}mV_{split}.npy',allow_pickle=False) for ch in ('u','y')]
        assert u.shape==y.shape==(8192,3,nr,2) and np.isfinite(u).all() and np.isfinite(y).all()
        out=[];names=[]
        for r in range(nr):
            for p in range(2):
                v=np.column_stack([y[:-1,0,r,p],u[:-1,:,r,p],y[1:,0,r,p]])
                out.append(v);names.append(f'{split}_realization{r+1}_period{p+1}')
        return out,names
    tr,tn=read('train',6);ad,an=read('test',3)
    tr=[np.vstack(tr[i:i+2]) for i in range(0,len(tr),2)]
    z=make(name,'FSM',tr,ad,[],[f'train_realization{i+1}' for i in range(6)],an,[],feature='displacement1 next from lag displacement1 and 3 input voltages')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([((v[:,-1]-v[:,0])/z['sd'])**2 for v in ad]))))
    return z

def nano(root):
    folder=root/'nanodrone-sysid-benchmark'/'data'
    sets=[]
    for split,n in [('train',12),('test',3)]:
        groups=[];names=[]
        for p in sorted((folder/split).glob('*.csv')):
            d=pd.read_csv(p)
            assert np.isfinite(d.to_numpy()).all() and (np.diff(d.t)>0).all()
            pointer=Path(str(p)+'.lfs-pointer').read_text()
            assert f'oid sha256:{hashlib.sha256(p.read_bytes()).hexdigest()}' in pointer
            assert f'size {p.stat().st_size}' in pointer
            a=d[['vz','vx','vy']].to_numpy();m=d[[f'm{i}_rads' for i in range(1,5)]].to_numpy()
            groups.append(np.column_stack([a[:-1],(m[:-1]**2).mean(axis=1),np.diff(a[:,0])]))
            names.append(p.stem)
        assert len(groups)==n
        sets.append((groups,names))
    (tr,tn),(ad,an)=sets
    z=make('NanoDrone','NanoDrone',tr,ad,[],tn,an,[],feature='vertical velocity increment; current vz,vx,vy and mean squared rotor speeds')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([(v[:,-1]/z['sd'])**2 for v in ad]))))
    return z

def f16(root,kind,level=None):
    folder=root/'F16GVT_Files'/'BenchmarkData'
    def record(l,validation):
        p=folder/f'F16Data_{kind}_Level{l}{"_Validation" if validation else ""}.mat'
        d=loadmat(p)
        assert float(d['Fs'].item())==400
        force=d['Force'];voltage=d['Voltage'];acc=d['Acceleration'][2]
        if acc.ndim==1:acc=acc[None,:]
        assert acc.shape==force.shape==voltage.shape and np.isfinite(np.stack((acc,force,voltage))).all()
        rr=[];names=[]
        for i in range(len(acc)):
            n=acc.shape[1]
            segments=[(0,n)]
            if kind=='FullMSine':
                assert n==9*8192;segments=[(j*8192,(j+1)*8192) for j in range(1,9)]
            if kind=='SpecialOddMSine':
                assert n==3*16384;segments=[(j*16384,(j+1)*16384) for j in range(1,3)]
            for j,(a,b) in enumerate(segments):
                y=acc[i,a:b];u=force[i,a:b];v=voltage[i,a:b]
                rr.append(np.column_stack([y[1:-1],y[:-2],u[1:-1],v[1:-1],y[2:]]))
                names.append(f'{p.stem}_r{i+1}_segment{j+1}')
        return rr,names
    tr=[];tn=[];ad=[];an=[]
    if kind=='SpecialOddMSine':
        a,aa=record(level,False)
        assert len(a)==18
        tr=[np.vstack(a[i:i+2]) for i in range(0,len(a),2)]
        tn=[f'{kind}_level{level}_train_r{i+1}' for i in range(9)]
        ad,an=record(level,True)
    else:
        for l in [1,3,5,7]:
            a,aa=record(l,False);tr.append(np.vstack(a));tn.append(f'{kind}_level{l}_train')
        for l in [2,4,6]:
            a,aa=record(l,True);ad+=a;an+=aa
    z=make('F16_'+kind+(str(level) if level else ''),'F16',tr,ad,[],tn,an,[],feature='payload acceleration next; two lag accelerations, current measured force/voltage')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([((v[:,-1]-v[:,0])/z['sd'])**2 for v in ad]))))
    return z

def run_job(job,root,out):
    print('START',job,flush=True)
    z=(a1(root,int(job[3:])) if job.startswith('FSM') else nano(root) if job=='NanoDrone' else f16(root,job.split(':')[0],int(job.split(':')[1]) if ':' in job else None))
    print('FROZEN',z['name'],len(z['a']),z['scores'],z['tau'],z['td'],flush=True)
    m=flags(z);doc=fold(z,m);doc=json.loads(json.dumps(doc,allow_nan=False))
    c=Counter();replay(z,doc,m,c)
    doc['verification']=dict(c)
    doc['temporal_sampling']=compare(z,m,doc)
    (out/(z['name']+'.json')).write_text(json.dumps(doc,indent=2,allow_nan=False))
    print('PASS',z['name'],dict(c),flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=3);p.add_argument('--jobs',nargs='+',default=['FSM100','FSM200','FSM300','NanoDrone','FullMSine','SineSw','SpecialOddMSine:1','SpecialOddMSine:2','SpecialOddMSine:3'])
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:list(ex.map(partial(run_job,root=a.root,out=a.out),a.jobs))
