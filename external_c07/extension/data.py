from prepare import *
from scipy.io import loadmat
def calibration(groups,ids):
    short=[v[ix] for v,ix in zip(groups,ids)]
    P,y,b,s=fit(stack(short));vals=[]
    for i in range(len(groups)):
        _,_,bi,si=fit(stack(short[:i]+short[i+1:]))
        def err(a):
            Q,_=transform(a,si)
            return float(np.max(np.abs(Q@bi*si[3]+si[2]-a[:,-1]))/s[3])
        vals.append((str(i),err(short[i]),err(groups[i])))
    return P,y,b,s,vals
def make(name,family,train,audit,test,train_names,audit_names,test_names,nts=128,feature=''):
    ids=[grid(len(v),nts) for v in train]
    P,y,b,s,vals=calibration(train,ids)
    lens=list(map(len,audit));Q,a=transform(stack(audit),s)
    ix=np.concatenate([grid(n)+int(o) for n,o in zip(lens,np.cumsum([0]+lens[:-1]))])
    t=max(v[1] for v in vals);td=max(t,max(v[2] for v in vals))
    tr=stack([v[ix] for v,ix in zip(train,ids)]);te=stack(test) if test else stack(audit)
    # Comparators on frozen feature set and outer train sample.
    lin=lambda v:np.column_stack([np.ones(len(v)),(v[:,:-1]-s[0])/s[1]])
    L=lin(tr);R=lin(te);Z,Y=transform(te,s)
    slope=np.linalg.solve(L.T@L/len(L)+.001*np.eye(L.shape[1]),L.T@y/len(L))
    rm=lambda x:float(np.sqrt(np.mean((Y-x)**2)))
    return dict(name=name,family=family,P=P,y=y,b=b,Q=Q,a=a,ix=ix,lens=lens,tau=t,td=td,validation=vals,training=train_names,audit=audit_names,test=test_names,sd=s[3],archive=False,error=0.,scores=dict(tsk=rm(Z@b),linear=rm(R@slope),mean=rm(np.zeros_like(Y)),test_rows=len(Y),feature=feature))
def nasa(root):
    p=root/'transfer'/'airfoil_self_noise.dat';d=np.loadtxt(p)
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='74c75fd71783f1e6b71f8a622b993dc592897a97cd689c5090a07147a1b097b3'
    old=pd.read_excel(root/'transfer'/'airfoil_original.xlsx',sheet_name='Data_4Inputs_1Output').to_numpy(float)
    assert d.shape==(1503,6) and np.isfinite(d).all() and np.array_equal(old,d[:,[0,1,2,3,5]]) and (d[:,0]>0).all()
    keys=sorted(set(d[:,2]))
    for dim in (4,5):
        raw=[]
        for k in keys:
            v=d[d[:,2]==k];x=[v[:,1],v[:,2],np.log(v[:,0]),v[:,3]]+([v[:,4]] if dim==5 else [])
            raw.append(np.column_stack(x+[v[:,5]]))
        for i in range(6):
            j=(i+1)%6;q=[k for k in range(6) if k not in (i,j)]
            yield make(f'N{dim}_{i}',f'NASA{dim}',[raw[k] for k in q],[raw[j]],[raw[i]],[str(keys[k]) for k in q],[str(keys[j])],[str(keys[i])],feature=f'{dim} inputs')
def robot(root):
    p=root/'robot'/'inverse_identification_without_raw_data.mat'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='0615b1692bde550785a34f197880586c2cd4bc5faa61f5345d2fba2840b46ae4'
    d=loadmat(p,simplify_cells=True)
    assert d['u_train'].shape==(18,39988) and d['u_test'].shape==(18,3636)
    v=[]
    for k in ['train','test']:
        a=np.column_stack([d['u_'+k][[0,6,12]].T,d['y_'+k][0]])
        assert np.isfinite(a).all() and (np.diff(d['time_'+k])>0).all()
        v.append(a)
    tr=np.array_split(v[0],10);te=np.array_split(v[1],6)
    yield make('R0','Robot10Hz',tr,te,[],['train-block'+str(k) for k in range(10)],['test-block'+str(k) for k in range(6)],[],feature='joint 1 torque, position/velocity/acceleration')

