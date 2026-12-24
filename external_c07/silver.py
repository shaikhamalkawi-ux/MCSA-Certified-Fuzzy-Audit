from prepare import *
def silver(root):
    file=root/'silver'/'SilverboxFiles.zip'
    assert hashlib.sha256(file.read_bytes()).hexdigest()=='2398dda503ac4c30f46c7a1ba09d8a8864d001cc71bbeb59f207a054cc592d8c'
    def lags(b):
        return np.column_stack([b[1:-1,0],b[:-2,1],b[1:-1,1],b[2:,1]])
    with zipfile.ZipFile(file) as z:
        def read(name):
            d=loadmat(BytesIO(z.read('SilverboxFiles/'+name+'80mV.mat')))
            x=np.column_stack([d['V1'].ravel(),d['V2'].ravel()])
            assert x.shape==(131072,2) and np.isfinite(x).all()
            return x
        main=read('SNLS');extra=read('Schroeder')
    raw=[lags(x) for x in np.array_split(main[40000:],10)]
    short=[x[grid(len(x))] for x in raw]
    P,y,b,s=fit(stack(short))
    vals=[]
    for i in range(10):
        _,_,bi,si=fit(stack(short[:i]+short[i+1:]))
        def err(rows):
            Q,_=transform(rows,si)
            return float(np.max(abs(Q@bi*si[3]+si[2]-rows[:,-1]))/s[3])
        vals.append(('block'+str(i),err(short[i]),err(raw[i])))
    tau=max(v[1] for v in vals);td=max(tau,max(v[2] for v in vals))
    lin=np.column_stack([np.ones(len(y)),(stack(short)[:,:-1]-s[0])/s[1]])
    slope=np.linalg.solve(lin.T@lin/len(y)+.001*np.eye(4),lin.T@y/len(y))
    for i,rows in enumerate([lags(main[:40000]),lags(extra)]):
        Q,a=transform(rows,s)
        linQ=np.column_stack([np.ones(len(Q)),(rows[:,:-1]-s[0])/s[1]])
        err=lambda pred:float(np.sqrt(np.mean((pred-a)**2)))
        scores=dict(tsk=err(Q@b),linear=err(linQ@slope),persistence=err((rows[:,2]-s[2])/s[3]))
        yield dict(name='S'+str(i),family='Silverbox',P=P,y=y,b=b,Q=Q,a=a,ix=grid(len(a)),lens=[len(a)],tau=tau,td=td,validation=vals,training=['block'+str(j) for j in range(10)],audit=[['SNLS ramp','Schroeder file'][i]],test=[],sd=s[3],archive=False,error=0.,scores=scores)
