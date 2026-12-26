"""Standalone second implementation of certificate checks.

Run python study/independent.py /path/to/results [--windows].
No imports of MCSA, its data preparation, or an optimization solver. All
certificate decisions are exact for stored binary64 matrices and decimal
budgets. Reconstruction from prepared CSVs is a separate numerical check.
"""
import argparse, csv, copy, hashlib, json, math, operator, time
from datetime import datetime
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import numpy as np

EPS, ETA, LAM=F(1,20),F(1,100),F(.001)
def check(ok,field):
    if not ok: raise ValueError(field)
def dot(a,b):
    return sum(map(operator.mul,a,b))
def ff(values):
    return [F(float(x)) for x in values]
def directed(x,up):
    z=float(x)
    return math.nextafter(z,math.inf if up else -math.inf) if (F(z)<x if up else F(z)>x) else z
def vector(v,p):
    check(len(v)==p and all(math.isfinite(e) for e in v),'vector')
    return ff(v)
def gate(t,bounds):
    lo,hi=bounds
    return 'NONEMPTY' if t>=hi else ('EMPTY' if t<lo else 'UNRESOLVED')

class Replay:
    """All fixed arrays share one integer scale. Each displacement may enlarge it."""
    def __init__(self,P,Q,b,y,a,lam=.001,epsilon=EPS,eta=ETA):
        self.lam,self.eps,self.eta=F(float(lam)),F(str(epsilon)),F(str(eta))
        self.n,self.p=P.shape
        self.m=len(Q)
        check(self.n>0 and self.m>0 and self.p>0 and Q.shape==(self.m,self.p)
              and b.shape==(self.p,) and a.shape==(self.m,) and y.shape==(self.n,),'dimensions')
        arrays=P,Q,b,y,a,np.array([lam],dtype=np.float64)
        digest=hashlib.sha256()
        D=1
        for x in arrays:
            digest.update(str(x.shape).encode()+np.asarray(x,dtype='<f8').tobytes())
            D=max(D,max(float(v).as_integer_ratio()[1] for v in x.flat))
        self.digest=digest.hexdigest()
        self.cache={}
        self.b=ff(b)
        self.D=D
        def ints(row):
            return [u*(D//v) for u,v in (float(e).as_integer_ratio() for e in row)]
        self.P=[ints(row) for row in P]
        self.Q=[ints(row) for row in Q]
        self.y=ints(y)
        self.a=ints(a)
        ib=ints(b)
        self.r=[dot(q,ib)-D*v for q,v in zip(self.Q,self.a)]
        self.R=F(max(map(abs,self.r)),D**2)
        self.cap=(1+self.eta)*self.cost(ib,D,False)[0]
        self.B=math.isqrt(math.ceil(self.cap/self.lam))+1+max(map(abs,self.b))

    def cost(self,z,H,derivative):
        # z_i/H = beta_i + d_i. Residual denominator D*H.
        D=self.D
        r=[dot(row,z)-yi*H for row,yi in zip(self.P,self.y)]
        j=F(dot(r,r),self.n*(D*H)**2)+self.lam*F(dot(z,z),H**2)
        if not derivative:return j,None
        grad=[F(2*dot(col,r),self.n*D**2*H)+2*self.lam*F(v,H) for col,v in zip(zip(*self.P),z)]
        return j,grad

    def point(self,d):
        w=[a+b for a,b in zip(self.b,d)]
        H=max(x.denominator for x in w+d)
        return [int(x*H) for x in w],H

    def primal(self,delta,tau=None):
        d=vector(delta,self.p)
        key=tuple(d)
        if key in self.cache:
            zz,norm=self.cache[key]
            check(tau is None or norm<=tau,'audit residual')
            return zz,norm
        z,H=self.point(d)
        v=[int(x*H) for x in d]
        D=self.D
        ceiling=math.floor(D*H*self.eps)
        check(self.cost(z,H,False)[0]<=self.cap,'training loss')
        check(all(abs(dot(row,v))<=ceiling for row in self.P),'training displacement')
        r=0
        for row,ai in zip(self.Q,self.a):
            check(abs(dot(row,v))<=ceiling,'audit displacement')
            r=max(r,abs(dot(row,z)-H*ai))
        norm=F(r,D*H)
        check(tau is None or norm<=tau,'audit residual')
        self.cache[key]=[F(x,H) for x in z],norm
        return self.cache[key]

    def lower(self,dual,c=None,tau=None,cut=None):
        # Eliminate epigraph and form linear Lagrangian term directly from
        # the nonzero row numbers, without building an augmented matrix.
        n,m,D=self.n,self.m,self.D
        threshold=c is None
        epigraph_weight=0
        v=[F(0)]*self.p if threshold else list(c)
        offset=dot(v,self.b)
        seen=set()
        for j,rw in dual['mu']:
            w=F(rw)
            check(type(j) is int and j>=0 and j not in seen and w>=0,'dual entry')
            seen.add(j)
            if j<2*n:
                sign=1 if j<n else -1
                row=self.P[j%n]
                rhs=self.eps
            elif j<2*(n+m):
                sign=1 if j<2*n+m else -1
                row=self.Q[(j-2*n)%m]
                rhs=self.eps
            elif j<2*n+4*m and (threshold or tau is not None):
                sign=1 if j<2*n+3*m else -1
                i=(j-2*n)%m
                row=self.Q[i]
                rhs=(tau or F(0))-sign*F(self.r[i],D**2)
                epigraph_weight+=w
            elif j==2*n+4*m and cut is not None:
                cc,E=cut
                offset-=w*(E-dot(cc,self.b))
                v=[a+w*x for a,x in zip(v,cc)]
                continue
            else:raise ValueError('dual row index')
            offset-=w*rhs
            v=[a+w*F(sign*x,D) for a,x in zip(v,row)]
        rho=F(dual['rho'])
        trial=vector(dual['trial'],self.p)
        check(rho>=0 and (not threshold or epigraph_weight<=1),'dual signs')
        base=offset-rho*self.cap
        bounds=[base-self.B*sum(map(abs,v))]
        if rho:
            J,g=self.cost(*self.point(trial),True)
            err=sum((x+rho*y)**2 for x,y in zip(v,g))
            bounds.append(base+dot(v,trial)+rho*J-err/(4*rho*self.lam))
        if threshold:bounds.extend([F(0),self.R-self.eps if self.cap else self.R])
        return max(bounds)

    def replay(self,cert,c=None,tau=None):
        check(cert['model_sha256']==self.digest,'model fingerprint')
        check(F(cert['epsilon'])==self.eps and F(cert['eta'])==self.eta,'budgets')
        check(cert['kind']==('threshold' if c is None else 'functional'),'objective type')
        check((None if cert['j'] is None else vector(cert['j'],self.p))==c,'objective')
        check((None if cert['tau'] is None else F(cert['tau']))==tau,'envelope')
        z,t=self.primal(cert['delta'],tau)
        upper=t if c is None else dot(c,z)
        lower=self.lower(cert['dual'],c,tau)
        check(lower==F(cert['lower_exact'])<=F(cert['upper_exact'])==upper,'interval')
        return lower,upper

    def effect(self,q,tau=None,threshold=None):
        result=q['result']
        h=F(q['h'])
        check(h>0,'step')
        pairs=list(zip(vector(q['phi0'],self.p),vector(q['phi1'],self.p)))
        true=[(b-a)/h for a,b in pairs]
        c=[F(float(b-a)/float(h)) for a,b in pairs]
        E=(self.B+max(map(abs,self.b)))*sum(abs(u-v) for u,v in zip(c,true))
        if threshold is not None and gate(tau,threshold[1])!='NONEMPTY':
            f=result['feasibility']
            check(f['threshold_certificate']==threshold[0],'withheld threshold')
            check(f['status']==gate(tau,threshold[1]),'withheld gate')
            check(F(f['margin_lower_exact'])==tau-threshold[1][1] and
                  F(f['margin_upper_exact'])==tau-threshold[1][0],'margin')
            status='WITHHELD' if f['status']=='EMPTY' else 'UNRESOLVED'
        else:
            l,u=self.replay(result['min_certificate'],c,tau)
            a,b=self.replay(result['negmax_certificate'],[-x for x in c],tau)
            check(F(result['rounding_error_bound_exact'])==E,'contrast rounding')
            check(result['nominal']==float(dot(c,self.b)),'nominal')
            check(result['lower']==directed(l-E,False) and result['upper']==directed(E-a,True)
                  and result['min_witness_upper']==directed(u+E,True)
                  and result['max_witness_lower']==directed(-b-E,False),'effect bounds')
            status='UNRESOLVED'
            if l>E:status='POSITIVE'
            elif a>E:status='NEGATIVE'
            elif max(u,b)<-E:status='REVERSIBLE'
        check(status==result['status'],'effect decision')
        return c,true,E

    def window(self,q,bracket,counts):
        if 'input' not in q:
            check(not q.get('supported',False),'absent window')
            counts['unsupported']+=1
            return
        c,true,E=self.effect(dict(q,result=q['input']))
        counts['supported']+=1
        for s in (1,-1):
            rec=q['loss'][str(s)]
            kind=rec['kind']
            counts[kind]+=1
            locked=q['input']['status']==('POSITIVE' if s==1 else 'NEGATIVE')
            check(locked==(kind=='infinite'),'infinite window')
            if kind in ('open','infinite'):continue
            check(kind=='finite','window type')
            z,upper=self.primal(rec['delta'])
            check(s*dot(true,z)<=0,'loss witness')
            lower=bracket[0]
            if rec['dual'] is not None:
                counts['finite_with_dual']+=1
                lower=max(lower,self.lower(rec['dual'],cut=([s*x for x in c],E)))
            check(lower==F(rec['lower_exact'])<=F(rec['upper_exact'])==upper,'loss interval')
            counts['nonempty_inner']+=int(lower>bracket[1])

def check_fit(root,doc,z,windows):
    """Reconstruct designs, split IDs, means, ridge fit by least squares,
    anchor and calibrations from prepared CSVs. Numerical, unlike replay."""
    r=doc['report']
    with (root/(r['domain']+'.csv')).open(newline='') as f:
        rows=list(csv.DictReader(f))
    features=[k for k in rows[0] if k not in {'group','record','check','target'}]
    check(features==r['features'],'features')
    g=np.asarray([int(i['group']) for i in rows])
    folds=np.searchsorted(np.unique(g),g)%5
    test=r['fold']
    valid=3 if test==4 else test+1
    training=np.where((folds!=test)&(folds!=valid))[0]
    choose=lambda n,k:np.linspace(0,n-1,min(k,n)).astype(int)
    ix=training[choose(len(training),384)]
    ci=np.where(folds==valid)[0]
    ai=np.where(folds==test)[0]
    for what,ids in [('train_ids',ix),('cal_ids',ci),('audit_ids',ai),('grid',choose(len(ai),128))]:
        check(np.array_equal(z[what],ids),what)
    check(r['train_rows']==len(ix) and r['calibration_rows']==len(ci) and
          r['audit_rows']==len(ai) and r['train_population']==len(training),'split counts')
    X=np.array([[float(i[v]) for v in features+['target']] for i in rows])
    mean=X[ix].mean(axis=0)
    sd=X[ix].std(axis=0)
    sd[sd==0]=1
    err=0.
    def compare(a,b,field):
        nonlocal err
        diff=float(np.abs(np.asarray(a)-np.asarray(b)).max())
        check(diff<1e-9,field+' '+str(diff))
        err=max(err,diff)
    compare(mean,r['input_mean']+[r['output_mean']],'means')
    compare(sd,r['input_sd']+[r['output_sd']],'deviations')
    Z=(X-mean)/sd
    x,y=Z[:,:-1],Z[:,-1]
    tx=x[ix]
    affine=lambda l: np.column_stack([np.ones(len(l)),l])
    centers=tx[choose(len(tx),6)]
    dists=lambda l:((l[:,None,:]-centers)**2).sum(axis=2)
    width=max(.1,np.median(dists(tx)))
    def basis(l):
        l=np.atleast_2d(l)
        v=affine(l)
        if r['family']=='affine':return v
        if r['family']=='quadratic':return np.column_stack([v,l**2])
        if r['family']=='hinge_spline':
            pieces=[(l-np.percentile(tx,p,axis=0)).clip(min=0) for p in (25,50,75)]
            return np.column_stack([v,*pieces])
        w=np.exp(-dists(l)/width)
        if r['family']=='rbf':return np.column_stack([v,w])
        check(r['family']=='tsk','family')
        w=w[:,::2].copy()
        weights=w/w.sum(axis=1)[:,None]
        return (weights[:,:,None]*v[:,None,:]).reshape((len(l),-1))
    def ridge(A):
        M=np.vstack([A,np.sqrt(len(ix)*.001)*np.eye(A.shape[1])])
        return np.linalg.lstsq(M,np.r_[y[ix],np.zeros(A.shape[1])],rcond=None)[0]
    P,Q=basis(tx),basis(x[ai])
    b=ridge(P)
    for field,value in zip(['P','Q','b','a','y'],[P,Q,b,y[ai],y[ix]]):
        compare(z[field],value,field)
    aerr=np.abs(y[ci]-affine(x[ci])@ridge(affine(tx)))
    compare(r['tau'],[np.percentile(aerr,95),aerr.max()],'calibration')
    rmse=np.sqrt(np.mean((y[ai]-Q@b)**2))
    compare([r['nrmse'],r['rmse'],r['mae']],[rmse,rmse*sd[-1],np.mean(abs(y[ai]-Q@b))*sd[-1]],'errors')
    anchor=tx[np.linalg.norm(tx,axis=1).argmin()]
    compare(anchor,r['anchor'],'anchor')
    for q in doc['certificates']:
        if q['kind']!='effect':continue
        end=anchor.copy()
        end[features.index(q['feature'])]+=.25
        compare([q['phi0'],q['phi1']],basis(np.array([anchor,end])),'queried endpoints')
        check(q['h']==.25,'step')
    if windows:
        labels=('low','middle','high')
        domain=r['domain']
        ids=sorted(range(len(ix)),key=lambda j:tx[j,int(domain=='hydraulic')])
        check(len(ix)==384 and len(windows)==29,'window roster')
        goals={}
        for i,key in enumerate(labels):
            section=ids[128*i:128*(i+1)]
            target=np.percentile(tx[section],50,axis=0)
            center=min(section,key=lambda j:np.linalg.norm(tx[j]-target))
            candidates=(0,3,4) if domain=='battery' else range(3)
            for j in candidates:
                for step in (.1,.25,.5):
                    goals[(key,features[j],step)]=int(ix[center])
        for j in (0,-1):
            goals[('reference',features[j],.25)]=int(ix[np.linalg.norm(tx,axis=1).argmin()])
        records=[rows[k]['record'] for k in ix]
        for q in windows:
            key=(q['anchor_type'],q['feature'],q['h'])
            pick=goals.pop(key)
            check(q['anchor_id']==pick,'anchor id')
            j=features.index(q['feature'])
            start=x[pick]
            end=start.copy()
            end[j]+=q['h']
            compare([q['phi0'],q['phi1']],basis([start,end]),'window endpoints')
            if key[0]=='reference':
                check(q['supported'],'reference')
                continue
            rec=rows[pick]['record']
            if domain=='battery':allowed=[v!=rec for v in records]
            elif domain=='hydraulic':allowed=[abs(int(v)-int(rec))>10 for v in records]
            else:
                at=datetime.fromisoformat(rec)
                allowed=[abs((datetime.fromisoformat(v)-at).total_seconds())>86400 for v in records]
            neighbors=[int(np.count_nonzero(np.linalg.norm(tx[allowed]-v,axis=1)<=1)) for v in [start,end]]
            inside=bool(end[j]<=max(tx[:,j]))
            check(neighbors==q['neighbours'] and inside==q['in_range'],'neighborhood')
            check(q['supported']==(inside and min(neighbors)>=3),'support flag')
        check(not goals,'window completeness')
    return err

def tamper(full,cert,query,altered):
    rejected=[]
    def negative(label,record,change,verify):
        sample=copy.deepcopy(record)
        change(sample)
        try:verify(sample)
        except ValueError:rejected.append(label)
        else:raise RuntimeError('tamper not rejected: '+label)
    for name,key,value in [('model','model_sha256','x'),('declared budget','epsilon','1/5'),
            ('upper bound','upper_exact','99999'),('lower bound','lower_exact','-1'),
            ('primal witness','delta',[1e5]*full.p)]:
        negative(name,cert,lambda d:d.update({key:value}),full.replay)
    negative('dual sign',cert,lambda d:d['dual'].update(mu=[[0,'-1']]),full.replay)
    negative('duplicate multiplier',cert,lambda d:d['dual'].update(mu=[[0,'0'],[0,'0']]),full.replay)
    negative('epigraph mass',cert,lambda d:d['dual'].update(mu=[[2*full.n+2*full.m,'2']]),full.replay)
    negative('response array',cert,lambda d:None,altered.replay)
    q=query
    negative('status',q,lambda d:d['result'].update(status='CHANGED'),full.effect)
    negative('endpoint',q,lambda d:d['phi1'].__setitem__(0,10.),full.effect)
    negative('contrast rounding',q,lambda d:d['result'].update(rounding_error_bound_exact='9'),full.effect)
    return rejected

def transfer(model,tau,entries):
    """Post hoc strict witness transfer. Never import another feasible set's
    dual bound. Retest candidates under every constraint of the full problem.
    The record stores source references, sufficient to replay each candidate."""
    current=entries['full']
    baseline=current['result']['status']
    if baseline=='WITHHELD':return None
    paths=[]
    c=[(v-u)/F(current['h']) for u,v in zip(ff(current['phi0']),ff(current['phi1']))]
    for src,q in entries.items():
        if 'min_certificate' not in q['result']:continue
        for side in ('min_certificate','negmax_certificate'):
            d=q['result'][side]['delta']
            rec=dict(src=src,side=side)
            try:
                z,res=model.primal(d,tau)
            except ValueError as exc:
                rec.update(feasible=False,reason=str(exc))
            else:
                rec.update(feasible=True,effect_exact=str(dot(c,z)),residual_exact=str(res))
            paths.append(rec)
    vals=[F(x['effect_exact']) for x in paths if x['feasible']]
    check(vals,'absent full witness')
    new='REVERSIBLE' if min(vals)<0<max(vals) else baseline
    check(baseline in (new,'UNRESOLVED'),'contradicted protected sign')
    return dict(feature=current['feature'],baseline=baseline,after=new,tau=str(tau),
                min_witness=float(min(vals)),max_witness=float(max(vals)),checks=paths)

def verify_case(root,path,windows,negative):
    data=json.loads(path.read_text())
    z=dict(np.load(path.with_suffix('.npz'),allow_pickle=False))
    r=data['report']
    check(path.stem==f"{r['domain']}_{r['fold']}_{r['family']}",'identity')
    out=Counter()
    w=json.loads((root/'windows'/path.name).read_text()) if windows else None
    if windows:check(len(w)==29,'window records')
    err=check_fit(root,data,z,w)
    P,Q,b,a,y,G=[z[v] for v in ('P','Q','b','a','y','grid')]
    full=Replay(P,Q,b,y,a)
    train=Replay(P,P,b,y,y)
    grid=Replay(P,Q[G],b,y,a[G])
    queries={}
    sources={}
    tau=[F(str(t)) for t in r['tau']]
    names=[r['features'][0],r['features'][-1]]
    certs=data['certificates']
    check(len(certs)==6 and len(r['effects'])==4 and len(tau)==2,'record completeness')
    for group,model in [('grid',grid),('full',full)]:
        t,=[q['certificate'] for q in certs if q['scope']==group and q['kind']=='threshold']
        L,U=model.replay(t)
        state=r['states'][group]
        check(state['threshold_lower']==directed(L,False) and state['threshold_upper']==directed(U,True),'visible threshold')
        check(state['gates']==[gate(v,(L,U)) for v in tau],'gate labels')
        out['thresholds']+=1
        out['gate_decisions']+=len(tau)
        for name in names:
            q,=[d for d in certs if d['kind']=='effect' and d['scope']==group and d['feature']==name]
            vis,=[d for d in r['effects'] if d['scope']==group and d['feature']==name]
            check(vis['supported'] and F(str(q['tau']))==tau[-1],'envelope match')
            c,_,_=model.effect(q,tau[-1],(t,(L,U)))
            check(abs(vis['nominal']-float(dot(c,model.b)))<1e-10,'nominal in report')
            for k in ('status','lower','upper','min_witness_upper','max_witness_lower'):
                check(vis.get(k)==q['result'].get(k),'published effect')
            if group=='full':
                check(all(queries[name][k]==q[k] for k in ('phi0','phi1','h')),'query match')
            queries[name]=q
            sources.setdefault(name,{})[group]=q
            out[group+'_effects']+=1
            out[group+'_'+q['result']['status']]+=1
    for sub,label,model in [('compare','training_only',train),('inputs','input_only',full)]:
        aux=json.loads((root/sub/path.name).read_text())
        check(aux['case']==path.stem and len(aux['comparisons'])==2,'comparator size')
        if sub=='compare':
            check(len(aux['singleton_bounds'])==2,'singleton rows')
            for row,tol in zip(aux['singleton_bounds'],tau):
                k=sum(abs(v)>(tol+EPS)*full.D**2 for v in full.r)
                pr=1-F(math.comb(len(Q)-k,len(G)),math.comb(len(Q),len(G)))
                check(F(str(row['tau']))==tol and row['mandatory_singletons']==k and
                      row['uniform_detection_lower']==float(pr),'singletons')
                out['singleton_counts']+=1
        for name in names:
            q,=[d for d in aux['comparisons'] if d['feature']==name]
            model.effect(q)
            check(all(q[k]==queries[name][k] for k in ('phi0','phi1','h')),'comparator match')
            check(q['full']==queries[name]['result']['status'] and q[label]==q['result']['status'],'comparator labels')
            sources[name][label]=q
            out[label]+=1
            out[label+'_'+q[label]]+=1
    rejected=[]
    if negative:
        altered=a.copy()
        altered[0]=math.nextafter(altered[0],math.inf)
        rejected=tamper(full,t,q,Replay(P,Q,b,y,altered))
    if windows:
        for row in w:
            if row['anchor_type']=='reference':
                check(row['input']==sources[row['feature']]['input_only']['result'],'reference inputs')
            full.window(row,(L,U),out)
        out['window_queries']+=len(w)
    transfers=[dict(case=path.stem,**t) for q in sources.values() if (t:=transfer(full,tau[-1],q))]
    return dict(case=path.stem,max_abs_reconstruction_error=err,**out),rejected,transfers

def finite_map(root,files,out):
    """After successful verification, distinguish exact contact from a strict
    negative witness at each positive finite inner window's upper loss bound."""
    rows=[]
    for path in files:
        archive=json.loads(path.read_text())
        z=np.load(path.with_suffix('.npz'))
        b=ff(z['b'])
        gate_cert,=[v['certificate'] for v in archive['certificates']
                    if v['scope']=='full' and v['kind']=='threshold']
        left=F(gate_cert['upper_exact'])
        for q in json.loads((root/'windows'/path.name).read_text()):
            for s,loss in q.get('loss',{}).items():
                if loss['kind']!='finite' or F(loss['lower_exact'])<=left:continue
                d=ff(loss['delta'])
                c=[(v-u)/F(q['h']) for u,v in zip(ff(q['phi0']),ff(q['phi1']))]
                pos=dot(c,b)+dot(c,ff(gate_cert['delta']))
                opp=dot(c,b)+dot(c,d)
                check(int(s)*pos>0 and int(s)*opp<=0,'sign at window witnesses')
                right=F(loss['lower_exact'])
                rev=F(loss['upper_exact'])
                rows.append(dict(case=path.stem,anchor=q['anchor_type'],anchor_id=q['anchor_id'],
                    feature=q['feature'],h=q['h'],protected_sign=s,
                    feasible_upper=directed(left,True),loss_lower=directed(right,False),
                    loss_upper=directed(rev,True),guaranteed_width=directed(right-left,False),
                    original_effect_exact=str(pos),loss_effect_exact=str(opp),
                    strict_opposite_at_loss_witness=bool(opp)))
    with out.with_name(out.name+'_finite.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return dict(total=len(rows),strict_opposite=sum(r['strict_opposite_at_loss_witness'] for r in rows))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path)
    ap.add_argument('--windows',action='store_true')
    ap.add_argument('--prefix',default='independent')
    ap.add_argument('--expect',type=int,default=45)
    args=ap.parse_args()
    files=sorted((args.root/'audits').glob('*.json'))
    check(len(files)==args.expect,'case count')
    if args.expect==45:
        check({f.stem for f in files}=={f'{d}_{i}_{m}' for d in ('battery','hydraulic','solar')
               for i in (0,1,4) for m in ('affine','quadratic','hinge_spline','rbf','tsk')},'benchmark roster')
    rows=[]
    transfers=[]
    rejected=[]
    totals=Counter()
    start=time.perf_counter()
    for path in files:
        print(path.stem,flush=True)
        row,tests,tr=verify_case(args.root,path,args.windows,not rows)
        rows.append(row)
        transfers+=tr
        rejected+=tests
        totals.update({k:v for k,v in row.items() if type(v) is int})
    report=dict(cases=len(rows),seconds=time.perf_counter()-start,
                checks=dict(totals),tamper_tests_rejected=rejected,
                max_abs_reconstruction_error=max(x['max_abs_reconstruction_error'] for x in rows),
                notes='Exact replay from represented arrays. Numerical reconstruction from prepared CSVs with absolute tolerance 1e-9. No optimizer imported.')
    out=args.root/args.prefix
    export=dict(before=dict(Counter(t['baseline'] for t in transfers)),
                after=dict(Counter(t['after'] for t in transfers)),
                changed=[(t['case'],t['feature']) for t in transfers if t['baseline']!=t['after']],
                attempted=dict(Counter(x['src'] for t in transfers for x in t['checks'])),
                feasible=dict(Counter(x['src'] for t in transfers for x in t['checks'] if x['feasible'])))
    report['post_hoc_transfer']=export
    if args.windows:report['finite_inner_witnesses']=finite_map(args.root,files,out)
    out.with_name(out.name+'_transfer.json').write_text(json.dumps(
        dict(summary=export,queries=transfers),indent=2,allow_nan=False))
    with out.with_suffix('.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['case','max_abs_reconstruction_error',*sorted(totals)],restval=0)
        writer.writeheader()
        writer.writerows(rows)
    out.with_suffix('.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2))
