"""Restricted convex threshold solver with full-record upper certificate."""
from prepare import *
from bounds import subset,violation
from mcsa import compatibility_margin,verify_certificate
from mcsa.core import _Exact,_out
from scipy.optimize import minimize
from fractions import Fraction as F
import resource,time,sys
from concurrent.futures import ProcessPoolExecutor
def interval(Q,d):
    l=np.zeros(len(Q));u=l.copy()
    for j,w in enumerate(d):
        v=Q[:,j]*w
        l=np.nextafter(l+np.nextafter(v,-np.inf),-np.inf)
        u=np.nextafter(u+np.nextafter(v,np.inf),np.inf)
    return l,u
def cap(z,d,eps):
    # Full primal certificate via outward-rounded row-wise bounds.
    e=_Exact(subset(z,z['ix'][:1]),eps,F('.01'))
    d=np.asarray(d,float)
    qlo,qhi=interval(z['Q'],d)
    qmax=F(float(max(abs(qlo).max(),abs(qhi).max())))
    ratio=min(F(1),F(eps)/qmax) if qmax else F(1)
    if ratio<1:d*=float(ratio)*.999999999
    for mix in [1.,.999999999,.999999,.999,.99,.9,.5,0.]:
        x=d*mix; p,_,J,_=e.values(x)
        if p>F(eps) or J>e.cap:continue
        qlo,qhi=interval(z['Q'],x)
        if F(float(max(abs(qlo).max(),abs(qhi).max())))>F(eps):continue
        blo,bhi=interval(z['Q'],z['b'])
        lo=np.nextafter(np.nextafter(blo+qlo,-np.inf)-z['a'],-np.inf)
        hi=np.nextafter(np.nextafter(bhi+qhi,np.inf)-z['a'],np.inf)
        u=F(float(max(abs(lo).max(),abs(hi).max())))
        assert not violation(z,x,eps,u).any()
        return u,x
    raise ArithmeticError('no verified global primal')
def run(z):
    eps=F('.05');ix=z['ix'].copy();bestu=None;bestl=F(0);bestd=None;bestcert=None;trace=[]
    t=time.perf_counter()
    for it in range(8):
        m=subset(z,ix);r=compatibility_margin(m,eps,'.01',F(z['tau']));c=r['threshold_certificate']
        assert verify_certificate(m,c);l=F(c['lower_exact']);d=np.array(c['delta'])
        if bestcert is None or l>bestl:bestl=l;bestcert={'rows':ix.tolist(),'cert':c}
        u,v=cap(z,d.copy(),eps)
        if bestu is None or u<bestu:bestu=u;bestd=v
        assert bestl<=bestu
        trace.append(dict(iteration=it+1,rows=len(ix),lower=float(bestl),upper=float(bestu)))
        if bestu-bestl<=F('.0001'):break
        rr=abs(z['Q']@(z['b']+d)-z['a']);qq=abs(z['Q']@d)
        # Rank only not-yet-included rows; stable order resolves ties.
        rr[ix]=-1;qq[ix]=-1
        idx=np.union1d(np.argsort(-rr,kind='stable')[:8],np.argsort(-qq,kind='stable')[:8])
        new=np.union1d(ix,idx)
        if len(new)==len(ix):break
        ix=new
    assert verify_certificate(subset(z,np.array(bestcert['rows'])),bestcert['cert'])
    assert not violation(z,bestd,eps,bestu).any()
    support=bestcert['rows'];tau=F(z['tau'])
    assert F(bestcert['cert']['lower_exact'])==bestl
    return dict(fold=z['name'],family=z['family'],n=len(z['a']),initial_rows=len(z['ix']),final_rows=trace[-1]['rows'],certificate_rows=len(support),best_lower=str(bestl),best_upper=str(bestu),lower=float(bestl),upper=float(bestu),gap=float(bestu-bestl),status='EMPTY' if bestl>tau else 'NONEMPTY' if bestu<=tau else 'UNRESOLVED',tau=float(tau),margin_lower=float(tau-bestu),margin_upper=float(tau-bestl),dual=bestcert,delta=bestd.tolist(),trace=trace,seconds=time.perf_counter()-t,peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
def direct(z):
    eps=.05;P,y,b,Q,a=z['P'],z['y'],z['b'],z['Q'],z['a'];p=len(b);n=len(Q)
    if n>40000:return dict(fold=z['name'],n=n,method='SKIPPED',reason='direct dense constraint comparison limit 40000 eligible rows')
    t=time.perf_counter();r=Q@b-a;J=np.mean((P@b-y)**2)+.001*(b@b)
    H=P.T@P/len(P)+.001*np.eye(p);g=P.T@(P@b-y)/len(P)+.001*b
    M=np.vstack([np.c_[P,np.zeros(len(P))],np.c_[-P,np.zeros(len(P))],np.c_[Q,np.zeros(n)],np.c_[-Q,np.zeros(n)],np.c_[Q,-np.ones(n)],np.c_[-Q,-np.ones(n)]])
    h=np.r_[np.full(2*len(P)+2*n,eps),-r,r]
    c=np.r_[np.zeros(p),1.]
    v=np.r_[np.zeros(p),abs(r).max()]
    f=lambda v:float(v[-1])
    cons=[{'type':'ineq','fun':lambda z:h-M@z,'jac':lambda z:-M},
          {'type':'ineq','fun':lambda v:.01-(v[:-1]@H@v[:-1]+2*g@v[:-1])/J,'jac':lambda v:np.r_[-2*(H@v[:-1]+g)/J,0.]}]
    sol=minimize(f,v,jac=lambda x:c,method='SLSQP',constraints=cons,bounds=[(None,None)]*p+[(0,None)],options={'maxiter':120,'ftol':1e-10})
    u,d=cap(z,sol.x[:-1].copy(),F('.05'))
    return dict(fold=z['name'],n=n,method='dense SLSQP',success=bool(sol.success),message=str(sol.message),iterations=int(sol.nit),objective=float(sol.fun),linear_violation=float(max(0.,(M@sol.x-h).max())),quadratic_violation=float(max(0.,-cons[1]['fun'](sol.x))),verified_upper=float(u),upper_exact=str(u),delta=d.tolist(),seconds=time.perf_counter()-t,peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
def job(args):
    mode,z,out=args
    row=run(z) if mode=='exchange' else direct(z)
    (out/(mode+'_'+z['name']+'.json')).write_text(json.dumps(row,indent=2))
    print(mode,z['name'],{k:v for k,v in row.items() if k in ['n','final_rows','gap','status','method','success','objective','verified_upper','seconds','peak_rss_mb']},flush=True)
if __name__=='__main__':
    from data import nasa,robot
    import argparse
    a=argparse.ArgumentParser();a.add_argument('--mode',choices=['exchange','direct'],required=True);a.add_argument('--inputs',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--workers',type=int,default=2);a=a.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    def jobs():
        for f in ['NASA','EMPS','Silverbox','DaRUS','Lyon']:
            for z in tasks(a.inputs,f):yield a.mode,z,a.out
        for z in nasa(a.inputs):
            if z['family']=='NASA5':yield a.mode,z,a.out
        for z in robot(a.inputs):yield a.mode,z,a.out
        from robot_raw import raw_robot
        if (a.inputs/"robot"/"raw"/"raw_data").is_dir(): yield a.mode,raw_robot(a.inputs)[0],a.out
    # Bound queued dense arrays and isolate per-method process peaks.
    from concurrent.futures import wait,FIRST_COMPLETED
    with ProcessPoolExecutor(max_workers=a.workers,max_tasks_per_child=1) as ex:
        pending=set()
        for j in jobs():
            pending.add(ex.submit(job,j))
            if len(pending)>=a.workers:
                done,pending=wait(pending,return_when=FIRST_COMPLETED)
                for f in done:f.result()
        for f in pending:f.result()

