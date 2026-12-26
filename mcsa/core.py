from fractions import Fraction as F
from dataclasses import dataclass
import hashlib, math, json
import numpy as np
from scipy.optimize import linprog, minimize, nnls

def _frac(x): return F(float(x))
def _budget(x): return F(str(x)) if not isinstance(x,F) else x
def _vec(x): return [_frac(v) for v in x]
def _dot(a,b): return sum((x*y for x,y in zip(a,b)),F(0))
def _dyad(a):
    a=np.asarray(a); pairs=[float(x).as_integer_ratio() for x in a.ravel()]
    k=max((b.bit_length()-1 for _,b in pairs),default=0)
    return np.array([n<<(k-(d.bit_length()-1)) for n,d in pairs],dtype=object).reshape(a.shape),k
def _add(a,b,subtract=False):
    x,k=a;y,l=b;t=max(k,l)
    return x*(1<<(t-k))+(-1 if subtract else 1)*y*(1<<(t-l)),t
def _mul(a,b): return a[0]@b[0],a[1]+b[1]
def _fvec(a): return [F(int(v),1<<a[1]) for v in a[0]]
def _sq(a): return F(sum(int(v)**2 for v in a[0]),1<<(2*a[1]))
def _max(a): return F(max(abs(int(v)) for v in a[0]),1<<a[1])
def _out(x,up):
    v=float(x)
    if not math.isfinite(v): raise OverflowError("nonfinite bound")
    if (F(v)<x if up else F(v)>x):v=math.nextafter(v,math.inf if up else -math.inf)
    return v

@dataclass
class Model:
    P: object
    Q: object
    beta: object
    y: object
    a: object
    lam: float
    def __post_init__(self):
        self.P=np.array(self.P,dtype=np.float64,copy=True);self.Q=np.array(self.Q,dtype=np.float64,copy=True);self.beta=np.array(self.beta,dtype=np.float64,copy=True);self.y=np.array(self.y,dtype=np.float64,copy=True);self.a=np.array(self.a,dtype=np.float64,copy=True);self.lam=float(self.lam)
        if self.P.ndim!=2 or self.Q.ndim!=2:raise ValueError("P,Q must be matrices")
        n,p=self.P.shape;m,q=self.Q.shape
        if min(n,m,p)==0 or p!=q or self.beta.shape!=(p,) or self.y.shape!=(n,) or self.a.shape!=(m,) or not np.isfinite(self.lam) or self.lam<=0:raise ValueError("invalid dimensions or ridge lambda")
        if not all(np.isfinite(x).all() for x in (self.P,self.Q,self.beta,self.y,self.a)):raise ValueError("finite arrays required")
        self.n=n;self.m=m;self.p=p
        for x in (self.P,self.Q,self.beta,self.y,self.a):x.setflags(write=False)
    def fingerprint(self):
        h=hashlib.sha256()
        for x in (self.P,self.Q,self.beta,self.y,self.a,np.array([self.lam])):
            h.update(str(x.shape).encode());h.update(x.astype('<f8',copy=False).tobytes())
        return h.hexdigest()

class _Exact:
    def __init__(self,model,epsilon,eta):
        self.m=model;self.eps=_budget(epsilon);self.eta=_budget(eta)
        if self.eps<0 or self.eta<0:raise ValueError("nonnegative budgets required")
        self.P=_dyad(model.P); self.Q=_dyad(model.Q);self.b=_dyad(model.beta);self.y=_dyad(model.y);self.a=_dyad(model.a);self.lam=_frac(model.lam)
        self.r=_add(_mul(self.P,self.b),self.y,True);self.rq=_add(_mul(self.Q,self.b),self.a,True);self.rf=_fvec(self.rq);self.R=_max(self.rq)
        self.J=_sq(self.r)/model.n+self.lam*_sq(self.b);self.cap=(1+self.eta)*self.J
        # integer B bounds every coordinate |delta| by ridge radius + |beta|.
        bmax=max(map(abs,_vec(model.beta)));self.B=F(math.isqrt(math.ceil(self.cap/self.lam))+1)+bmax
    def values(self,d):
        dd=_dyad(d);p=_mul(self.P,dd);q=_mul(self.Q,dd)
        alt=_add(self.b,dd);res=_add(self.r,p)
        cost=_sq(res)/self.m.n+self.lam*_sq(alt)
        return _max(p),_max(q),cost,_max(_add(self.rq,q))
    def accept(self,d,tau=None):
        p,q,j,r=self.values(d)
        return p<=self.eps and q<=self.eps and j<=self.cap and (tau is None or r<=tau)
    def objective_gradient(self,d):
        dd=_dyad(d);alt=_add(self.b,dd);res=_add(self.r,_mul(self.P,dd));g=_fvec(_mul((self.P[0].T,self.P[1]),res))
        J=_sq(res)/self.m.n+self.lam*_sq(alt)
        return J,[2*(v/self.m.n+self.lam*b) for v,b in zip(g,_fvec(alt))]

def _problem(e,kind,tau,j):
    m=e.m;B=np.vstack([m.P,-m.P,m.Q,-m.Q]); n=len(B);h=[e.eps]*n
    if kind=="threshold":
        A=np.vstack([np.column_stack([B,np.zeros(n)]),np.column_stack([m.Q,-np.ones(m.m)]),np.column_stack([-m.Q,-np.ones(m.m)])])
        h+= [-r for r in e.rf]+e.rf
        c=np.r_[np.zeros(m.p),1.];const=F(0)
    elif kind in ("sign","functional"):
        A=B
        if tau is not None:
            A=np.vstack([A,m.Q,-m.Q]);h += [tau-r for r in e.rf]+[tau+r for r in e.rf]
        if kind=="sign":
            if not isinstance(j,(int,np.integer)) or not 0<=j<m.p or m.beta[j]==0:raise ValueError("nonzero nominal coefficient and valid integer index required")
            c=np.zeros(m.p);c[j]=np.sign(m.beta[j]);const=abs(_frac(m.beta[j]))
        else:
            c=np.array(j,dtype=np.float64)
            if c.shape!=(m.p,) or not np.isfinite(c).all():raise ValueError("invalid functional vector")
            const=_dot(_vec(c),_vec(m.beta))
    else:raise ValueError("unknown kind")
    return A,h,c,const

def _lower(e,A,h,c,const,record,kind):
    # Valid for all C (or D). Nonnegative linear multipliers and ridge multiplier.
    # For epigraph t>=0 enforce exact coefficient of t nonnegative.
    mu=record["mu"];rho=F(record["rho"]);trial=np.asarray(record["trial"],dtype=float)
    if rho<0 or trial.shape!=(e.m.p,) or not np.isfinite(trial).all():raise ValueError("invalid dual")
    v=_vec(c);hh=F(0);seen=set()
    for i,w in mu:
        if not isinstance(i,int) or i<0 or i>=len(h) or i in seen:raise ValueError("invalid sparse index")
        seen.add(i);w=F(w)
        if w<0:raise ValueError("negative multiplier")
        hh+=w*h[i];v=[x+w*_frac(z) for x,z in zip(v,A[i])]
    if kind=="threshold" and v[-1]<0:raise ValueError("negative epigraph coefficient")
    v=v[:e.m.p]
    # box bound also covers rho=0 and avoids division by zero
    low=const-hh-e.B*sum(map(abs,v))-rho*e.cap
    if rho>0:
        J,g=e.objective_gradient(trial);grad=[a+rho*b for a,b in zip(v,g)]
        lag=const-hh+_dot(v,_vec(trial))+rho*(J-e.cap)
        low=max(low,lag-_dot(grad,grad)/(4*rho*e.lam))
    if kind=="threshold":
        low=max(F(0),e.R-e.eps,low)
        if e.J==0:low=e.R  # lambda>0 and J(beta)=0 force beta=delta=0
    return low

def _cert(e,kind,tau,j,delta,dual):
    A,h,c,const=_problem(e,kind,tau,j)
    if not e.accept(delta,tau if kind in ("sign","functional") else None):raise ValueError("infeasible primal")
    p,q,J,r=e.values(delta)
    upper=r if kind=="threshold" else const+_dot(_vec(c),_vec(delta))
    lower=_lower(e,A,h,c,const,dual,kind)
    if lower>upper:raise ValueError("inconsistent certificate")
    return lower,upper

def verify_certificate(model,certificate):
    """Solver-free exact replay of a threshold or signed-extremum certificate.
    Rejects model mismatch, malformed multipliers, infeasible witnesses or altered bounds.
    """
    try:
        if certificate["model_sha256"]!=model.fingerprint():return False
        e=_Exact(model,F(certificate["epsilon"]),F(certificate["eta"]))
        tau=None if certificate["tau"] is None else F(certificate["tau"])
        if tau is not None and tau<0:return False
        kind=certificate["kind"];j=certificate["j"]
        delta=np.asarray(certificate["delta"],dtype=float)
        if delta.shape!=(model.p,) or not np.isfinite(delta).all():return False
        l,u=_cert(e,kind,tau,j,delta,certificate["dual"])
        return l==F(certificate["lower_exact"]) and u==F(certificate["upper_exact"])
    except (ValueError,KeyError,TypeError,IndexError,OverflowError,ZeroDivisionError,AttributeError):return False

def _make_dual(e,A,c,mu,rho,kind,trial):
    mu=np.maximum(np.asarray(mu,float),0);rho=max(0.,float(rho))
    weights=[(int(i),_frac(mu[i])) for i in np.flatnonzero(mu)]
    if kind=="threshold":
        total=sum(w for i,w in weights if A[i,-1]<0)
        if total>1:weights=[(i,w/total) for i,w in weights]
    # exact represented coefficients, then floating trial for strong-convexity bound
    rhoF=_frac(rho)
    if rho>0:
        vv=np.array([float(x) for x in _vec(c[:e.m.p])])
        for i,w in weights:vv+=float(w)*A[i,:e.m.p]
        m=e.m;H=m.P.T@m.P/m.n+m.lam*np.eye(m.p);g=m.P.T@(m.P@m.beta-m.y)/m.n+m.lam*m.beta
        try:
            z=np.linalg.solve(H,-g-vv/(2*float(rhoF)))
            if np.isfinite(z).all():trial=z
        except np.linalg.LinAlgError:pass
    return dict(mu=[[i,str(w)] for i,w in weights],rho=str(rhoF),trial=np.asarray(trial,float).tolist())

def _solve(e,kind,tau=None,j=None,initial=None,*,loss=None):
    m=e.m;A,h,c,const=_problem(e,kind,tau,j)
    if loss is not None:
        if kind!="threshold": raise ValueError("loss needs epigraph")
        A=np.vstack([A,np.r_[loss[0],0.]])
        h=h+[loss[1]]
    hf=np.array([float(v) for v in h]);k=len(c)
    H=m.P.T@m.P/m.n+m.lam*np.eye(m.p);g=m.P.T@(m.P@m.beta-m.y)/m.n+m.lam*m.beta
    # objective difference; scaled for SLSQP only; all checks use exact absolute objective.
    Jscale=max(float(e.J),1e-18)
    qfun=lambda z:float((z[:m.p]@H@z[:m.p]+2*g@z[:m.p])/Jscale)
    qlim=float(e.eta*e.J)/Jscale
    def qgrad(z):
        v=2*(H@z[:m.p]+g)/Jscale
        return np.r_[v,0.] if kind=="threshold" else v
    def obj(z):return float(c@z)
    bounds=[(-float(e.B),float(e.B))]*m.p+([(0,None)] if kind=="threshold" else [])
    if initial is None:initial=np.zeros(m.p)
    initial=np.asarray(initial,dtype=float)
    if (loss is not None and not loss[2](initial)) or not e.accept(initial,tau if kind in ("sign","functional") else None):raise ValueError("a certified feasible seed is required")
    seed=np.r_[initial,float(e.values(initial)[3])] if kind=="threshold" else initial
    mu=np.zeros(len(A));dual=_make_dual(e,A,c,mu,0,kind,initial)
    best_d=initial.copy();best_u=e.values(initial)[3] if kind=="threshold" else const+_dot(_vec(c),_vec(initial))
    best_l=_lower(e,A,h,c,const,dual,kind);best_dual=dual
    def evaluate(z,duals):
        nonlocal best_d,best_u,best_l,best_dual
        # interpolate toward a known feasible point; no unchecked rounding is admitted.
        if np.isfinite(z).all():
            d=z[:m.p]
            for mix in (1.,1.-1e-10,1.-1e-8,1.-1e-6,1.-1e-4,0.999,0.99,0.9,0.5,0.):
                alt=initial+mix*(d-initial)
                if (loss is None or loss[2](alt)) and e.accept(alt,tau if kind in ("sign","functional") else None):
                    val=e.values(alt)[3] if kind=="threshold" else const+_dot(_vec(c),_vec(alt))
                    if val<best_u:best_d=alt;best_u=val
                    break
        for dl in duals:
            try:
                l=_lower(e,A,h,c,const,dl,kind)
                if l>best_l:best_l=l;best_dual=dl
            except (ValueError,OverflowError):pass
    # LP first, valid dual even if LP witness violates ridge.
    lp=linprog(c,A_ub=A,b_ub=hf,bounds=bounds,method="highs")
    if lp.success:
        mu=np.maximum(-lp.ineqlin.marginals,0)
        evaluate(lp.x,[_make_dual(e,A,c,mu,0,kind,initial)])
    if float(best_u-best_l)>1e-7 and e.J>0:
        z=lp.x.copy() if lp.success else seed.copy()
        violation=A@z-hf
        ix=np.argsort(-violation,kind="stable")[:min(48,len(A))]
        # Add repeatedly violated rows; objective function is convex.
        for _ in range(40):
            ix=np.unique(ix);V=A[ix];rhs=hf[ix]
            sol=minimize(obj,z,jac=lambda zz:c,method="SLSQP",bounds=bounds,
                         constraints=[{"type":"ineq","fun":lambda zz:rhs-V@zz,"jac":lambda zz:-V},
                                      {"type":"ineq","fun":lambda zz:qlim-qfun(zz),"jac":lambda zz:-qgrad(zz)}],
                         options={"maxiter":250,"ftol":1e-12})
            if not np.isfinite(sol.x).all():break
            z=sol.x;err=A@z-hf;bad=np.setdiff1d(np.flatnonzero(err>1e-10),ix)
            if len(bad)==0:break
            ix=np.union1d(ix,bad[np.argsort(-err[bad])[:48]])
        if np.isfinite(z).all():
            dvs=[]
            for tol in (1e-7,1e-6,1e-5):
                act=np.flatnonzero(A@z-hf>=-tol)
                V=A[act].T;M=np.column_stack([V,qgrad(z)])
                try:
                    w,_=nnls(M,-c,maxiter=10000);mu=np.zeros(len(A));mu[act]=w[:-1]
                    dvs.append(_make_dual(e,A,c,mu,w[-1]/Jscale,kind,z[:m.p]))
                except (ValueError,RuntimeError,np.linalg.LinAlgError):pass
            evaluate(z,dvs)
    if best_l>best_u:raise ArithmeticError("certificate contradiction")
    if loss is not None:
        return dict(kind="finite",lower_exact=str(best_l),upper_exact=str(best_u),delta=best_d.tolist(),dual=best_dual)
    rec=dict(version="0.1.0",model_sha256=m.fingerprint(),kind=kind,epsilon=str(e.eps),eta=str(e.eta),
             tau=None if tau is None else str(tau),j=j,delta=best_d.tolist(),dual=best_dual,
             lower_exact=str(best_l),upper_exact=str(best_u))
    assert verify_certificate(m,rec)
    return dict(lower=_out(best_l,False),upper=_out(best_u,True),certificate=rec)

def compatibility_margin(model,epsilon,eta,tau,*,threshold=None):
    """Certified enclosure of tau* and MCM. tau is a nonnegative envelope,
    eta the fractional objective budget (e.g. 0.01). Numerical non-resolution
    is explicitly UNRESOLVED, not evidence of empty or nonempty.
    """
    T=_budget(tau)
    if T<0:raise ValueError("nonnegative tau required")
    if threshold is None:threshold=_solve(_Exact(model,epsilon,eta),"threshold")
    r=threshold["certificate"]
    if r["kind"]!="threshold" or F(r["epsilon"])!=_budget(epsilon) or F(r["eta"])!=_budget(eta) or not verify_certificate(model,r):raise ValueError("invalid threshold certificate")
    l,u=F(r["lower_exact"]),F(r["upper_exact"]);ml,mu=T-u,T-l
    status="NONEMPTY" if ml>=0 else ("EMPTY" if mu<0 else "UNRESOLVED")
    return dict(tau_star_lower=_out(l,False),tau_star_upper=_out(u,True),margin_lower=_out(ml,False),margin_upper=_out(mu,True),margin_lower_exact=str(ml),margin_upper_exact=str(mu),status=status,threshold_certificate=r)

def check_feasibility(model,epsilon,eta,tau):
    return compatibility_margin(model,epsilon,eta,tau)

def audit_sign(model,epsilon,eta,j,tau=None,gamma=0.001,*,feasibility=None):
    """Certify positive nominal-signed range or strict opposite witness.
    For joint set D, enforce certified nonemptiness before sign classification.
    The default reversal threshold is gamma*|beta_j|; zero nominal sign is unresolved.
    """
    gamma=_budget(gamma)
    if gamma<=0:raise ValueError("gamma must be positive")
    if not isinstance(j,(int,np.integer)) or not 0<=j<model.p:raise ValueError("invalid coefficient index")
    j=int(j)
    if model.beta[j]==0:return dict(status="UNRESOLVED",reason="zero_nominal_coefficient")
    T=None if tau is None else _budget(tau);initial=None
    if T is not None:
        # Recompute verdict from a verified threshold record; never trust caller status.
        f=check_feasibility(model,epsilon,eta,T) if feasibility is None else compatibility_margin(model,epsilon,eta,T,threshold={"certificate":feasibility["threshold_certificate"]})
        if f["status"]=="EMPTY":return dict(status="WITHHELD",reason="empty_joint_set",feasibility=f)
        if f["status"]!="NONEMPTY":return dict(status="UNRESOLVED",reason="unresolved_joint_feasibility",feasibility=f)
        initial=np.array(f["threshold_certificate"]["delta"])
    res=_solve(_Exact(model,epsilon,eta),"sign",T,j,initial)
    l,u=F(res["certificate"]["lower_exact"]),F(res["certificate"]["upper_exact"]);b=abs(_frac(model.beta[j]))
    res["status"]="PROTECTED" if l>0 else ("REVERSIBLE" if u<=-gamma*b else "UNRESOLVED")
    return res
