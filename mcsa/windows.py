"""Loss-of-strict-direction thresholds for represented finite contrasts."""
from fractions import Fraction as F
import numpy as np
from .core import (_Exact, _vec, _dot, _frac, _problem, _lower, _solve,
                   verify_certificate)
from .effects import contrast_vector, audit_effect, verify_effect


def _row(e, phi0, phi1, h, sign, result):
    c,_=contrast_vector(phi0,phi1,h)
    true=[sign*(b-a)/_frac(h) for a,b in zip(_vec(phi0),_vec(phi1))]
    beta=_vec(e.m.beta)
    intercept=_dot(true,beta)
    rhs=F(result["rounding_error_bound_exact"])-_dot(_vec(sign*c),beta)
    def valid(d):
        return intercept+_dot(true,_vec(d))<=0
    return sign*c,rhs,valid


def _gate(e,t):
    return (t["kind"]=="threshold" and F(t["epsilon"])==e.eps and
            F(t["eta"])==e.eta and verify_certificate(e.m,t))


def reliability_window(model,epsilon,eta,phi0,phi1,h,*,threshold=None,inputs=None):
    """Return exact brackets for feasibility and both losses. An 'open' record
    means no adequate witness, never a declaration of sign protection."""
    e=_Exact(model,epsilon,eta)
    if threshold is None: threshold=_solve(e,"threshold")["certificate"]
    if inputs is None: inputs=audit_effect(model,epsilon,eta,phi0,phi1,h)
    if not _gate(e,threshold) or not verify_effect(model,epsilon,eta,phi0,phi1,h,inputs):
        raise ValueError("invalid antecedents")
    losses={}
    for sign,status,side in [(1,"POSITIVE","min_certificate"),(-1,"NEGATIVE","negmax_certificate")]:
        row=_row(e,phi0,phi1,h,sign,inputs)
        if inputs["status"]==status:
            rec={"kind":"infinite"}
        elif row[2](threshold["delta"]):
            rec=dict(kind="finite",lower_exact=threshold["lower_exact"],upper_exact=threshold["upper_exact"],
                     delta=threshold["delta"],dual=None)
        else:
            seed=inputs[side]["delta"]
            if not row[2](seed):
                rec={"kind":"open"}
            else:
                rec=_solve(e,"threshold",initial=seed,loss=row)
                rec["lower_exact"]=str(max(F(rec["lower_exact"]),F(threshold["lower_exact"])))
                if F(rec["lower_exact"])>F(rec["upper_exact"]): raise ArithmeticError("empty bracket")
        losses[str(sign)]=rec
    return {"threshold":threshold,"input":inputs,"loss":losses}


def verify_window(model,epsilon,eta,phi0,phi1,h,result):
    """Solver-free verification. The primal uses exact signed contrasts,
    the dual relaxes the last inequality by a uniform rounding allowance."""
    try:
        e=_Exact(model,epsilon,eta)
        t,inputs=result["threshold"],result["input"]
        if not _gate(e,t) or not verify_effect(model,epsilon,eta,phi0,phi1,h,inputs): return False
        for s,st in [(1,"POSITIVE"),(-1,"NEGATIVE")]:
            r=result["loss"][str(s)]
            if r=={"kind":"open"}:continue
            if inputs["status"]==st:
                if r!={"kind":"infinite"}:return False
                continue
            if r["kind"]!="finite":return False
            v,b,ok=_row(e,phi0,phi1,h,s,inputs)
            d=np.asarray(r["delta"],float)
            if d.shape!=(model.p,) or not ok(d) or not e.accept(d):return False
            low=F(t["lower_exact"])
            if r["dual"] is not None:
                A,rhs,c,const=_problem(e,"threshold",None,None)
                low=max(low,_lower(e,np.vstack([A,np.r_[v,0.]]),rhs+[b],c,const,r["dual"],"threshold"))
            if not (low==F(r["lower_exact"])<=F(r["upper_exact"])==e.values(d)[3]):return False
        return True
    except (KeyError,TypeError,ValueError,IndexError,OverflowError,ZeroDivisionError):return False

def inner_window(result, sign, xi=0):
    """Certified inner interval [lo, hi) in standardized units, after
    uniform response uncertainty xi. Caller verifies the source record first.
    None means no certified positive width. Infinite high endpoint is math.inf.
    """
    import math
    if sign not in (-1,1):raise ValueError("sign must be +1 or -1")
    u=F(str(xi))
    if u<0: raise ValueError("negative radius")
    lo=F(result["threshold"]["upper_exact"])+u
    loss=result["loss"][str(sign)]
    if loss["kind"]=="infinite":return lo,math.inf
    if loss["kind"]!="finite":return None
    hi=F(loss["lower_exact"])-u
    return (lo,hi) if lo<hi else None
