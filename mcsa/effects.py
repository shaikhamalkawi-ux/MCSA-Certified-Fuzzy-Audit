"""Fixed-feature finite-contrast audits. Exact certification is conditional on
represented binary64 feature rows, training/audit arrays and budgets.
No claim about causality or re-training nonlinear feature maps."""
from fractions import Fraction as F
import numpy as np
from .core import _Exact, _budget, _solve, _out, _frac, _vec, _dot, compatibility_margin, verify_certificate

def contrast_vector(phi0, phi1, h):
    """Return rounded contrast and exact l1 rounding error vs represented endpoints."""
    a,b=np.asarray(phi0,float),np.asarray(phi1,float)
    H=_frac(h)
    if H==0 or a.ndim!=1 or a.shape!=b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):raise ValueError("bad contrast")
    c=(b-a)/float(H)
    if not np.isfinite(c).all():raise ValueError("nonfinite contrast")
    err=sum((abs((y-x)/H-z) for x,y,z in zip(_vec(a),_vec(b),_vec(c))),F(0))
    return c,err

def audit_effect(model,epsilon,eta,phi0,phi1,h,*,tau=None,feasibility=None):
    """Certificate bounds for min/max of the common finite contrast.
    endpoint rounding is enclosed; feature evaluation itself is the stored
    representation. REVERSIBLE needs strict opposite feasible witnesses."""
    c,err=contrast_vector(phi0,phi1,h)
    if len(c)!=model.p:raise ValueError("feature dimension mismatch")
    e=_Exact(model,epsilon,eta); seed=None
    T=None if tau is None else _budget(tau)
    if T is not None:
        f=compatibility_margin(model,epsilon,eta,T,threshold={"certificate":feasibility["threshold_certificate"]} if feasibility else None)
        if f["status"]!="NONEMPTY":
            return {"status":"WITHHELD" if f["status"]=="EMPTY" else "UNRESOLVED","feasibility":f}
        seed=np.array(f["threshold_certificate"]["delta"],float)
    # e.B bounds |delta|, so e.B+max|beta| bounds absolute coefficients.
    E=err*(e.B+max(map(abs,_vec(model.beta))))
    p=_solve(e,"functional",T,c.tolist(),seed)
    n=_solve(e,"functional",T,(-c).tolist(),seed)
    lp,up=map(F,(p["certificate"]["lower_exact"],p["certificate"]["upper_exact"]))
    ln,un=map(F,(n["certificate"]["lower_exact"],n["certificate"]["upper_exact"]))
    # For true represented-endpoint contrast: extrema enclosure & witness tests.
    lo,hi=lp-E,-ln+E
    status="POSITIVE" if lo>0 else "NEGATIVE" if hi<0 else "REVERSIBLE" if up+E<0 and -un-E>0 else "UNRESOLVED"
    return {"status":status,"lower":_out(lo,False),"upper":_out(hi,True),
            "min_witness_upper":_out(up+E,True),"max_witness_lower":_out(-un-E,False),
            "rounding_error_bound_exact":str(E),"nominal":float(_dot(_vec(c),_vec(model.beta))),
            "min_certificate":p["certificate"],"negmax_certificate":n["certificate"]}

def verify_effect(model,epsilon,eta,phi0,phi1,h,result,*,tau=None):
    """Replay certificate arithmetic without optimizer; query binding is explicit."""
    try:
        c,err=contrast_vector(phi0,phi1,h)
        if len(c)!=model.p:return False
        e=_Exact(model,epsilon,eta); T=None if tau is None else _budget(tau)
        if "min_certificate" not in result:
            f=result["feasibility"];r=f["threshold_certificate"]
            v=compatibility_margin(model,epsilon,eta,T,threshold={"certificate":r})
            return v["status"]!="NONEMPTY" and result["status"]==("WITHHELD" if v["status"]=="EMPTY" else "UNRESOLVED")
        p,n=result["min_certificate"],result["negmax_certificate"]
        for r,v in ((p,c),(n,-c)):
            if r["kind"]!="functional" or r["j"]!=v.tolist() or F(r["epsilon"])!=e.eps or F(r["eta"])!=e.eta or (None if r["tau"] is None else F(r["tau"]))!=T or not verify_certificate(model,r):return False
        E=err*(e.B+max(map(abs,_vec(model.beta))))
        lp,up=map(F,(p["lower_exact"],p["upper_exact"]));ln,un=map(F,(n["lower_exact"],n["upper_exact"]))
        lo,hi=lp-E,-ln+E
        status="POSITIVE" if lo>0 else "NEGATIVE" if hi<0 else "REVERSIBLE" if up+E<0 and -un-E>0 else "UNRESOLVED"
        return (result["status"]==status and result["rounding_error_bound_exact"]==str(E)
          and result["lower"]==_out(lo,False) and result["upper"]==_out(hi,True)
          and result["nominal"]==float(_dot(_vec(c),_vec(model.beta)))
          and result["min_witness_upper"]==_out(up+E,True) and result["max_witness_lower"]==_out(-un-E,False))
    except (ValueError,TypeError,KeyError,IndexError,ZeroDivisionError,OverflowError):return False
