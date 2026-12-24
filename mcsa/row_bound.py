"""Exact pairwise measurement compatibility lower bounds for binary64 models."""
import math
from fractions import Fraction as F
import numpy as np
from .core import _Exact, _vec, _dot, _budget, _out

def sqrt_up(x, scale=10**18):
    """Rational upper enclosure of sqrt(x), including the exact-zero case."""
    if x < 0: raise ValueError("negative radicand")
    n=(x.numerator*scale*scale + x.denominator-1)//x.denominator
    k=math.isqrt(n)
    if k*k<n:k+=1
    return F(k,scale)

def _radius(e):
    _,grad=e.objective_gradient(np.zeros(e.m.p))
    g=[v/2 for v in grad]
    g2=_dot(g,g)
    return (sqrt_up(g2)+sqrt_up(g2+e.lam*e.eta*e.J))/e.lam

def _pair(e,B,i,j,sign):
    if not (isinstance(i,int) and isinstance(j,int) and 0<=i<j<e.m.m and sign in [-1,1]):
        raise ValueError("invalid pair")
    q=[(x+sign*y)/2 for x,y in zip(_vec(e.m.Q[i]),_vec(e.m.Q[j]))]
    r=(e.rf[i]+sign*e.rf[j])/2
    return max(F(0),abs(r)-min(e.eps,B*sqrt_up(_dot(q,q))))

def pairwise_bound(model,epsilon,eta,top=16):
    """Propose ranked pairs numerically, certify selected pairs exactly.
    No claim that the chosen pair maximizes the bound over all pairs."""
    e=_Exact(model,epsilon,eta); B=_radius(e); m=e.m
    floor=max(F(0),e.R-e.eps)
    best=floor; selected=None
    if m.m>=2:
        i,j=np.triu_indices(m.m,1)
        r=np.array([float(x) for x in e.rf])
        # rank, then verify only selected pairs; floating point is never evidence
        for sign in [-1,1]:
            q=(m.Q[i]+sign*m.Q[j])/2
            z=np.abs((r[i]+sign*r[j])/2)-np.minimum(float(e.eps),float(B)*np.linalg.norm(q,axis=1))
            for a in np.argsort(-z,kind="stable")[:top]:
                pair=[int(i[a]),int(j[a]),sign]
                v=_pair(e,B,*pair)
                if v>best:best=v;selected=pair
    record=dict(kind="pairwise_lower_v1",model_sha256=m.fingerprint(),epsilon=str(e.eps),eta=str(e.eta),
                radius_exact=str(B),floor_exact=str(floor),pair=selected,lower_exact=str(best))
    assert verify_pairwise_bound(m,record)
    return dict(lower=_out(best,False),floor=_out(floor,False),certificate=record)

def verify_pairwise_bound(model,record):
    try:
        if record["kind"]!="pairwise_lower_v1" or record["model_sha256"]!=model.fingerprint():return False
        e=_Exact(model,F(record["epsilon"]),F(record["eta"]));B=_radius(e)
        floor=max(F(0),e.R-e.eps)
        if F(record["radius_exact"])!=B or F(record["floor_exact"])!=floor:return False
        p=record["pair"]; low=floor if p is None else max(floor,_pair(e,B,*p))
        return F(record["lower_exact"])==low
    except (ValueError,KeyError,TypeError,IndexError,OverflowError,ZeroDivisionError,AttributeError):return False
