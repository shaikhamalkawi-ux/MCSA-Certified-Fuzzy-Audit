"""Certified saturation ceiling for the prediction budget."""
from fractions import Fraction as F
from .core import _Exact,_vec,_dot
from .row_bound import sqrt_up,_radius

def prediction_ceiling(model,eta):
    e=_Exact(model,0,eta);B=_radius(e)
    n2=max(_dot(_vec(row),_vec(row)) for A in (model.P,model.Q) for row in A)
    return B*sqrt_up(n2)

def verify_ceiling(model,eta,ceiling):
    return F(ceiling)>=prediction_ceiling(model,eta)
