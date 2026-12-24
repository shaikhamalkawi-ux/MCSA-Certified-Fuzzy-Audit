"""Exact interval logic for a scenario box on the measurement center."""
from fractions import Fraction as F

def rational(x):
    return x if isinstance(x,F) else F(str(x))

def box_decision(lower, upper, tau, h):
    """Given verified threshold bounds, classify common/possible sets.
    No statistical or instrument calibration is implied.
    """
    l,u,t,h=map(rational,(lower,upper,tau,h))
    if not 0<=l<=u or min(t,h)<0:
        raise ValueError("nonnegative ordered bounds required")
    inner=t-h
    outer=t+h
    common='EMPTY' if inner<0 or l>inner else ('NONEMPTY' if u<=inner else 'UNRESOLVED')
    possible='EMPTY' if l>outer else ('NONEMPTY' if u<=outer else 'UNRESOLVED')
    status=('ROBUST_COMMON' if common=='NONEMPTY' else
            'UNIVERSALLY_EMPTY' if possible=='EMPTY' else
            'POSSIBLE_NO_COMMON' if common=='EMPTY' and possible=='NONEMPTY' else 'UNRESOLVED')
    return {'h':str(h),'inner':str(inner),'outer':str(outer),'common':common,'possible':possible,'status':status}
