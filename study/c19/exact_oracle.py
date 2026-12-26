"""Independent integer vertex enumerator for the specified 2D polyhedral cases.
No imports from mcsa or numerical optimization. Variables z=4*w, r=4*tau.
"""
from itertools import combinations
from fractions import Fraction as F
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def planes(c):
    q,b,a=c["Q"],c["beta4"],c["a4"]
    rows=[]
    for r in ((1,0),(0,1),*q):
        d=dot(r,b)
        rows += [(r+(0,),4+d),(neg(r)+(0,),4-d)]
    for r,v in zip(q,a):
        rows += [(r+(-1,),v),(neg(r)+(-1,),-v)]
    rows += [((0,0,-1),0)]
    return sorted(set(rows))
def threshold(rows):
    ans=None
    for ((a,u),(b,v),(c,w)) in combinations(rows,3):
        bc,ca,ab=cross(b,c),cross(c,a),cross(a,b)
        d=dot(a,bc)
        if not d:continue
        z=tuple(u*x+v*y+w*k for x,y,k in zip(bc,ca,ab))
        if d<0:d=-d;z=neg(z)
        if ans is not None and z[2]*ans.denominator>=ans.numerator*d*4:continue
        if all(dot(r,z)<=v*d for r,v in rows):
            ans=F(z[2],4*d)
    return ans
def oracle(c):
    rows=planes(c);f=threshold(rows);assert f is not None
    loss=[]
    for j in (0,1):
        zz=[]
        for s in (1,-1):
            row=tuple(s if k==j else 0 for k in range(3))
            z=threshold(rows+[(row,0)])
            assert z is None or z>=f
            zz.append(z)
        loss.append(tuple(zz))
    return f,loss
def truth_in_k(c):
    d=tuple(a-b for a,b in zip(c["theta4"],c["beta4"]))
    return all(abs(dot(r,d))<=4 for r in ((1,0),(0,1),*c["Q"]))
def truth_residual(c):
    return F(max(abs(x) for x in c["error4"]),4)
def expected(f,loss,t,x):
    pos,neg=loss
    gate="COMPATIBLE" if t>=f else "INCOMPATIBLE"
    s="WITHHELD" if gate=="INCOMPATIBLE" else "POSITIVE" if pos is None or t<pos else "NEGATIVE" if neg is None or t<neg else "NO_UNIQUE_STRICT_SIGN"
    rg="ALL_COMPATIBLE" if t>=f+x else "ALL_INCOMPATIBLE" if t<max(F(0),f-x) else "NOT_CERTIFIED"
    rs="WITHHELD" if rg=="ALL_INCOMPATIBLE" else "UNRESOLVED" if rg!="ALL_COMPATIBLE" else "POSITIVE" if pos is None or t+x<pos else "NEGATIVE" if neg is None or t+x<neg else "UNRESOLVED"
    return dict(gate=gate,sign=s,robust_gate=rg,robust_sign=rs)
