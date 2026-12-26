"""Prespecified synthetic design. No external files or stochastic selection."""
from fractions import Fraction as F
from itertools import product
GEOMETRIES={"axis":((1,0),(1,0),(0,1),(0,1)),"coupled":((1,0),(1,0),(0,1),(0,1),(1,1),(1,-1))}
TAUS=tuple(map(F,("0","1/4","1/2","1","2","4")))
RADII=tuple(map(F,("0","1/4","1/2")))
def cases():
    for geom,b,t,err in product(GEOMETRIES,(-6,-2,0,2,6),(-4,0,4),("clean","alternating","shift_plus","shift_minus")):
        q=GEOMETRIES[geom];b4=(b,4);theta4=(t,4)
        u4=tuple(0 if err=="clean" else (-1)**i if err=="alternating" else (6 if err=="shift_plus" else -6)*r[0] for i,r in enumerate(q))
        a4=tuple(sum(v*z for v,z in zip(r,theta4))+u for r,u in zip(q,u4))
        yield dict(id=f"{geom}_b{b}_t{t}_{err}",geometry=geom,error=err,Q=q,beta4=b4,theta4=theta4,a4=a4,error4=u4)
