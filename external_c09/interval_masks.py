"""Independent outward-rounded residual classification; exact fallback at boundaries."""
import numpy as np
from fractions import Fraction as F
from bounds import residual_masks as exact_masks
def interval_masks(z,levels):
    levels=[F(t) for t in levels]
    assert all(t>=0 for t in levels)
    out=[np.zeros(len(z['a']),bool) for _ in levels];beta=z['b']
    for i in range(0,len(z['a']),65536):
        sl=slice(i,i+65536);q=z['Q'][sl];a=z['a'][sl]
        lo=np.zeros(len(a));hi=lo.copy()
        for j,b in enumerate(beta):
            p=q[:,j]*b
            lo=np.nextafter(lo+np.nextafter(p,-np.inf),-np.inf)
            hi=np.nextafter(hi+np.nextafter(p,np.inf),np.inf)
        lo=np.nextafter(lo-a,-np.inf);hi=np.nextafter(hi-a,np.inf)
        for dst,t in zip(out,levels):
            down=np.nextafter(float(t),-np.inf);up=np.nextafter(float(t),np.inf)
            bad=(lo>up)|(hi< -up)
            good=(lo>=-down)&(hi<=down)
            assert not (bad&good).any()
            unknown=np.flatnonzero(~bad&~good)
            if len(unknown):
                bad[unknown]=exact_masks(dict(z,Q=q[unknown],a=a[unknown]),[t])[0]
            dst[sl]=bad
    return out
