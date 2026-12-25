"""Finite-record exact sampling comparisons; no stochastic signal assumption."""
from math import prod
from fractions import Fraction
import numpy as np

def safe_windows(mask, b):
    n=len(mask)
    if not 1<=b<=n: raise ValueError("bad window length")
    points=np.flatnonzero(mask)
    gaps=np.diff(np.concatenate(([-1],points,[n])))-1
    return int(np.maximum(gaps-b+1,0).sum())

def brute_windows(mask,b):
    prefix=np.r_[0,np.cumsum(mask,dtype=np.int64)]
    return int(np.count_nonzero(prefix[b:]==prefix[:-b]))

def test_exhaustive():
    tested=0
    for n in range(1,11):
        for mask in range(1<<n):
            a=np.array([(mask>>i)&1 for i in range(n)],bool)
            for b in range(1,n+1):
                assert safe_windows(a,b)==brute_windows(a,b)
                tested+=1
    return tested

def compare(z, masks, doc):
    from bounds import avoid,phase_count,violation,F
    bounds=[]
    lens=z['lens']
    for i,g in enumerate(doc['gates']):
        must=masks[i+1]|masks[8]
        examples=[masks[0]]
        if g['alt'] is not None:
            examples.append(violation(z,g['alt'],F(g['eps']),F(z['tau'])))
        for e in examples: assert not (must&~e).any()
        cases=[]
        for b in [32,64,128,256,512,1024]:
            if b>min(lens):continue
            def probs(m):
                chunks=np.split(m,np.cumsum(lens)[:-1])
                p=[]
                for c in chunks:
                    n=len(c)
                    w=safe_windows(c,b)
                    assert w==brute_windows(c,b)
                    p.append((avoid(n,int(c.sum()),b),Fraction(phase_count(c,b),n),Fraction(w,n-b+1)))
                return tuple(prod(v[j] for v in p) for j in range(3))
            mandatory=probs(must); witness=[probs(v) for v in examples]
            for j,design in enumerate(('srs','phase_grid','window')):
                upper=1-max(x[j] for x in witness)
                lower=1-mandatory[j]
                if g['full']['state']=='NONEMPTY':upper=Fraction(0)
                assert 0<=lower<=upper<=1
                cases.append(dict(b=b,design=design,hit_lower=float(lower),hit_upper=float(upper),hit_lower_exact=str(lower),hit_upper_exact=str(upper)))
        bounds.append(dict(eps=g['eps'],bounds=cases))
    return bounds

if __name__=='__main__': print('PASS exhaustive safe-window counts:',test_exhaustive())
