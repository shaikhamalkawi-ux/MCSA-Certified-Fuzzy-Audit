"""Exact finite-record coverage of independently certified incompatible row sets.
Inputs must be verified cores, not merely sets of residual outliers.
Coverage is a lower bound on detection, never proof of sample feasibility."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,ceil

def _cores(N,cores):
    if not isinstance(N,int) or N<1:raise ValueError("N must be positive")
    C=sorted(set(frozenset(c) for c in cores),key=lambda c:(len(c),sorted(c)))
    if any(not c or any(type(i)!=int or not 0<=i<N for i in c) for c in C):raise ValueError("invalid core")
    return [c for c in C if not any(d<c for d in C)]

def contain(N,m,k):
    if not 0<=m<=N or not 0<=k<=N:raise ValueError("bad sizes")
    return F(comb(m,k),comb(N,k)) if k<=m else F(0)

def union_coverage(N,m,cores,*,strata=None,draws=None):
    """Inclusion-exclusion exact for <=16 inclusion-minimal known cores."""
    C=_cores(N,cores)
    if len(C)>16:raise ValueError("use bonferroni_bounds for large families")
    if strata is None:
        prob=lambda u:contain(N,m,len(u))
    else:
        if len(strata)!=N or draws is None:raise ValueError("strata/draws")
        groups=set(strata)
        if set(draws)!=groups or sum(draws.values())!=m:raise ValueError("draw counts")
        sizes={g:strata.count(g) for g in groups}
        if any(not 0<=draws[g]<=sizes[g] for g in groups):raise ValueError("bad draw")
        def prob(u):
            p=F(1)
            for g in groups:p*=contain(sizes[g],draws[g],sum(strata[i]==g for i in u))
            return p
    return sum(((-1)**(r+1)*prob(set().union(*s)) for r in range(1,len(C)+1) for s in combinations(C,r)),F(0))

def bonferroni_bounds(N,m,cores):
    C=_cores(N,cores)
    a=[contain(N,m,len(c)) for c in C]
    b=sum((contain(N,m,len(x|y)) for x,y in combinations(C,2)),F(0))
    return max(F(0),max(a,default=F(0)),sum(a)-b),min(F(1),sum(a))

def contiguous_coverage(N,m,cores):
    C=_cores(N,cores)
    if not 1<=m<=N:raise ValueError("bad window")
    ranges=sorted((max(0,max(c)-m+1),min(min(c),N-m)) for c in C)
    total=0;end=-1
    for l,r in ranges:
        if r<l:continue
        total+=max(0,r-max(l,end+1)+1);end=max(end,r)
    return F(total,N-m+1)

def shifted_grid_coverage(N,stride,cores):
    C=_cores(N,cores)
    if not 1<=stride<=N:raise ValueError("bad stride")
    residues={next(iter(c))%stride for c in C if len({i%stride for i in c})==1}
    return F(len(residues),stride)

def packing_lower(N,cores,weights):
    """Checked fractional packing lower bound on minimum row deletions."""
    C=[frozenset(c) for c in cores]
    _cores(N,C)
    w=[F(x) for x in weights]
    if len(w)!=len(C) or any(x<0 for x in w):raise ValueError("invalid weights")
    load={}
    for c,x in zip(C,w):
        for i in c:load[i]=load.get(i,F(0))+x
    if any(x>1 for x in load.values()):raise ValueError("invalid packing")
    return ceil(sum(w))
