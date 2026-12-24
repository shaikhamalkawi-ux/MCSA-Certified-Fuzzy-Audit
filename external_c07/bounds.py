"""Finite-archive feasibility bounds. Arithmetic is exact for the stored floats."""
from fractions import Fraction as F
from math import comb,prod,lcm
import numpy as np
from mcsa.core import _dyad,_add,_mul,_vec,_dot,_Exact
from mcsa import Model
def subset(z,idx):
    return Model(z['P'],z['Q'][idx],z['b'],z['y'],z['a'][idx],.001)
def inverse_exact(H):
    d=len(H)
    A=[list(row)+[F(int(i==j)) for j in range(d)] for i,row in enumerate(H)]
    for j in range(d):
        assert A[j][j]>0
        A[j]=[x/A[j][j] for x in A[j]]
        for i in range(d):
            if i!=j:
                m=A[i][j]
                A[i]=[x-m*y for x,y in zip(A[i],A[j])]
    return [row[d:] for row in A]
def ellipsoid(z):
    e=_Exact(subset(z,z['ix']),F('.05'),F('.01'))
    p,k=e.P;d=p.shape[1]
    gram=p.T@p
    H=[[F(int(gram[i,j]),(1<<(2*k))*len(p))+(e.lam if i==j else 0) for j in range(d)] for i in range(d)]
    inverse=inverse_exact(H)
    for i,x in enumerate(H):
        for j,y in enumerate(inverse):assert _dot(x,y)==int(i==j)
    g=[v/2 for v in e.objective_gradient(np.zeros(d))[1]]
    u=[_dot(x,g) for x in inverse]
    center=[v-w for v,w in zip(_vec(z['b']),u)]
    radius=e.eta*e.J+_dot(g,u)
    return center,radius,inverse
def integers(arr):
    x=np.array(arr,dtype=object)
    den=lcm(*(s.denominator for s in x.flat))
    return np.array([s.numerator*(den//s.denominator) for s in x.flat],dtype=object).reshape(x.shape),den
def projected(z,ix,taus):
    """Strict incompatibility after projecting only the ridge sublevel set."""
    flags=[np.zeros(len(z['a']),bool) for t in taus]
    if not len(ix):return flags
    center,B,Hinv=ellipsoid(z)
    M,dM=integers(Hinv);v,dv=integers(center)
    for ids in np.array_split(ix,max(1,len(ix)//1200)):
        q,k=_dyad(z['Q'][ids]);a,l=_dyad(z['a'][ids]);dq=1<<k;da=1<<l
        res=abs((q@v)*da-a*(dq*dv)); dr=dq*dv*da
        quad=((q@M)*q).sum(axis=1)*B.numerator
        dquad=dM*dq*dq*B.denominator
        for t,out in zip(taus,flags):
            tt=F(t);gap=res*tt.denominator-dr*tt.numerator
            out[ids]=(gap>0)&(gap*gap*dquad>quad*(dr*tt.denominator)**2)
    return flags
def residual_masks(z,levels):
    """Evaluate |Q beta - a|>levels using shared-power-of-two integers in chunks."""
    out=[np.zeros(len(z['a']),bool) for t in levels]
    b=_dyad(z['b'])
    for i in range(0,len(z['a']),32768):
        sl=slice(i,i+32768)
        r,k=_add(_mul(_dyad(z['Q'][sl]),b),_dyad(z['a'][sl]),True)
        r=abs(r)
        for dst,t in zip(out,levels):
            t=F(t);dst[sl]=r>((t.numerator<<k)//t.denominator)
    return out
def violation(z,d,eps,tau):
    """Outward interval evaluation, exact dyadic fallback for boundary rows."""
    e=F(eps);t=F(tau); Q=z['Q'];a=z['a'];d=np.asarray(d,float);b=z['b']
    assert d.shape==b.shape and np.isfinite(d).all()
    def at(v):
        lo=np.zeros(len(a));hi=lo.copy()
        for j,w in enumerate(v):
            tmp=Q[:,j]*w
            lo=np.nextafter(lo+np.nextafter(tmp,-np.inf),-np.inf)
            hi=np.nextafter(hi+np.nextafter(tmp,np.inf),np.inf)
        return lo,hi
    l,h=at(d);u,v=at(b)
    p=np.nextafter(np.nextafter(l+u,-np.inf)-a,-np.inf)
    q=np.nextafter(np.nextafter(h+v,np.inf)-a,np.inf)
    eu=np.nextafter(float(e),np.inf);el=np.nextafter(float(e),-np.inf)
    tu=np.nextafter(float(t),np.inf);tl=np.nextafter(float(t),-np.inf)
    bad=(l>eu)|(h< -eu)|(p>tu)|(q< -tu)
    ok=(l>=-el)&(h<=el)&(p>=-tl)&(q<=tl)
    ix=np.flatnonzero(~ok&~bad)
    if len(ix):
        w=_dyad(d);beta=_dyad(b)
        for ids in np.array_split(ix,1+len(ix)//8192):
            mat=_dyad(Q[ids]);ch,k=_mul(mat,w)
            res,kr=_add(_add(_mul(mat,beta),(ch,k)),_dyad(a[ids]),True)
            bad[ids]=(abs(ch)>(e.numerator<<k)//e.denominator)|(abs(res)>(t.numerator<<kr)//t.denominator)
    return bad
def avoid(n,k,s):
    if not 0<=k<=n or not 0<=s<=n:raise ValueError('invalid count')
    if s>n-k:return F(0)
    # Symmetry is essential when k=1 and s is hundreds of thousands.
    return F(comb(n-max(s,k),min(s,k)),comb(n,min(s,k)))
def pavoid(ns,ks,s):
    return prod((avoid(n,k,s) for n,k in zip(ns,ks)),start=F(1))
def detection95(ns,ks):
    if not sum(ks):return None
    L=0;U=1
    while U<min(ns) and 20*pavoid(ns,ks,U)>1:
        L=U;U=min(min(ns),2*U)
    if 20*pavoid(ns,ks,U)>1:return None
    while U-L>1:
        v=(U+L)//2
        if 20*pavoid(ns,ks,v)>1:L=v
        else:U=v
    assert 20*pavoid(ns,ks,U-1)>1>=20*pavoid(ns,ks,U)
    return U
def phase_count(mask,s=128):
    n=len(mask)
    if n<s:raise ValueError('short stratum')
    ix=np.linspace(0,n-1,s,dtype=int)
    hits=np.flatnonzero(mask)
    if not len(hits):return n
    if len(hits)>n-s:return 0
    seen=np.zeros(n,bool)
    for i in ix:seen[(hits-i)%n]=True
    return n-int(seen.sum())
def profile(mask,lens):
    chunks=np.split(mask,np.cumsum(lens)[:-1])
    runs=[int(c[0])+int((~c[:-1]&c[1:]).sum()) for c in chunks]
    return dict(k=[int(c.sum()) for c in chunks],run=runs,free=[phase_count(c) for c in chunks])
def distribution(z,nom,must,full,alt=None):
    ns=z['lens'];m0=profile(nom,ns);mm=profile(must,ns)
    assert not (must&~nom).any()
    examples=[m0]
    if alt is not None:
        assert not (must&~alt).any()
        examples.append(profile(alt,ns))
    curves=[]
    for s in [32,64,128,256,512]:
        if s>min(ns):continue
        lb=max(pavoid(ns,c['k'],s) for c in examples);ub=pavoid(ns,mm['k'],s)
        if full=='NONEMPTY':lb=F(1)
        assert lb<=ub
        curves.append([s,str(lb),str(ub)])
    phase_lb=max(F(prod(c['free']),prod(ns)) for c in examples)
    phase_ub=F(prod(mm['free']),prod(ns))
    if full=='NONEMPTY':phase_lb=F(1)
    assert phase_lb<=phase_ub
    return dict(nominal=m0,mandatory=mm,alternative=examples[1] if len(examples)>1 else None,curve=curves,phase=[str(phase_lb),str(phase_ub)],s95=detection95(ns,mm['k']))

