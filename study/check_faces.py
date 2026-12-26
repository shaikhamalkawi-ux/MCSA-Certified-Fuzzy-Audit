"""Post hoc exact witness search on optimal feasibility faces.
Run after independent.py --windows. Rebuild with
python check_faces.py RESULTS > faces.json
or replay with python check_faces.py RESULTS faces.json.
Only rational checks determine the verdict. Numerical proposals may vary.
"""
import sys, json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np

EPS, LAM = F(1,20), F(.001)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def exact(A, rhs, mapping=False):
    """Solve a consistent rational system. Free variables are set to zero."""
    M = [list(row)+[r] for row,r in zip(A,rhs,strict=True)]
    n = len(M[0])-1
    cols = []
    for j in range(n):
        k = len(cols)
        if k==len(M): break
        i = max(range(k,len(M)),key=lambda i:abs(M[i][j]))
        if M[i][j]==0: continue
        M[i],M[k]=M[k],M[i]
        M[k]=[x/M[k][j] for x in M[k]]
        for i,row in enumerate(M):
            if i!=k and row[j]:
                M[i]=[x-row[j]*y for x,y in zip(row,M[k])]
        cols.append(j)
    x=[F(0)]*n
    for i,j in enumerate(cols): x[j]=M[i][-1]
    assert all(dot(row,x)==r for row,r in zip(A,rhs))
    if mapping:
        free=[j for j in range(n) if j not in cols]
        N=[]
        for j in free:
            v=[F(0)]*n
            v[j]=F(1)
            for i,k in enumerate(cols):v[k]=-M[i][j]
            N.append(v)
        return np.array(x,float),np.array(N,float).reshape(-1,n).T
    return x

def dyad(x):
    pairs=[float(v).as_integer_ratio() for v in x.flat]
    den=max(v for _,v in pairs)
    return np.array([u*(den//v) for u,v in pairs],dtype=object).reshape(x.shape),den

def product(x,d):
    a,den=x
    t=math.lcm(*(v.denominator for v in d))
    z=np.array([int(t*v) for v in d],dtype=object)
    return [F(int(v),t*den) for v in a@z]

def propose(P,Q,b,y,a,A,rhs,selected,level,cap,c,sign,mapping=None):
    import clarabel as cl
    import scipy.sparse as sp
    # Optimize a common numerical slack on all inequalities except the active
    # equalities. The candidates are projected and tested exactly below.
    n,p=P.shape
    T=A[:,-1]
    R=A[:,:-1]
    at_level=np.array([float(x) for x in rhs])-float(level)*T
    keep=np.ones(len(A),bool)
    keep[selected]=False
    I=np.column_stack((R[keep],np.ones(keep.sum())))
    cc=np.array(c,float)*sign
    I=np.vstack([I,np.r_[-cc,1.]])
    h=np.r_[at_level[keep],cc@b]
    eq=np.column_stack((R[selected],np.zeros(len(selected))))
    soc=np.vstack([np.r_[np.zeros(p),1.],np.c_[-P/np.sqrt(n),np.zeros(n)],
                   np.c_[-np.sqrt(float(LAM))*np.eye(p),np.zeros(p)]])
    v=np.r_[np.sqrt(float(cap)),(P@b-y)/np.sqrt(n),np.sqrt(float(LAM))*b]
    M=sp.csc_matrix(np.vstack([eq,I,soc]))
    if mapping is not None:
        offset,N=mapping
        if N.shape[1]==0:return list(map(F,offset))
        M=M[len(eq):,:]
        T=np.zeros((p+1,N.shape[1]+1))
        T[:-1,:-1]=N
        T[-1,-1]=1
        rhs2=np.r_[h,v]-M@np.r_[offset,0.]
        M=sp.csc_matrix(M@T)
        p=N.shape[1]
        eq=[]
    else:
        rhs2=np.r_[at_level[selected],h,v]
    cfg=cl.DefaultSettings()
    cfg.verbose=False
    cfg.max_threads=1
    sol=cl.DefaultSolver(sp.csc_matrix((p+1,p+1)),np.r_[np.zeros(p),-1.],M,
        rhs2,[cl.ZeroConeT(len(eq)),
        cl.NonnegativeConeT(len(I)),cl.SecondOrderConeT(len(v))],cfg).solve()
    return list(map(F,sol.x[:-1] if mapping is None else offset+N@sol.x[:-1]))

def investigate(root, old=None):
    out=[]
    for path in sorted((root/'audits').glob('*.json')):
        t,=[x['certificate'] for x in json.loads(path.read_text())['certificates']
             if x['scope']=='full' and x['kind']=='threshold']
        todo=[(i,q) for i,q in enumerate(json.loads((root/'windows'/path.name).read_text()))
            if q['supported'] and all(b['kind']=='finite' and F(b['lower_exact'])<=F(t['upper_exact'])
                                      for b in q['loss'].values())]
        if not todo:continue
        with np.load(path.with_suffix('.npz')) as z:
            P,Q,b,y,a=[z[k] for k in ('P','Q','b','y','a')]
        n,p=P.shape
        Pi,Qi=dyad(P),dyad(Q)
        beta=list(map(F,b))
        r=[u-F(v) for u,v in zip(product(Qi,beta),a)]
        s=[u-F(v) for u,v in zip(product(Pi,beta),y)]
        cap=F(101,100)*(dot(s,s)/n+LAM*dot(beta,beta))
        B=np.vstack((P,-P,Q,-Q))
        A=np.vstack((np.c_[B,np.zeros(len(B))],np.c_[Q,-np.ones(len(Q))],np.c_[-Q,-np.ones(len(Q))]))
        rhs=[EPS]*len(B)+[-v for v in r]+r
        i=max(range(len(r)),key=lambda j:abs(r[j]))
        if abs(r[i])-EPS==F(t['lower_exact']):
            # The two relevant inequalities force equality at a worst row.
            level=abs(r[i])-EPS
            ids=[2*n+i+(len(Q) if r[i]>0 else 0)]
            if path.stem == 'solar_4_hinge_spline':
                ids.append(len(B)+i+(len(Q) if r[i]<0 else 0))
            proof='residual' 
        else:
            # The elementary residual lower bound is insufficient on this case.
            # Do not infer equality from the rounded numerical LP dual.
            assert path.stem == "solar_1_hinge_spline" and len(todo)==2
            continue
        assert F(t['lower_exact'])<=level<=F(t['upper_exact'])
        E=[list(map(F,A[j,:p])) for j in ids]
        h=[rhs[j]-F(A[j,-1])*level for j in ids]
        for i,q in todo:
            c=[(F(v)-F(u))/F(q['h']) for u,v in zip(q['phi0'],q['phi1'])]
            rec=dict(case=path.stem,query=i,dual=proof,level=str(level),witnesses={})
            for sign in (-1,1):
                if old is None:
                    trial=propose(P,Q,b,y,a,A,rhs,ids,level,cap,c,sign)
                    approx=A@np.r_[np.array(trial,float),float(level)]-np.array(rhs,float)
                    near=[k for k in np.flatnonzero(approx>-1e-8) if k not in ids]
                    # For this one PV fit, near rows have two distinct represented
                    # offsets between columns 7 and 1. Treating them as identical
                    # over-constrains the face. In the reduced search, the second
                    # group is allowed slack by selecting a nonnegative d[7].
                    # Final checks always use the original rows and budgets.
                    slack=[]
                    if path.stem == "solar_4_hinge_spline":
                        offset=lambda k: F(A[k,7])-F(A[k,1])
                        slack=[k for k in near if offset(k)!=offset(ids[0])]
                        near=[k for k in near if k not in slack]
                    EE=E+[list(map(F,A[k,:p])) for k in near]
                    hh=h+[rhs[k]-F(A[k,-1])*level for k in near]
                    if near:
                        AA=A.copy()
                        rr=rhs.copy()
                        for k in slack:
                            AA[k,:]=0
                            AA[k,7]=-1
                            rr[k]=F(0)
                        trial=propose(P,Q,b,y,a,AA,rr,ids+near,level,cap,c,sign,exact(EE,hh,mapping=True))
                    corr=exact(EE,[v-dot(u,trial) for u,v in zip(EE,hh)])
                    d=[x+y for x,y in zip(trial,corr)]
                else:
                    d=list(map(F,old[len(out)]['witnesses'][str(sign)]['delta']))
                assert len(d)==p
                dp,dq=product(Pi,d),product(Qi,d)
                u=[v+w for v,w in zip(beta,d)]
                ydiff=[v+w for v,w in zip(s,dp)]
                rv=max(abs(v+w) for v,w in zip(r,dq))
                cond=[max(map(abs,dp+dq))<=EPS,rv==level,dot(ydiff,ydiff)/n+LAM*dot(u,u)<=cap,sign*dot(c,u)>0]
                assert all(cond),(path.stem,i,sign,cond,float(rv-level),float(dot(c,u)))
                rec['witnesses'][str(sign)]=dict(delta=list(map(str,d)),effect=str(dot(c,u)))
            out.append(rec)
    assert len(out)==69
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable Python assertions")
    old=json.loads(Path(sys.argv[2]).read_text()) if len(sys.argv)>2 else None
    data=investigate(Path(sys.argv[1]),old)
    if old is not None:
        assert data==old
        print('Verified',len(data),'pairs of opposite witnesses at exact feasibility.')
    else:
        print(json.dumps(data,indent=2))
