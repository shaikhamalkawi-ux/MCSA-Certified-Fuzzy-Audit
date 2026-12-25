"""Exact four-row gold problem: two disjoint pair conflicts; exhaustive subset verification."""
import itertools,json,sys
import numpy as np
from fractions import Fraction as F
from mcsa import Model,compatibility_margin,verify_certificate
from mcsa.core import _Exact
from mcsa.core_sampling import union_coverage,packing_lower
P=np.array([[1,0],[1,0],[0,1],[0,1]],float);b=np.array([1.,1.]);y=np.array([10.,-8.,10.,-8.])
Q=np.array([[1.,0],[1.,0],[0,1.],[0,1.]]);a=np.array([.98,1.02,.98,1.02])
eps=F(1,32);eta=F(1,100);tau=F(1,100)
def model(rows):return Model(P,Q[list(rows)],b,y,a[list(rows)],.001)
def run():
    res=[]
    for k in range(1,5):
        for s in itertools.combinations(range(4),k):
            M=model(s);r=compatibility_margin(M,eps,eta,tau);assert verify_certificate(M,r['threshold_certificate'])
            assert r['status']!='UNRESOLVED'
            expect='EMPTY' if ({0,1}<=set(s) or {2,3}<=set(s)) else 'NONEMPTY'
            assert r['status']==expect
            res.append({'rows':s,'status':r['status'],'record':r['threshold_certificate']})
    # Greedy deletion filter from all four: recover a single irreducible row set.
    C=list(range(4))
    for i in range(4):
        if i in C and len(C)>1 and compatibility_margin(model([j for j in C if j!=i]),eps,eta,tau)['status']=='EMPTY':C.remove(i)
    assert len(C)==2
    # Single core is not the complete conflict structure.
    pack=packing_lower(4,[{0,1},{2,3}],[1,1]);assert pack==2
    witness=np.array([-.015,-.015]);assert _Exact(model([0,2]),eps,eta).accept(witness,tau)
    rates=[]
    for m in range(1,5):
        p=union_coverage(4,m,[{0,1},{2,3}])
        got=F(sum(r['status']=='EMPTY' and len(r['rows'])==m for r in res),sum(len(r['rows'])==m for r in res))
        assert p==got
        rates.append({'m':m,'union':str(p),'one_core':str(union_coverage(4,m,[C]))})
    return {'checked_nonempty_subsets':len(res),'irreducible_core':C,'minimum_omissions':pack,'witness':witness.tolist(),'rates':rates,'subsets':res}
if __name__=='__main__':
    r=run();open(sys.argv[1],'w').write(json.dumps(r,indent=2));print('checked',r['checked_nonempty_subsets'],'IIS',r['irreducible_core'],'min deletions',r['minimum_omissions'],'rates',r['rates'])
