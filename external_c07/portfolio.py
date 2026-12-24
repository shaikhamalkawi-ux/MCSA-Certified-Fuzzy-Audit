"""Secondary multi-witness lower bounds at epsilon .05 on Silverbox, without re-fitting."""
from run import *
from mcsa.core import _Exact
from itertools import combinations
def clean(mask):
    n=len(mask); hits=np.flatnonzero(mask);free=np.ones(n,bool)
    for j in grid(n):free[(hits-j)%n]=False
    return free
def union_count(masks,s=128):
    n=len(masks[0]);out=F(0)
    for d in range(1,len(masks)+1):
        for sub in combinations(masks,d):
            k=int(np.logical_or.reduce(sub).sum())
            out+=(-1)**(d+1)*avoid(n,k,s)
    assert 0<=out<=1
    return out
def check(z,g,d):
    n=len(z['a']);t=F(z['tau']);e=F('.05')
    masks=[];ev=_Exact(subset(z,z['ix'][:1]),e,'.01')
    for v in d['candidates']:
        delta=np.asarray(v,float)
        assert delta.shape==z['b'].shape and np.isfinite(delta).all()
        p,_,j,_=ev.values(delta);assert p<=e and j<=ev.cap
        masks.append(violation(z,delta,e,t))
    assert np.all(np.asarray(d['candidates'][0])==0)
    assert len(masks)<=8
    if g['alt'] is not None: assert g['alt']==d['candidates'][1]
    free=np.logical_or.reduce([clean(mask) for mask in masks])
    sr=union_count(masks);ph=F(int(free.sum()),n)
    x,y=map(F,g['stats']['curve'][2][1:]);u,v=map(F,g['stats']['phase'])
    assert x<=sr<=y and u<=ph<=v
    return dict(srs=str(sr),phase=str(ph),covered=int(free.sum()),violations=[int(m.sum()) for m in masks],singles=[str(avoid(n,int(m.sum()),128)) for m in masks])
def build(z,g):
    n=len(z['a']);t=F(z['tau']);e=F('.05')
    masks=residual_masks(z,[t,t+e])
    must=masks[1]|projected(z,np.flatnonzero(masks[0]),[t])[0]
    d={'candidates':[np.zeros_like(z['b']).tolist()],'fit_offsets':[]}
    seen=clean(masks[0]);possible=clean(must)
    if g['alt'] is not None:
        d['candidates'].append(g['alt'])
        seen|=clean(violation(z,g['alt'],e,t))
    for it in range(18):
        if len(d['candidates'])>=8:break
        avail=np.flatnonzero(possible&~seen)
        if len(avail)==0:break
        # Deterministic near-even exploration of still undecided offsets.
        shift=int(avail[int(((it+1)*.618033988749895%1)*len(avail))])
        idx=(z['ix']+shift)%n
        m=subset(z,idx)
        f=compatibility_margin(m,e,'.01',t)
        d['fit_offsets'].append([shift,f['status']])
        if f['status']!='NONEMPTY':continue
        a=np.asarray(f['threshold_certificate']['delta'])
        best=-1
        for scale in [1.,.90,.75,.50,.25]:
            b=a*scale
            if not _Exact(m,e,'.01').accept(b,t):continue
            new=clean(violation(z,b,e,t))
            score=int((new&~seen).sum())
            if score>best:best=score;winner=b;cover=new
        assert best>=1
        d['candidates'].append(winner.tolist());seen|=cover
    d['result']=check(z,g,d)
    return d
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    for z in tasks(a.inputs,'Silverbox'):
        doc=json.loads((a.out/(z['name']+'.json')).read_text());g=doc['gates'][1]
        d=build(z,g)
        (a.out/('portfolio_'+z['name']+'.json')).write_text(json.dumps(d,indent=2))
        print(z['name'],len(d['candidates']),float(F(d['result']['srs'])),float(F(d['result']['phase'])),d['result']['violations'],flush=True)

