"""Retrospective row-budget diagnostics on each incompatible full envelope.

The event is hitting any residual > tau+epsilon in absolute value. A hit
certifies incompatibility. A miss does not certify feasibility. Sampling
policies never receive unseen targets. Model-level summaries are descriptive.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import argparse, json, csv
from fractions import Fraction as F
from math import comb
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.spatial.distance import cdist
if __package__:from .cascade import residual, model, _fvec, savecsv
else:from cascade import residual, model, _fvec, savecsv

B=512
SEED=140215
PERCENT=(1,5,10,25,50)
KEYS=('uniform','stratified','consecutive','systematic','leverage','pilot_floor','adaptive_mc','uniform_mc','paired_gain')

def uniform(n,m,k):
    return 1-F(comb(n-k,m),comb(n,m))

def stratified(bad,m):
    n=len(bad)
    groups=np.array_split(bad,min(6,n))
    sizes=np.array(list(map(len,groups)))
    draws=(sizes*m)//n
    rem=m-int(draws.sum())
    draws[np.argsort(-(sizes*m%n),kind='stable')[:rem]]+=1
    assert sum(draws)==m
    nohit=F(1)
    for g,w in zip(groups,draws):nohit*=1-uniform(len(g),int(w),int(g.sum()))
    return 1-nohit

def consecutive(bad,m):
    c=np.r_[0,np.cumsum(bad)]
    return F(int((c[m:]>c[:-m]).sum()),len(bad)-m+1)

def systematic(bad,m):
    n=len(bad)
    offsets=np.arange(m)*n//m
    return F(int(bad[(offsets[None,:]+np.arange(n)[:,None])%n].any(axis=1).sum()),n)

def leverage(P,Q):
    H=P.T@P/len(P)+.001*np.eye(P.shape[1])
    score=(np.linalg.solve(H,Q.T).T*Q).sum(axis=1)
    return np.argsort(-score,kind='stable')

def pilot_follow(Q,pilot,m,observe):
    """Select neighbors of largest |residual| seen in the pilot.

    Input Q is the fixed model design. Only the oracle can expose targets,
    and is called once with exactly the already selected pilot positions.
    """
    deviations=observe(pilot)
    centre=pilot[np.arange(len(pilot)),deviations.argmax(axis=1)]
    distance=cdist(Q[centre],Q,metric='sqeuclidean')
    np.put_along_axis(distance,pilot,np.inf,axis=1)
    follow=np.argsort(distance,axis=1,kind='stable')[:,:m-pilot.shape[1]]
    ans=np.column_stack([pilot,follow])
    assert (np.diff(np.sort(ans,axis=1),axis=1)>0).all()
    return ans

def designs(z,deviation,k):
    n=len(deviation)
    rank=leverage(z['P'],z['Q'])
    # Independent substreams across model cases, common draws across envelopes.
    rng=np.random.default_rng([SEED,k])
    perm=np.asarray([rng.permutation(n) for _ in range(B)])
    for pct in PERCENT:
        m=(pct*n+99)//100
        h=(m+1)//2
        pilot=perm[:,:h]
        follow=pilot_follow(z['Q'],pilot,m,lambda ix:deviation[ix])
        yield pct,m,h,rank[:m],perm[:,:m],follow

def scores(bad,m,h,rank,srs,adaptive):
    n=len(bad);k=int(bad.sum())
    y=bad[adaptive].any(axis=1).astype(int)
    x=bad[srs].any(axis=1).astype(int)
    diff=y-x
    return dict(n=n,m=m,singletons=k,uniform=float(uniform(n,m,k)),
        stratified=float(stratified(bad,m)),consecutive=float(consecutive(bad,m)),
        systematic=float(systematic(bad,m)),leverage=int(bad[rank].any()),
        pilot_floor=float(uniform(n,h,k)),adaptive_mc=float(y.mean()),uniform_mc=float(x.mean()),
        paired_gain=float(diff.mean()),paired_mc_se=float(diff.std(ddof=1)/np.sqrt(B)),
        adaptive_only=int((diff==1).sum()),uniform_only=int((diff==-1).sum()))

def aggregate(data):
    summary={}
    for dom in ['all']+sorted({x['domain'] for x in data}):
        stats={}
        for pct in PERCENT:
            a=[x for x in data if x['percent']==pct and (dom=='all' or dom==x['domain'])]
            if not a:continue
            cases={x['case'] for x in a}
            # Two envelopes share the same random pilots. Bound their covariance
            # using Cauchy-Schwarz before aggregating independent case streams.
            upper=np.sqrt(sum(sum(x['paired_mc_se'] for x in a if x['case']==c)**2 for c in cases))/len(a)
            stats[str(pct)]=dict(envelopes=len(a),models=len(cases),positive=sum(x['paired_gain']>0 for x in a),
                negative=sum(x['paired_gain']<0 for x in a),mc_se_proxy=float(upper),
                **{v:float(np.mean([x[v] for x in a])) for v in KEYS})
        summary[dom]=stats
    return summary

def run(root,verify):
    files=sorted((root/'audits').glob('*.json'));assert len(files)==45
    data=[]
    for k,f in enumerate(files):
        z=dict(np.load(f.with_suffix('.npz')))
        d=json.loads(f.read_text())['report']
        states=d['states']['full']['gates']
        if 'EMPTY' not in states:continue
        m=model(z,np.arange(len(z['a'])))
        dev=np.array(list(map(abs,_fvec(residual(m)))),dtype=object)
        for pct,budget,h,rank,srs,adaptive in designs(z,dev,k):
            for j,t in enumerate(d['tau']):
                if states[j]!='EMPTY':continue
                bad=dev>F(str(t))+F('.05')
                data.append(dict(case=f.stem,domain=d['domain'],envelope=('q95','maximum')[j],
                    percent=pct,**scores(bad,budget,h,rank,srs,adaptive)))
    stat=dict(event='at least one |r|>tau+0.05 in a sample, conditional on full incompatibility',
              replications=B,seed=SEED,results=aggregate(data))
    if verify:
        import csv
        assert stat==json.loads((root/'sampling_summary.json').read_text())
        with (root/'sampling_cases.csv').open(newline='') as h:
            assert list(csv.DictReader(h))==[{k:str(v) for k,v in x.items()} for x in data]
        print('Deterministic sampling replay passed.')
    else:
        savecsv(root/'sampling_cases.csv',data)
        (root/'sampling_summary.json').write_text(json.dumps(stat,indent=2))
    print(json.dumps(stat['results']['all']['10'],indent=2))

def pilot_counts(Q,dev,bad):
    """Retrospective geometry of the first bad neighbor of each possible center.

    Every center counted here must itself be good. Distinct absolute residuals
    make the maximal pilot row unique. Evaluation uses stored audit outcomes,
    never as input to the acquisition oracle in pilot_follow.
    """
    assert len(set(dev))==len(dev), 'This formula requires unique absolute residuals.'
    if not bad.any():return None
    good=np.flatnonzero(~bad);bad_ix=np.flatnonzero(bad)
    if not len(good):return []
    order=np.argsort(dev[good],kind='stable')
    rank=np.argsort(order)
    D=cdist(Q[good],Q,metric='sqeuclidean')
    D[np.arange(len(good)),good]=np.inf
    nearest=bad_ix[D[:,bad_ix].argmin(axis=1)]
    d=D[np.arange(len(good)),nearest,None]
    precede=(D[:,good]<d)|((D[:,good]==d)&(good[None,:]<nearest[:,None]))
    earlier=rank[None,:]<rank[:,None]
    return [(int(a),int(b),int(c)) for a,b,c in zip(rank,precede.sum(axis=1),(precede&earlier).sum(axis=1))]

def pilot_probability(n,m,h,counts):
    """Exact mandatory-hit probability by counting pilot subsets that miss."""
    if counts is None:return F(0)
    miss=0
    for a,b,c in counts:
        # Choose h-1 lower-deviation pilot companions, at most b-(m-h)
        # of whom may precede the nearest mandatory row in the distance list.
        lo=max(0,h-1-a+c)
        cap=min(c,h-1)
        hi=min(cap,b-(m-h))
        if hi<lo:continue
        if hi==cap:
            miss+=comb(a,h-1)
        else:
            miss+=sum(comb(c,j)*comb(a-c,h-1-j) for j in range(lo,hi+1))
    p=1-F(miss,comb(n,h))
    assert 0<=p<=1
    return p

def exact_run(root,verify):
    with (root/'sampling_cases.csv').open(newline='') as f:
        ref={(a['case'],a['envelope'],int(a['percent'])):a for a in csv.DictReader(f)}
    rows=[]
    for f in sorted((root/'audits').glob('*.json')):
        z=dict(np.load(f.with_suffix('.npz')));n=len(z['a'])
        d=json.loads(f.read_text())['report']
        dev=np.array(list(map(abs,_fvec(residual(model(z,np.arange(n)))))),dtype=object)
        for j,label in enumerate(('q95','maximum')):
            if d['states']['full']['gates'][j]!='EMPTY':continue
            bad=dev>F(str(d['tau'][j]))+F('.05')
            counts=pilot_counts(z['Q'],dev,bad)
            for pct in PERCENT:
                m=(n*pct+99)//100
                p=pilot_probability(n,m,(m+1)//2,counts)
                q=uniform(n,m,int(bad.sum()))
                r=ref[f.stem,label,pct]
                assert int(r['m'])==m and float(q)==float(r['uniform'])
                assert float(p)>=float(r['pilot_floor'])
                rows.append(dict(case=f.stem,domain=d['domain'],envelope=label,percent=pct,
                  adaptive_fraction=str(p),adaptive=float(p),uniform=float(q),gain=float(p-q),
                  mc_error=float(r['adaptive_mc'])-float(p)))
    assert len(rows)==len(ref)
    report={}
    for dom in ['all']+sorted(set(x['domain'] for x in rows)):
        report[dom]={}
        for pct in PERCENT:
            a=[x for x in rows if x['percent']==pct and (dom=='all' or x['domain']==dom)]
            avg=lambda k:float(np.mean([x[k] for x in a]))
            report[dom][str(pct)]=dict(cases=len(a),adaptive=avg('adaptive'),uniform=avg('uniform'),
                gain=avg('gain'),mc_error=avg('mc_error'),positive=sum(x['gain']>0 for x in a),
                negative=sum(x['gain']<0 for x in a))
    if verify:
        assert report==json.loads((root/'sampling_exact_summary.json').read_text())
        with (root/'sampling_exact.csv').open(newline='') as h:
            assert list(csv.DictReader(h))==[{k:str(v) for k,v in x.items()} for x in rows]
        print('Exact pilot count replay passed.')
    else:
        savecsv(root/'sampling_exact.csv',rows)
        (root/'sampling_exact_summary.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report['all'],indent=2))

def self_test():
    for n in (5,7):
        bad=np.arange(n)%4==1
        for m in range(1,n+1):
            allsets=list(combinations(range(n),m))
            assert uniform(n,m,int(bad.sum()))==F(sum(bad[list(a)].any() for a in allsets),len(allsets))
            assert consecutive(bad,m)==F(sum(bad[i:i+m].any() for i in range(n-m+1)),n-m+1)
            assert systematic(bad,m)==F(sum(any(bad[(i+j*n//m)%n] for j in range(m)) for i in range(n)),n)
            assert 0<=stratified(bad,m)<=1
    for n in (5,8):
        Q=(np.arange(n)%3)[:,None] # tied distances
        dev=np.roll(np.arange(n),2)
        for k in range(n+1):
            bad=dev>=n-k
            counts=pilot_counts(Q,dev,bad)
            for m in range(1,n+1):
                h=(m+1)//2
                pilots=np.array(list(combinations(range(n),h)))
                samples=pilot_follow(Q,pilots,m,lambda ix:dev[ix])
                assert pilot_probability(n,m,h,counts)==F(int(bad[samples].any(axis=1).sum()),len(pilots))
    pilots=np.array([[0,2],[3,1]])
    calls=[]
    def oracle(p):
        calls.append(True);assert np.array_equal(p,pilots)
        return np.array([[1,2],[5,4]])
    ans=pilot_follow(np.arange(4)[:,None],pilots,3,oracle)
    assert len(calls)==1 and np.array_equal(ans,np.array([[0,2,1],[3,1,2]]))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable Python assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--verify',action='store_true')
    p.add_argument('--exact',action='store_true',help='Count pilot subsets exactly after the Monte Carlo run')
    args=p.parse_args()
    self_test()
    (exact_run if args.exact else run)(args.root,args.verify)
