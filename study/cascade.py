"""Gate-only paired benchmark, omission bounds and joint-only diagnostic.

Run from the repository root with PYTHONPATH=.  No refit, no sign optimization.
Inputs: OUT/audits/*.npz and their JSON reports.  Use --verify to replay exact
threshold and compressed-support evidence without calling a solver.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import argparse, csv, gzip, json, platform, time
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import numpy as np
import scipy
from mcsa import Model, verify_certificate
from mcsa.core import _Exact, _dyad, _add, _mul, _max, _fvec, _cert, _solve
from mcsa.core_sampling import packing_lower, union_coverage, contiguous_coverage

EPS=(F('.05'),F('.1'),F('.25'))
ETA=F('.01')
EMPTY='EMPTY'
YES='NONEMPTY'
WAIT='UNRESOLVED'

def model(z,ix):
    ix=np.array(ix,dtype=int)
    return Model(z['P'],z['Q'][ix],z['b'],z['y'],z['a'][ix],.001)

def residual(m):
    return _add(_mul(_dyad(m.Q),_dyad(m.beta)),_dyad(m.a),True)

def bracket(c):
    return F(c['lower_exact']),F(c['upper_exact'])

def screen(r,t,e):
    return YES if r<=t else EMPTY if r>t+e else WAIT

def decision(c,t):
    l,u=bracket(c)
    return YES if u<=t else EMPTY if l>t else WAIT

def solve(m,e):
    return _solve(_Exact(m,e,ETA),'threshold')['certificate']

def checked(m,e,c):
    assert c['kind']=='threshold' and c['tau'] is None and c['j'] is None
    assert F(c['epsilon'])==e and F(c['eta'])==ETA
    assert verify_certificate(m,c)
    return c

def gates(m,e,ts,staged):
    states=[WAIT]*len(ts)
    if staged:
        r=_max(residual(m))
        states=[screen(r,t,e) for t in ts]
    c=None
    if WAIT in states:
        c=solve(m,e) # includes the exact verifier
        states=[decision(c,t) if v==WAIT else v for v,t in zip(states,ts)]
    return states,c

def timed(m,e,ts,first):
    out={}
    for staged in (first,not first):
        t=time.perf_counter_ns()
        states,c=gates(m,e,ts,staged)
        clock=time.perf_counter_ns()-t
        out[staged]=(states,c,clock)
    assert out[True][0]==out[False][0]
    if out[True][1] is not None: assert out[True][1]==out[False][1]
    return out[False][1],[out[False][2],out[True][2]]

def compress(z,ix,c,t):
    """Reindex the positive support of the four audit blocks of the dual."""
    n=len(z['P']); m=len(ix)
    # The elementary R-epsilon bound may itself suffice.
    r=list(map(abs,_fvec(residual(model(z,ix)))))
    if max(r)>t+F(c['epsilon']):
        return dict(rows=[int(ix[r.index(max(r))])],certificate=None)
    active=sorted({(i-2*n)%m for i,w in c['dual']['mu'] if i>=2*n and F(w)>0})
    assert active
    rows=[int(ix[i]) for i in active]
    idx={j:i for i,j in enumerate(active)}
    mu=[]
    for i,w in c['dual']['mu']:
        if not F(w):continue
        if i<2*n:j=i
        else:
            block,col=divmod(i-2*n,m)
            j=2*n+block*len(rows)+idx[col]
        mu.append([j,w])
    dual={**c['dual'],'mu':mu}
    sub=model(z,rows); ex=_Exact(sub,F(c['epsilon']),F(c['eta']))
    l,u=_cert(ex,'threshold',None,None,np.array(c['delta']),dual)
    cc={**c,'model_sha256':sub.fingerprint(),'dual':dual,'lower_exact':str(l),'upper_exact':str(u)}
    assert l>t
    return dict(rows=rows,certificate=cc)

def check_support(z,e,t,s,allowed):
    rows=s['rows']
    assert rows and len(set(rows))==len(rows) and set(rows)<=set(allowed)
    if s['certificate'] is None:
        assert len(rows)==1 and _max(residual(model(z,rows)))>t+e
    else:
        assert decision(checked(model(z,rows),e,s['certificate']),t)==EMPTY

def omission(z,r,t,e,old):
    """Deletions remove both constraints of a row. This is not a cleaning rule."""
    must=[i for i,a in enumerate(r) if a>t+e]
    rest=[i for i,a in enumerate(r) if a<=t+e]
    hi=sum(a>t for a in r);lo=len(must)
    evidence={'mandatory':must,'remainder':None,'extra':None}
    if lo<hi:
        m=model(z,rest)
        c=solve(m,e) if old is None else old['remainder']
        checked(m,e,c)
        evidence['remainder']=c
        if decision(c,t)==YES:hi=lo
        elif decision(c,t)==EMPTY:
            core=compress(z,rest,c,t) if old is None else old['extra']
            check_support(z,e,t,core,rest)
            evidence['extra']=core
            lo+=1 # extra disjoint from the mandatory singletons
    assert lo<=hi
    if old is not None:assert evidence==old
    return evidence,dict(mandatory=len(must),nominal=sum(a>t for a in r),
                         lower=lo,upper=hi,extra=int(evidence['extra'] is not None))

def joint(z,r,e,c,old):
    """Enclose max(single-row optima) and isolate posterior joint-only gaps.

    Row subsets retain P, ridge and only the subset's Q perturbation bounds.
    """
    n=len(r);full=list(range(n))
    lo,hi=bracket(c)
    low=max(F(0),max(r)-e); high=F(0)
    singles=[]
    if hi-low>F('1e-8'):
        for i in sorted(full,key=lambda i:-r[i]):
            if r[i]<=low:
                high=max(high,r[i])
                break
            m=model(z,[i])
            s=solve(m,e) if old is None else old['singles'][len(singles)][1]
            checked(m,e,s); singles.append([i,s])
            a,b=bracket(s);low=max(low,a);high=max(high,b)
    else: high=hi # monotone containment
    high=min(high,hi)
    assert low<=high
    gap=max(F(0),lo-high)
    tau=(lo+high)/2 if gap else None
    cores=[]
    if gap:
        if old is None:
            cores=[compress(z,full,c,tau)]
            # Leave one support position out. Bound the exploratory work.
            tested=set()
            while len(cores)<6 and len(tested)<16:
                candidates=sorted(set().union(*(v['rows'] for v in cores))-tested)
                if not candidates:break
                j=candidates[0];tested.add(j)
                ix=full[:j]+full[j+1:]
                alt=solve(model(z,ix),e)
                if decision(alt,tau)==EMPTY:
                    s=compress(z,ix,alt,tau)
                    if s not in cores and all(v['rows']!=s['rows'] for v in cores):cores.append(s)
        else:cores=old['cores']
        assert cores and len(cores)<=6
        for v in cores:
            check_support(z,e,tau,v,full)
            assert len(v['rows'])>=2
    evidence=dict(singles=singles,cores=cores,tau=str(tau) if gap else None,
                  lower_single=str(low),upper_single=str(high))
    if old is not None:assert evidence==old
    supports=[s['rows'] for s in cores]
    # Maximum disjoint subfamily among the returned supports.
    packs=[p for k in range(len(cores)+1) for p in combinations(range(len(cores)),k)
           if len(set().union(*(supports[i] for i in p)))==sum(len(supports[i]) for i in p)]
    weights=[int(i in packs[-1]) for i in range(len(cores))]
    bound=packing_lower(n,supports,weights)
    m=(n+9)//10
    return evidence,dict(full_lower=float(lo),full_upper=float(hi),single_lower=float(low),single_upper=float(high),
        gap_lower=float(gap),gap_upper=float(hi-low),tau_probe=float(tau) if gap else None,
        solves=len(singles),supports=len(cores),smallest=min(map(len,supports),default=None),packing=bound,
        srs10=float(union_coverage(n,m,supports)),window10=float(contiguous_coverage(n,m,supports)))

def savecsv(p,rows):
    with p.open('w',newline='') as h:
        wr=csv.DictWriter(h,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)

def summary(rows,repairs,zones):
    out={}
    for e in EPS:
        a=[x for x in rows if x['epsilon']==float(e)]
        j=[x for x in zones if x['epsilon']==float(e)]
        tot=np.sum([x['timing_ns'] for x in a],axis=0)/1e9
        fields=lambda key:sum(x[key] for x in a)
        out[str(float(e))]=dict(decisions=2*len(a),early_empty=fields('early_empty'),
            early_nonempty=fields('early_nonempty'),deferred=fields('deferred'),fallback_solves=fields('fallback'),
            final_empty=fields('empty'),unresolved=fields('unresolved'),
            always_s=tot[:,0].tolist(),cascade_s=tot[:,1].tolist(),
            paired_ratio=float(np.median(tot[:,0]/tot[:,1])),
            joint_zones=sum(bool(x['supports']) for x in j),max_gap_lower=max(x['gap_lower'] for x in j),
            max_gap_upper=max(x['gap_upper'] for x in j),multiple=sum(x['supports']>1 for x in j))
    out['repair_05']=dict(cases=len(repairs),mandatory=sum(x['mandatory'] for x in repairs),
        at_least_one=sum(x['mandatory']>0 for x in repairs),at_least_two=sum(x['mandatory']>=2 for x in repairs),
        extra=sum(x['extra'] for x in repairs),exact=sum(x['lower']==x['upper'] for x in repairs),
        min_deletions_lower=sum(x['lower'] for x in repairs),min_deletions_upper=sum(x['upper'] for x in repairs))
    return out

def run(root,verify=False,smoke=False):
    files=sorted((root/'audits').glob('*.json'))
    if smoke:files=files[:2]
    else:assert len(files)==45
    save=root/'cascade_evidence.json.gz'
    db=json.load(gzip.open(save,'rt')) if verify else {}
    rows=[];repairs=[];zones=[]
    for k,f in enumerate(files):
        z=dict(np.load(f.with_suffix('.npz')))
        d=json.loads(f.read_text())['report']
        ts=list(map(lambda x:F(str(x)),d['tau']))
        db.setdefault(f.stem,{})
        for name,ix in [('grid',z['grid']),('full',np.arange(len(z['a'])))]:
            m=model(z,ix)
            r=list(map(abs,_fvec(residual(m))))
            if not k and name=='grid' and not verify:gates(m,EPS[0],ts,False)
            for i,e in enumerate(EPS):
                key=name+'_'+str(e)
                orig=db[f.stem].get(key)
                if verify:
                    c=orig['certificate'];times=orig['times']
                else:
                    times=[]
                    for a in range(3 if i==0 else 1):
                        c,tm=timed(m,e,ts,bool((k+a+i+(name=='grid'))%2))
                        times.append(tm)
                checked(m,e,c)
                pre=[screen(max(r),t,e) for t in ts]
                final=[decision(c,t) for t in ts]
                assert all(x==WAIT or x==y for x,y in zip(pre,final))
                if not i:assert d['states'][name]['gates']==final
                entry=dict(certificate=c,times=times,tau=list(map(str,ts)),pre=pre,final=final)
                rows.append(dict(case=f.stem,scope=name,epsilon=float(e),early_empty=pre.count(EMPTY),
                     early_nonempty=pre.count(YES),deferred=pre.count(WAIT),fallback=int(WAIT in pre),
                     empty=final.count(EMPTY),unresolved=final.count(WAIT),q95=final[0],maximum=final[1],timing_ns=times))
                if name=='full':
                    entry['joint'],probe=joint(z,r,e,c,orig['joint'] if verify else None)
                    zones.append(dict(case=f.stem,epsilon=float(e),**probe))
                    if not i:
                        for j,t in enumerate(ts):
                            if final[j]!=EMPTY:continue
                            label=('q95','maximum')[j]
                            entry[label],stats=omission(z,r,t,e,orig[label] if verify else None)
                            repairs.append(dict(case=f.stem,envelope=label,tau=float(t),**stats))
                if verify:assert entry==orig
                else:db[f.stem][key]=entry
        print(k+1,f.stem,flush=True)
    stat=summary(rows,repairs,zones)
    if verify:
        assert stat==json.loads((root/'cascade_summary.json').read_text())['totals']
        for name,data in [('cascade_cases',rows),('cores_omissions',repairs),('cores_joint',zones)]:
            with (root/(name+'.csv')).open(newline='') as fh:
                assert list(csv.DictReader(fh))==[{k:'' if v is None else str(v) for k,v in row.items()} for row in data]
        print('Replay passed. Historical clock readings are not cryptographically attested.')
    elif not smoke:
        with gzip.open(save,'wt') as h:json.dump(db,h)
        savecsv(root/'cascade_cases.csv',rows);savecsv(root/'cores_omissions.csv',repairs);savecsv(root/'cores_joint.csv',zones)
        (root/'cascade_summary.json').write_text(json.dumps(dict(totals=stat,
            software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,machine=platform.machine())),indent=2))
    print(json.dumps(stat,indent=2))
def self_test():
    e=F('.05'); t=F(2)
    assert [screen(v,t,e) for v in (t,t+e,t+2*e)]==[YES,WAIT,EMPTY]
    z=dict(P=np.ones((1,1)),Q=np.ones((2,1)),b=np.zeros(1),y=np.ones(1),a=np.array([-1.,1.]))
    m=model(z,[0,1])
    ev,row=joint(z,[F(1)]*2,e,solve(m,e),None)
    assert row['supports']==1 and row['smallest']==2 and row['gap_lower']>0
    joint(z,[F(1)]*2,e,solve(m,e),ev)
    print('Endpoint and two-row support checks passed.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--verify',action='store_true')
    p.add_argument('--smoke',action='store_true')
    args=p.parse_args()
    if not __debug__:raise RuntimeError('Do not disable Python assertions.')
    if hasattr(os,'sched_setaffinity'):os.sched_setaffinity(0,{max(os.sched_getaffinity(0))})
    if args.smoke:self_test()
    run(args.root,args.verify,args.smoke)
