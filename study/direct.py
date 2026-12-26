"""Floating-point conic comparator for the 45 primary full-record problems.

Install clarabel==0.11.1, numpy and scipy. Run with the results directory
as the only positional argument. Add --losses-only for finite, nontrivial
signed losses whose certificates contain a new dual. This script does not import MCSA. It solves
each direct problem from the archived matrices using the original (uncompressed)
residual vector in a single second-order cone. No certificate is supplied as
a starting point. The tolerances affect only this comparator.
"""
import argparse, csv, json, time, statistics
from collections import Counter
from fractions import Fraction
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import clarabel as cl

TOL=1e-6  # prespecified absolute tolerance for descriptive bracket comparison, SD units
EPS=.05
ETA=.01
RIDGE=.001

def socp(P,y,Q,a,b,contrast=None,tau=None,loss=None):
    start=time.perf_counter()
    n,p=P.shape
    # z=d for signed effect minimization, z=(d,t) for the epigraph problem.
    threshold=contrast is None
    k=p+int(threshold)
    zdim=np.eye(k)[:p]
    cap=np.vstack((P,-P,Q,-Q))@zdim
    h=np.full(len(cap),EPS)
    v=Q@b-a
    R=np.vstack((Q,-Q))@zdim
    rh=np.r_[-v,v]
    if threshold:
        R[:,-1]=-1.
        objective=np.eye(k)[-1]
        constant=0.
    else:
        rh+=tau
        objective=contrast
        constant=float(contrast@b)
    if loss is not None:
        if not threshold:raise ValueError('loss requires an epigraph')
        # Direct signed halfspace on the floating-point contrast. No reuse
        # of the supplied dual or primal point and no rounding relaxation.
        R=np.vstack((R,np.r_[loss,0.]))
        rh=np.r_[rh,-float(loss@b)]
    lin=np.vstack((cap,R))
    # In standard form A z + s = rhs, s in Q. Here s contains the
    # constant radius, prediction residuals and penalized coefficients.
    E=np.vstack((P/np.sqrt(n), np.sqrt(RIDGE)*np.eye(p)))
    r=np.r_[(P@b-y)/np.sqrt(n),np.sqrt(RIDGE)*b]
    radius=np.sqrt(1+ETA)*np.linalg.norm(r)
    A=sp.csc_matrix(np.vstack((lin,np.zeros((1,k)),-E@zdim)))
    rhs=np.r_[h,rh,radius,r]
    cones=[cl.NonnegativeConeT(len(lin)),cl.SecondOrderConeT(len(r)+1)]
    cfg=cl.DefaultSettings()
    cfg.verbose=False
    cfg.max_threads=1
    cfg.tol_gap_abs=cfg.tol_gap_rel=cfg.tol_feas=1e-9
    solver=cl.DefaultSolver(sp.csc_matrix((k,k)),objective,A,rhs,cones,cfg)
    sol=solver.solve()
    seconds=time.perf_counter()-start
    z=np.asarray(sol.x)
    raw=float(sol.obj_val)+constant
    t=z[-1] if threshold else tau
    d=z[:p]
    max_violation=max(0.,float(np.max(np.abs(P@d)))-EPS,
                      float(np.max(np.abs(Q@d)))-EPS,
                      float(np.linalg.norm(r+E@d)-radius),
                      float(np.max(np.abs(v+Q@d)))-t)
    if loss is not None:max_violation=max(max_violation,float(loss@(b+d)))
    if not np.isfinite(z).all() or not np.isfinite(raw):raise ArithmeticError('nonfinite direct answer')
    return dict(solver_status=str(sol.status),seconds=seconds,
                solver_seconds=sol.solve_time,iterations=sol.iterations,
                objective=raw,positive_constraint_violation=max_violation)

def run(path):
    data=json.loads(path.read_text())
    z=np.load(path.with_suffix('.npz'))
    r=data['report']
    args=[z[key] for key in ['P','y','Q','a','b']]
    rows=[]
    def add(kind,feature,ans,lo,hi,claimed=''):
        x=ans['objective']
        dist=max(0.,lo-x,x-hi)
        rows.append(dict(case=path.stem,kind=kind,feature=feature,**ans,
                         certified_lower=lo,certified_upper=hi,
                         distance_to_bracket=dist,within_tolerance=dist<=TOL,
                         reference_status=claimed))
    g=r['states']['full']
    f=socp(*args)
    add('threshold','',f,g['threshold_lower'],g['threshold_upper'])
    compared=0
    mismatch=0
    if f['solver_status'] in ['Solved','AlmostSolved']:
        for threshold,truth in zip(r['tau'],g['gates']):
            if truth=='UNRESOLVED':
                continue
            compared+=1
            mismatch+=int(('NONEMPTY' if f['objective']<=threshold else 'EMPTY')!=truth)
    rows[0].update(gates_compared=compared,gate_mismatches=mismatch)
    for q in data['certificates']:
        if q['scope']!='full' or q['kind']!='effect':continue
        ef=q['result']
        if 'min_certificate' not in ef:continue
        c=(np.asarray(q['phi1'])-np.asarray(q['phi0']))/q['h']
        lo=socp(*args,contrast=c,tau=q['tau'])
        hi=socp(*args,contrast=-c,tau=q['tau'])
        hi['objective']=-hi['objective']
        # For nonzero rounding error these intervals include the error in
        # mapping each rounded objective back to its represented endpoint ratio.
        add('minimum',q['feature'],lo,ef['lower'],ef['min_witness_upper'],ef['status'])
        add('maximum',q['feature'],hi,ef['max_witness_lower'],ef['upper'],ef['status'])
    return rows

def summary(rows):
    return dict(count=len(rows),status=dict(Counter(r['solver_status'] for r in rows)),
                median_wall_seconds=statistics.median(r['seconds'] for r in rows),
                median_solver_seconds=statistics.median(r['solver_seconds'] for r in rows),
                sum_wall_seconds=sum(r['seconds'] for r in rows),
                max_positive_violation=max(r['positive_constraint_violation'] for r in rows),
                max_distance_to_bracket=max(r['distance_to_bracket'] for r in rows),
                outside_exact_bracket=sum(r['distance_to_bracket']>0. for r in rows),
                outside_tolerance=sum(not r['within_tolerance'] for r in rows))

def losses(root,paths,out):
    rows=[]
    for path in paths:
        z=np.load(path.with_suffix('.npz'))
        args=[z[key] for key in ['P','y','Q','a','b']]
        windows=json.loads((root/'windows'/path.name).read_text())
        for q in windows:
            for s,record in q.get('loss',{}).items():
                if record['kind']!='finite' or record['dual'] is None:continue
                c=int(s)*(np.asarray(q['phi1'])-np.asarray(q['phi0']))/q['h']
                ans=socp(*args,loss=c)
                lo,hi=Fraction(record['lower_exact']),Fraction(record['upper_exact'])
                x=Fraction(ans['objective'])
                dist=float(max(0,lo-x,x-hi))
                rows.append(dict(case=path.stem,feature=q['feature'],anchor=q['anchor_type'],
                                 h=q['h'],sign=s,**ans,certified_lower=float(lo),
                                 certified_upper=float(hi),distance_to_bracket=dist,within_tolerance=dist<=TOL))
    with out.with_suffix('.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    report=dict(solver='Clarabel',version=cl.__version__,comparison_absolute_tolerance=TOL,
                comparison='Floating-point loss threshold vs rational certificate bounds, only finite loss rows with a dual.',
                losses=summary(rows))
    out.with_suffix('.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--prefix',default='direct')
    parser.add_argument('--losses-only',action='store_true')
    parser.add_argument('--expect',type=int,default=45)
    options=parser.parse_args()
    files=sorted((options.root/'audits').glob('*.json'))
    if len(files)!=options.expect:raise ValueError(f'Found {len(files)} cases')
    if options.losses_only:
        losses(options.root,files,options.root/(options.prefix+'_loss'))
        raise SystemExit(0)
    rows=[entry for path in files for entry in run(path)]
    out=options.root/options.prefix
    with out.with_suffix('.csv').open('w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    report=dict(solver='Clarabel',version=cl.__version__,comparison_absolute_tolerance=TOL,
                wall_timing='single run, includes problem assembly and solver setup, excludes reading and comparison',
                thresholds=summary([x for x in rows if x['kind']=='threshold']),
                extrema=summary([x for x in rows if x['kind']!='threshold']),
                total_gates_compared=sum(x.get('gates_compared',0) for x in rows),
                gate_mismatches=sum(x.get('gate_mismatches',0) for x in rows))
    out.with_suffix('.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2))
