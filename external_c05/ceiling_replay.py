"""Exploratory all-fold ridge-only saturation study, with exact budget sufficiency."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from mcsa import Model,compatibility_margin,verify_certificate
from mcsa.budget_ceiling import prediction_ceiling,verify_ceiling
def task(p):
    z=np.load(p);m=Model(z['P'],z['Q'],z['beta'],z['y'],z['a'],float(z['lam']));tau=F(float(z['tau']));eta=.01
    C=prediction_ceiling(m,eta);assert verify_ceiling(m,eta,C)
    # integer upper ceiling to make portable exact decimal.
    E=F(-(-C.numerator//C.denominator));assert verify_ceiling(m,eta,E)
    f=compatibility_margin(m,E,eta,tau);assert verify_certificate(m,f['threshold_certificate'])
    f.update(model=p.stem,ceiling=str(E),ceiling_exact=str(C),tau=float(tau),scope="ridge-only saturation")
    tested=[f]
    # For a previously empty fold with feasible saturation, bracket repair budget.
    old=json.loads((p.parent/('cert_'+p.stem.removeprefix('model_')+'.json')).read_text())['gates'][-1]['row']['status']
    lo=F('0.1');hi=E;repair=None
    if old=='EMPTY' and f['status']=='NONEMPTY':
        for _ in range(12):
            q=(lo+hi)/2
            t=compatibility_margin(m,q,eta,tau);assert verify_certificate(m,t['threshold_certificate'])
            t['tested_epsilon']=str(q);tested.append(t)
            if t['status']=='NONEMPTY':hi=q
            elif t['status']=='EMPTY':lo=q
            else:break
        repair=[str(lo),str(hi)]
    record=dict(saturated=f,prior_eps_point1=old,repair_bracket=repair,tests=tested[1:])
    (p.parent/('saturation_'+p.stem.removeprefix('model_')+'.json')).write_text(json.dumps(record,indent=2,allow_nan=False))
    print(p.stem,'ceiling',E,f['status'],f['tau_star_lower'],f['tau_star_upper'],'tau',float(tau),'repair',repair,flush=True)
    return dict(model=p.stem,ceiling=float(E),status=f['status'],tau=float(tau),lower=f['tau_star_lower'],upper=f['tau_star_upper'],repair_lo=None if repair is None else float(F(repair[0])),repair_hi=None if repair is None else float(F(repair[1])),replays=len(tested))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    with ProcessPoolExecutor(max_workers=5) as ex:rows=list(ex.map(task,sorted(args.out.glob('model_*.npz'))))
    pd.DataFrame(rows).to_csv(args.out/'saturation.csv',index=False)
