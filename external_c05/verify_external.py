"""Solver-free audit of archived C05 results against represented model arrays."""
import json,argparse
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from mcsa import Model,verify_certificate
from mcsa.row_bound import verify_pairwise_bound
from mcsa.budget_ceiling import verify_ceiling

def gate(c,tau):
    lo,hi=F(c['lower_exact']),F(c['upper_exact'])
    return 'NONEMPTY' if hi<=tau else ('EMPTY' if lo>tau else 'UNRESOLVED')
def sign(c,b):
    l,u=F(c['lower_exact']),F(c['upper_exact'])
    return 'PROTECTED' if l>0 else ('REVERSIBLE' if u<=-F('0.001')*abs(F(float(b))) else 'UNRESOLVED')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    count=0;ceilings=0;records=[]
    for p in sorted(a.out.glob('model_*.npz')):
        lab=p.stem.removeprefix('model_');z=np.load(p);m=Model(z['P'],z['Q'],z['beta'],z['y'],z['a'],float(z['lam']));tau=F(float(z['tau']))
        x=json.loads((a.out/f'cert_{lab}.json').read_text());gcentral=None
        for g in x['gates']:
            c=g['certificate'];pc=g['pair_certificate'];assert verify_certificate(m,c) and verify_pairwise_bound(m,pc)
            assert F(pc['lower_exact'])<=F(c['upper_exact']);assert gate(c,tau)==g['row']['status'];count+=2
            if F(c['epsilon'])==F('.05'):gcentral=gate(c,tau)
        for s in x['signs']:
            for typ in ('prediction','joint'):
                v=s[typ];q=v.get('certificate')
                if typ=='joint' and gcentral=='EMPTY':assert v['status']=='WITHHELD' and q is None;continue
                if q is None:assert v['status']=='UNRESOLVED';continue
                assert verify_certificate(m,q);assert sign(q,m.beta[s['j']])==v['status'];count+=1
        sat=json.loads((a.out/f'saturation_{lab}.json').read_text())
        f=sat['saturated'];E=F(f['ceiling']);assert verify_ceiling(m,.01,E);ceilings+=1
        assert F(f['threshold_certificate']['epsilon'])==E
        for t in [f]+sat['tests']:
            c=t['threshold_certificate'];assert verify_certificate(m,c);assert gate(c,tau)==t['status'];count+=1
        if sat['repair_bracket']:
            L,U=map(F,sat['repair_bracket']);lookup={F(t['threshold_certificate']['epsilon']):t['status'] for t in [f]+sat['tests']}
            assert (L==F('.1') and sat['prior_eps_point1']=='EMPTY') or lookup[L]=='EMPTY'
            assert lookup[U]=='NONEMPTY' and L<U
        print('VERIFIED',lab,flush=True)
    assert count==219 and ceilings==9,(count,ceilings)
    print('PASS',count,'certificate replays;',ceilings,'saturation ceiling checks')
if __name__=='__main__':main()
