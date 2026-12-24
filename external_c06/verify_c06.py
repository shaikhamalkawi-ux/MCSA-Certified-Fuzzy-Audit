"""Solver-free replay, independent decision checks for C06 and optional C05 measurement-box audit."""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np,pandas as pd
from mcsa import Model,verify_certificate
from mcsa.measurement_box import box_decision
def gate(l,u,t):return 'NONEMPTY' if u<=t else ('EMPTY' if l>t else 'UNRESOLVED')
def check_box(l,u,t,h):
    h=F(h)
    # Independent classification via inequalities on MCM: common if t-u>=h;
    # universal empty if t-l < -h; possible/no common if t-u>=-h and t-l<h.
    ml,mu=t-u,t-l
    common='EMPTY' if h>t or mu<h else ('NONEMPTY' if ml>=h else 'UNRESOLVED')
    possible='EMPTY' if mu< -h else ('NONEMPTY' if ml>=-h else 'UNRESOLVED')
    st='ROBUST_COMMON' if common=='NONEMPTY' else 'UNIVERSALLY_EMPTY' if possible=='EMPTY' else 'POSSIBLE_NO_COMMON' if common=='EMPTY' and possible=='NONEMPTY' else 'UNRESOLVED'
    return common,possible,st
def model(p):
    z=np.load(p);return Model(z['P'],z['Q'],z['beta'],z['y'],z['a'],float(z['lam'])),F(float(z['tau']))
def replay(path,old=None):
    nbox=ncert=nsign=0; rows=[]; files=sorted(path.glob('model_*.npz')); assert len(files)==8
    for p in files:
        name=p.stem.removeprefix('model_');m,t=model(p);d=json.loads((path/f'cert_{name}.json').read_text());local=0
        central=None;robust=False
        for g in d['gates']:
            c=g['certificate'];assert verify_certificate(m,c);local+=1;l,u=F(c['lower_exact']),F(c['upper_exact'])
            assert gate(l,u,t)==g['row']['status'];assert F(c['epsilon'])==F(str(g['row']['eps']))
            for b in g['box']:
                assert (b['common'],b['possible'],b['status'])==check_box(l,u,t,b['h']);nbox+=1
            if F(c['epsilon'])==F('.05'):
                central=gate(l,u,t);robust=g['box'][1]['status']=='ROBUST_COMMON'
                if robust:
                    for c0,t0 in zip(g['box_thresholds'],[t-F('.05'),t+F('.05')]):
                        assert verify_certificate(m,c0);assert gate(F(c0['lower_exact']),F(c0['upper_exact']),t0)=='NONEMPTY';local+=1
        for s in d['signs']:
            nsign+=1;statuses={}
            for key,t0 in [('prediction',None),('joint',t),('outer',t+F('.05')),('inner',t-F('.05'))]:
                if key not in s:assert key in ['outer','inner'] and not robust;continue
                v=s[key];c=v.get('certificate');st=v['status'];statuses[key]=st
                if c is None:
                    assert st==('WITHHELD' if key=='joint' and central=='EMPTY' else 'UNRESOLVED');continue
                assert verify_certificate(m,c) and c['j']==s['j'] and F(c['epsilon'])==F('.05') and F(c['eta'])==F('.01')
                assert (c['tau'] is None if t0 is None else F(c['tau'])==t0)
                l,u=F(c['lower_exact']),F(c['upper_exact'])
                expected='PROTECTED' if l>0 else 'REVERSIBLE' if u<=-F('.001')*abs(F(float(m.beta[s['j']]))) else 'UNRESOLVED'
                assert st==expected;local+=1
            st='UNIVERSAL_PROTECTION' if robust and statuses['outer']=='PROTECTED' else 'UNIVERSAL_REVERSAL_WITNESS' if robust and statuses['inner']=='REVERSIBLE' else 'NOT_CERTIFIED'
            assert s['robust_sign']==st
        assert local==d['certificates_replayed'];ncert+=local;print(name,local,'certificates verified',flush=True)
    assert nbox==72 and nsign==90
    print('PASS C06',ncert,'certificate replays;',nbox,'box gates;',nsign,'sign dispositions')
    if old:
        for p in sorted(old.glob('model_*.npz')):
            name=p.stem.removeprefix('model_');m,t=model(p);d=json.loads((old/f'cert_{name}.json').read_text())
            for g in d['gates']:
                c=g['certificate'];assert verify_certificate(m,c);l,u=F(c['lower_exact']),F(c['upper_exact'])
                for h in ['.01','.05','.10']:
                    b=box_decision(l,u,t,h);assert (b['common'],b['possible'],b['status'])==check_box(l,u,t,h)
                    rows.append(dict(dataset='Lyon',fold=name,eps=g['row']['eps'],tau=float(t),lower=float(l),upper=float(u),margin_lower=float(t-u),margin_upper=float(t-l),**b))
        assert len(rows)==81;pd.DataFrame(rows).to_csv(path/'lyon_retro_box.csv',index=False)
        print('PASS Lyon',len(rows),'box gates; 27 threshold certificates independently rechecked')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--lyon',type=Path);a=p.parse_args();replay(a.out,a.lyon)
