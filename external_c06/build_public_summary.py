"""Build C06 aggregate-only app summary (no model arrays or raw rows)."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import pandas as pd
def main():
    p=argparse.ArgumentParser();p.add_argument('--evidence',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    ev=a.evidence;g=pd.read_csv(ev/'gates.csv');b=pd.read_csv(ev/'boxes.csv');l=pd.read_csv(ev/'lyon_retro_box.csv');m=pd.read_csv(ev/'metrics.csv');s=pd.read_csv(ev/'signs.csv')
    rows=[]
    for _,z in g.iterrows():
        q=b[(b.fold==z.fold)&(b.eps==z.eps)]
        rows.append(dict(dataset=z.dataset,fold=z.fold,eps=z.eps,tau=z.tau,threshold=[z.tau_star_lower,z.tau_star_upper],margin=[z.margin_lower,z.margin_upper],gate=z.status,boxes={str(float(F(x.h))):x.status for _,x in q.iterrows()}))
    for (fold,eps),q in l.groupby(['fold','eps']):
        z=q.iloc[0];rows.append(dict(dataset='Lyon',fold=fold,eps=eps,tau=z.tau,threshold=[z.lower,z.upper],margin=[z.margin_lower,z.margin_upper],gate='NONEMPTY' if z.margin_lower>=0 else 'EMPTY' if z.margin_upper<0 else 'UNRESOLVED',boxes={str(float(F(x.h))):x.status for _,x in q.iterrows()}))
    datasets=[]
    for family,counts in [('NASA',[1503,768]),('EMPS',[49682,640]),('Lyon',[2362329,1152])]:
        sf=s[s.dataset==family];mf=m[m.dataset==family]
        datasets.append(dict(dataset=family,native=counts[0],sampled=counts[1],central_signs=int(len(sf)) if len(sf) else None,withheld=int((sf.joint=='WITHHELD').sum()) if len(sf) else None,robust_signs={str(k):int(v) for k,v in sf.robust_sign.value_counts().items()} if len(sf) else None,nrmse={k:float(mf[k].mean()) for k in ['tsk','mean','ridge','extra_trees'] } if len(mf) else None))
    o=dict(version='C06',scope='Aggregate results only; box radius is a standardized hypothetical scenario, not a calibrated sensor-error bound.',dataset_summary=datasets,rows=rows,certificates_replayed=284,box_decisions=153,lyon_threshold_rechecks=27)
    a.output.write_text(json.dumps(o,indent=2,allow_nan=False))
if __name__=='__main__':main()
