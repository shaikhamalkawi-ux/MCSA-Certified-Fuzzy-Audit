"""Publish aggregate C05 findings only, never row-level records or model arrays."""
import argparse,json
from pathlib import Path
import pandas as pd
def main():
    p=argparse.ArgumentParser();p.add_argument('--evidence',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();d=a.evidence
    g=pd.read_csv(d/'external_gates.csv');s=pd.read_csv(d/'external_signs.csv');b=pd.read_csv(d/'saturation.csv');v=pd.read_csv(d/'external_predictions.csv');r=pd.read_csv(d/'source_integrity.csv')
    rows=[]
    for q in g.itertuples():
        t=b.loc[b.model==f'model_k{q.k}_v{q.v}'].iloc[0]
        p0=v[(v.k==q.k)&(v.v==q.v)].iloc[0]
        rows.append(dict(k=int(q.k),v=int(q.v),epsilon=float(q.eps),tau=float(q.tau),threshold=[float(q.tau_star_lower),float(q.tau_star_upper)],margin=[float(q.margin_lower),float(q.margin_upper)],status=q.status,nominal_misses=int(q.nominal_misses),pair_improved=bool(q.pair_improved),saturation_status=t.status,saturation_threshold=[float(t.lower),float(t.upper)],ceiling=float(t.ceiling),repair_bracket=None if pd.isna(t.repair_lo) else [float(t.repair_lo),float(t.repair_hi)],nrmse=float(p0.tsk)))
    a.out.write_text(json.dumps(dict(version='C05',source='Colas et al., Physical Review E 100, 032803 (2019)',doi='10.1103/PhysRevE.100.032803',source_commit='84acb9815970600307a3edb4758b1594fb7f2e1c',records=int(len(r)),native=int(r.native.sum()),sampled=int(r.sampled.sum()),gates=int(len(g)),nonempty=int((g.status=='NONEMPTY').sum()),empty=int((g.status=='EMPTY').sum()),signs=int(len(s)),withheld=int((s.joint=='WITHHELD').sum()),withheld_protected=int(((s.prediction=='PROTECTED')&(s.joint=='WITHHELD')).sum()),replays=219,saturation_ceiling_checks=9,rows=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
