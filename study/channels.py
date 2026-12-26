"""Matched PV power responses. Recompute fits and replay archived certificates."""
from pathlib import Path
from collections import Counter
import argparse, json
import numpy as np, pandas as pd
from run import FAMILIES, run, replay

def main(root,verify):
    out=root/'pv_matched'
    out.mkdir(exist_ok=True)
    labels=['pv_paired_inverter','solar_meter_diagnostic']
    features=['poa_W_m2','ambient_degC','module_degC']
    dfs=[pd.read_csv(root/(l+'.csv')) for l in labels]
    pd.testing.assert_frame_equal(*(d.drop(columns='target') for d in dfs),check_exact=True)
    assert dfs[0].record.is_unique and dfs[0].record.is_monotonic_increasing
    effects=[];gates=[];tot=0
    for fold in [0,1,4]:
        for family in FAMILIES:
            reports=[]
            for label in labels:
                if not verify:
                    run(label,root/(label+'.csv'),out,fold,family,features)
                f=out/f'{label}_{fold}_{family}.json'
                tot+=replay(f)
                reports.append(json.loads(f.read_text())['report'])
            with np.load(out/f'{labels[0]}_{fold}_{family}.npz') as i, np.load(out/f'{labels[1]}_{fold}_{family}.npz') as m:
                for k in ['P','Q','train_ids','cal_ids','audit_ids','grid']:
                    np.testing.assert_array_equal(i[k],m[k])
            for scope in ['grid','full']:
                for j,env in enumerate(['p95','max']):
                    a,b=[r['states'][scope]['gates'][j] for r in reports]
                    gates.append(dict(fold=fold,family=family,scope=scope,envelope=env,inverter=a,meter=b,changed=a!=b))
            for e1,e2 in zip(*(r['effects'] for r in reports)):
                assert (e1['scope'],e1['feature'])==(e2['scope'],e2['feature'])
                a=e1['status'];b=e2['status']
                effects.append(dict(fold=fold,family=family,scope=e1['scope'],feature=e1['feature'],inverter=a,meter=b,
                    changed=a!=b,opposite_certified={a,b}=={'POSITIVE','NEGATIVE'},opposite_nominal=e1['nominal']*e2['nominal']<0))
    summary=dict(hours=len(dfs[0]),fits=30,replayed_certificates=tot,group_counts=dfs[0].group.value_counts().sort_index().to_dict())
    for kind,rows in [('gates',gates),('effects',effects)]:
        df=pd.DataFrame(rows)
        df.to_csv(root/f'pv_matched_{kind}.csv',index=False)
        for scope in ['grid','full']:
            z=df.loc[df.scope==scope]
            summary[scope+'_'+kind]=dict(n=len(z),changed=int(z.changed.sum()),transitions=dict(Counter(z.inverter+' -> '+z.meter)))
            if kind=='effects':
                summary[scope+'_'+kind].update(opposite_nominal=int(z.opposite_nominal.sum()),opposite_certified=int(z.opposite_certified.sum()))
    (root/'pv_matched_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('results',type=Path)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    main(a.results,a.verify)
