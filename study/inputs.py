"""Ablation with the audit-input cap retained, without response constraints."""
from pathlib import Path
import sys,json,numpy as np
from mcsa import Model,audit_effect,verify_effect
def run(src,out):
    out.mkdir(exist_ok=True,parents=True)
    for f in sorted(src.glob('*.json')):
        if (out/f.name).exists():continue
        doc=json.loads(f.read_text());z=np.load(f.with_suffix('.npz'))
        m=Model(z['P'],z['Q'],z['b'],z['y'],z['a'],.001);records=[]
        for c in doc['certificates']:
            if c['kind']!='effect' or c['scope']!='full':continue
            query=(m,.05,.01,c['phi0'],c['phi1'],c['h'])
            res=audit_effect(*query)
            assert verify_effect(*query,res)
            records.append(dict(feature=c['feature'],input_only=res['status'],full=c['result']['status'],phi0=c['phi0'],phi1=c['phi1'],h=c['h'],result=res))
        (out/f.name).write_text(json.dumps(dict(case=f.stem,comparisons=records),allow_nan=False))
        print(f.stem,len(records),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
