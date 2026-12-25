"""Reanalyse saved verified core positions without refitting C10."""
import json,csv,sys
from pathlib import Path
from mcsa.core_sampling import contain,contiguous_coverage,shifted_grid_coverage
from math import ceil
if __name__=="__main__":
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);rows=[]
    for f in sorted((root/'compressed').glob('*.json')):
        c=json.loads(f.read_text());j=json.loads((root/'joint'/f.name).read_text())
        assert c['strict_empty'] and j['status']=='JOINT_ONLY'
        N=j['eligible_rows'];core=c['support_rows'];k=len(core)
        for frac in [.01,.05,.1,.25,.5]:
            m=ceil(N*frac)
            rows.append(dict(case=c['case'],eps=c['eps'],N=N,k=k,m=m,
                span=max(core)-min(core)+1,random_core_lower=float(contain(N,m,k)),
                contiguous_core_lower=float(contiguous_coverage(N,m,[core])),
                grid_stride=round(1/frac),grid_phase_core_lower=float(shifted_grid_coverage(N,round(1/frac),[core]))))
    with out.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(f"{len(rows)} coverage calculations; 4 configurations, 2 apparatus records; no new fit")
