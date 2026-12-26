"""Publish only site-level diagnostics and matched audit status labels."""
import csv, json, sys
from pathlib import Path
src,dest=map(Path,sys.argv[1:])
p=json.loads((src/'pv_quality.json').read_text())
summary=json.loads((src/'pv_matched_summary.json').read_text())
indices=[]
with (src/'pv_matched_effects.csv').open() as f:
    for r in csv.DictReader(f):
        if r['scope']=='full':
            indices.append(dict(fold=int(r['fold']),family=r['family'],feature=r['feature'],inverter=r['inverter'],meter=r['meter']))
assert len(indices)==summary['full_effects']['n']
obj=dict(qa={k:p[k] for k in ('quarantined_sensor_149730','system','primary','submodule_check','meter_diagnostic','hour_attrition')},
         matched=summary,contrasts=indices)
(dest/'pv_diagnostic.json').write_text(json.dumps(obj,indent=2)+'\n')
