"""Second reconstruction based on CSV header suffixes and exact clock keys.
Run with: python repo/study/pv_independent_check.py native results
"""
from pathlib import Path
import sys, csv, json, math
raw,out=map(Path,sys.argv[1:])
def read(source, ids):
    values={}
    with (raw/('9068_'+source+'_data_20240101_20250430.csv')).open() as f:
        rows=csv.reader(f); head=next(rows)
        cols=[next(i for i,name in enumerate(head) if name.endswith('_'+str(j))) for j in ids]
        for row in rows:
            ts=row[0]
            assert ts not in values and ts[-2:]=='00' and int(ts[14:16])%5==0
            values[ts]=tuple(float(row[i] or 'nan') for i in cols)
    return values
ir=read('irradiance',[149724,149726])
env=read('environment',[149727,149728,149729,149731])
ac=read('ac_power',[150143,150144,*range(150135,150143)])
met=read('meter',[150150])
keys=set(ir).intersection(env,ac)
ok={k for k in keys if all(map(math.isfinite,ir[k]+env[k]+ac[k][:2]))}
expected={k:{} for k in ('solar','pv_submodules','pv_paired_inverter','solar_meter_diagnostic')}
reasons={}
def reason(t):
    h=t[:13]
    ticks=[h+f':{m:02d}:00' for m in range(0,60,5)]
    if not ok.issuperset(ticks):return 'incomplete'
    data=[ir[k]+env[k]+ac[k][:2] for k in ticks]
    p,q,a,b,c,d,e,f=zip(*data)
    poa=math.fsum(p+q)/24
    if poa<100:return 'below_poa100'
    if min(p+q)<-50 or max(p+q)>2000 or min(a)<-60 or max(a)>65 or min(b+c+d)<-60 or max(b+c+d)>120:return 'weather_range'
    if any(not (u or w or x) or not (v or z or y) for u,v,z,w,x,y,*_ in data):return 'weather_dropout'
    if min(len(set(p)),len(set(q)))==1 or not (any(b) and any(c) and any(d)):return 'flat_poa_or_zero_module'
    numeric=(poa,math.fsum(a)/12,math.fsum(b+c+d)/36)
    mode=4 if h[:4]=='2025' else (int(h[5:7])-1)//3
    def save(name,power):expected[name][t]=numeric+(power,mode)
    inv=math.fsum(e+f)/12
    save('solar',inv)
    sub=math.fsum(z for s in ticks for z in ac[s][2:])/12
    if math.isfinite(sub):save('pv_submodules',sub)
    if all(s in met and math.isfinite(met[s][0]) for s in ticks):
        save('pv_paired_inverter',inv)
        save('solar_meter_diagnostic', math.fsum(met[s][0] for s in ticks)/12)
    return 'eligible'
for t in sorted({s[:13]+':00:00' for s in ok}):reasons[t]=reason(t)
with (out/'pv_attrition.csv').open() as f:
    assert reasons=={r['hour']:r['reason'] for r in csv.DictReader(f)}
result=dict(keys=len(keys),finite_slots=len(ok),hourly_dispositions_verified=len(reasons))
for name,rows in expected.items():
    with (out/(name+'.csv')).open() as f:
        actual=list(csv.DictReader(f))
    assert [r['record'] for r in actual]==list(rows)
    gap=max(abs(float(r[k])-v) for r in actual for k,v in zip(('poa_W_m2','ambient_degC','module_degC','target','group'),rows[r['record']]))
    assert gap<1e-9
    result[name]=dict(n=len(rows),maximum_absolute_discrepancy=gap)
(out/'pv_independent_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(result)
