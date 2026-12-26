"""Reconstruct PVDAQ 9068 source-audited hourly inverter task.

python study/solar_quality.py native results [--download]
All source rights retained by providers, DOI 10.25984/1846021.
No operating-state labels or absolute calibration are inferred.
"""
from pathlib import Path
import argparse, hashlib, json, urllib.request
import numpy as np
import pandas as pd

BASE='https://oedi-data-lake.s3.amazonaws.com/pvdaq/2023-solar-data-prize/9068_OEDI/'
SOURCE={
'environment':'c8dbc9711b59e2847cdc158989f5a7fcdf93395a18cbd88dddd2ccbde579d867',
'irradiance':'f3817d240ec0f6c567cde5055a07009f8b64ba16186aed25b316bdc0b2a161ae',
'ac_power':'16cac9d3ec61027e6f176eea276dafd1ad6d46461336edb29a3772ad34b5efc2',
'meter':'be6662913e7ceb0888b24e6ad16c2b76eba264e2c7c0ba69d36d6e85772157b6',
'metadata':'6861ae58145427dd790315257feef95b6ed5067fe5b5378dc5b2fa4acc23937f'}
POA=[149724,149726]
TEMP=[149728,149729,149731]
AMBIENT=149727
EXCLUDED=149730
AC=[150143,150144]
SUB=list(range(150135,150143))
METER=150150
FIELDS=['poa_W_m2','ambient_degC','module_degC','target','record','group']

def prepare(root,out,download=False):
    root.mkdir(parents=True,exist_ok=True)
    out.mkdir(parents=True,exist_ok=True)
    paths={};summary={'sources':{},'preparation':{},'hour_attrition':{}}
    for source,digest in SOURCE.items():
        filename='9068_system_metadata.json' if source=='metadata' else f'9068_{source}_data_20240101_20250430.csv'
        url=BASE+('metadata/' if source=='metadata' else 'data/')+filename
        p=root/filename
        if download and not p.is_file():
            tmp=p.with_suffix(p.suffix+'.part')
            urllib.request.urlretrieve(url,tmp)
            if hashlib.sha256(tmp.read_bytes()).hexdigest()!=digest:raise ValueError(f'Version mismatch for {filename}')
            tmp.replace(p)
        if hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError(f'Version mismatch for {filename}')
        paths[source]=p
        summary['sources'][source]=dict(url=url,bytes=p.stat().st_size,sha256=digest)
    meta=json.loads(paths['metadata'].read_text())
    names={i['metric_id']:k for k,i in meta['Metrics'].items()}
    def read(source,channels):
        cols={names[i]:i for i in channels}
        for name,i in cols.items():
            md=meta['Metrics'][name]
            assert md['calc_scale']==1 and md['calc_offset']==0
            assert md['units']==('W/m2' if i in POA else 'C' if i<150000 else 'kW')
        t=pd.read_csv(paths[source],usecols=['measured_on',*cols],index_col='measured_on').rename(columns=cols)
        t.index=pd.to_datetime(t.index,errors='coerce')
        ok=t.index.notna() & (t.index==t.index.floor('5min')) & ~t.index.duplicated(keep=False)
        summary['preparation'][source]=dict(n=len(t),removed_off_grid_or_duplicate=int((~ok).sum()))
        return t.loc[ok,channels].sort_index().apply(pd.to_numeric,errors='coerce').replace([np.inf,-np.inf],np.nan)
    irr=read('irradiance',POA)
    env=read('environment',[AMBIENT,*TEMP,EXCLUDED])
    bad=env.pop(EXCLUDED)
    summary['quarantined_sensor_149730']=dict(nonmissing=int(bad.count()),at_3276_7=int((bad==3276.7).sum()),at_0=int((bad==0).sum()))
    ac=read('ac_power',AC+SUB)
    meter=read('meter',[METER])
    inv_cap=sum(x['AC capacity(kW)']*x['quantity'] for x in meta['Inverters'].values())
    summary['system']=dict(site=meta['System']['system_id'],AC_kW=inv_cap,DC_kW=meta['System']['power(kW DC)'])
    z=irr.join(env,how='inner').join(ac[AC],how='inner')
    summary['intersected_slots']=len(z)
    z=z.dropna()
    summary['finite_slots']=len(z)
    # Keep small negative readings (e.g., signed night/standby draw).
    h=z.index.floor('h');G=z.groupby(h);v=G.mean()
    flags={}
    flags['incomplete']=G.size()!=12
    flags['below_poa100']=v[POA].mean(axis=1)<100
    flags['weather_range']=((~z[AMBIENT].between(-60,65))|(~z[TEMP].apply(lambda x:x.between(-60,120))).any(axis=1)|
                             (~z[POA].apply(lambda x:x.between(-50,2000))).any(axis=1)).groupby(h).any()
    flags['weather_dropout']=((z[[149724,149728,149729]]==0).all(axis=1)|
                             (z[[149726,149727,149731]]==0).all(axis=1)).groupby(h).any()
    flags['flat_poa_or_zero_module']=(G[POA].nunique()==1).any(axis=1)|(G[TEMP].max().eq(0)&G[TEMP].min().eq(0)).any(axis=1)
    keep=pd.Series(True,index=v.index)
    summary['hours_with_any_finite_slot']=len(v)
    rejection=pd.Series('eligible',index=v.index)
    for k,flag in flags.items():
        rejection.loc[keep & flag]=k
        summary['hour_attrition'][k]=int((keep & flag).sum())
        keep &= ~flag
    v=v[keep]
    t=pd.DataFrame({'poa_W_m2':v[POA].mean(axis=1),'ambient_degC':v[AMBIENT],
                    'module_degC':v[TEMP].mean(axis=1),'target':v[AC].sum(axis=1),
                    'record':v.index.astype(str),'group':np.minimum(4,(v.index.year-2024)*4+(v.index.month-1)//3)})[FIELDS]
    def complete_sum(d):
        x=d.sum(axis=1,min_count=len(d.columns)).resample('h')
        return x.mean().where(x.count()==12).reindex(v.index)
    m=complete_sum(meter)
    u=complete_sum(ac[SUB])
    paired=t.loc[m.notna()].copy()
    paired['target']=m.dropna()
    t.to_csv(out/'solar.csv',index=False)
    paired.to_csv(out/'solar_meter_diagnostic.csv',index=False)
    t.loc[m.notna()].to_csv(out/'pv_paired_inverter.csv',index=False)
    sub=t.loc[u.notna()].copy()
    sub['target']=u.dropna()
    sub.to_csv(out/'pv_submodules.csv',index=False)
    print('primary',len(t),t.groupby('group').size().to_dict(),'meter',len(paired),paired.groupby('group').size().to_dict(),flush=True)
    z1=t.target
    dif=(u-z1).abs()
    summary['primary']=dict(n=len(t),range_module_C=[float(t.module_degC.min()),float(t.module_degC.max())],
        range_inv_kW=[float(z1.min()),float(z1.max())],inv_negative=int((z1<0).sum()),inv_zero=int((z1==0).sum()),
        group_counts=t.groupby('group').size().to_dict(),
        above_combined_rating=int((z1>inv_cap).sum()),joined_suspect_sensor_used=0)
    summary['submodule_check']=dict(pairs=int(u.count()),mean_abs_diff_kW=float(dif.mean()),median_abs_diff_kW=float(dif.median()),
        max_abs_diff_kW=float(dif.max()),correlation=float(z1.corr(u)))
    summary['meter_diagnostic']=dict(pairs=len(paired),n_above_ac_rating=int((m>inv_cap).sum()),
          n_above_dc_rating=int((m>summary['system']['DC_kW']).sum()),minimum=float(m.min()), maximum=float(m.max()),
          q4_pairs=int((m.notna()&(t.group==3)).sum()),q4_discordance=int(((m<=0)&(z1>0)&(t.group==3)).sum()))
    pd.DataFrame({'reason':rejection}).to_csv(out/'pv_attrition.csv',index_label='hour')
    pd.DataFrame({'inverters_kW':z1,'submodules_kW':u,'meter_kW':m,'group':t.group}).to_csv(out/'pv_channel_pairs.csv',index_label='hour')
    (out/'pv_quality.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    return summary

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('raw',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--download',action='store_true')
    args=a.parse_args()
    print(json.dumps(prepare(args.raw,args.out,args.download),indent=2))
