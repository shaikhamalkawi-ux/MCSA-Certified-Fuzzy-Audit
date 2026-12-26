"""Break down the last mutually exclusive QA rejection and describe its power distribution."""
from pathlib import Path
import sys
import pandas as pd

raw,out=map(Path,sys.argv[1:])
def get(file,keys):
    x=pd.read_csv(raw/f'9068_{file}_data_20240101_20250430.csv',usecols=lambda n:n=='measured_on' or n.split('_')[-1] in keys,index_col='measured_on',parse_dates=True)
    x.columns=[k.split('_')[-1] for k in x.columns]
    assert set(x)==set(keys)
    return x
z=pd.read_csv(out/'pv_attrition.csv',index_col='hour',parse_dates=True)
z=z.loc[z.reason.isin(['eligible','flat_poa_or_zero_module'])].copy()
s=get('irradiance',['149724','149726']).join(get('environment',['149728','149729','149731'])).join(get('ac_power',['150143','150144']))
s=s.loc[s.index.floor('h').isin(z.index)]
assert s.notna().all().all()
g=s.groupby(s.index.floor('h'))
assert g.size().eq(12).all() and g.size().index.equals(z.index)
flat=g[['149724','149726']].nunique().eq(1)
zero=g[['149728','149729','149731']].min().eq(0) & g[['149728','149729','149731']].max().eq(0)
z['flat']=flat.any(axis=1)
z['zero']=zero.any(axis=1)
z['pad1_flat']=flat['149724']
z['pad2_flat']=flat['149726']
z['power']=g[['150143','150144']].mean().sum(axis=1)
assert (z.reason.eq('flat_poa_or_zero_module')==(z.flat|z.zero)).all()
z['quarter']=z.index.to_period('Q').astype(str)
z.loc[z.index.year==2025,'quarter']='2025 Jan-Apr'
def describe(key,d):
    a=d[d.reason.eq('eligible')].power
    b=d[d.reason.ne('eligible')].power
    return dict(period=key,flat_only=sum(d.flat&~d.zero),zero_only=sum(d.zero&~d.flat),both=sum(d.flat&d.zero),
           flat_pad1=sum(d.pad1_flat),flat_pad2=sum(d.pad2_flat),both_pads_flat=sum(d.pad1_flat&d.pad2_flat),
           removed_n=len(b),removed_min_kW=b.min(),removed_median_kW=b.median(),removed_max_kW=b.max(),
           retained_n=len(a),retained_min_kW=a.min(),retained_median_kW=a.median(),retained_max_kW=a.max(),
           removed_in_retained_range=sum(b.between(a.min(),a.max())))
table=pd.DataFrame([describe(k,d) for k,d in z.groupby('quarter')]+[describe('All',z)])
table.to_csv(out/'pv_flat_attrition.csv',index=False)
z.to_csv(out/'pv_flat_hour_detail.csv')
print(table.to_string(index=False))
