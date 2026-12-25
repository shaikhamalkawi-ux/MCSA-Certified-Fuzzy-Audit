"""Prepare OEDI PVDAQ site 9068, hourly contemporaneous monitoring task."""
import pandas as pd,numpy as np,argparse
from pathlib import Path
def read(root,kind,keys):
    path=root/f'9068_{kind}_data_20240101_20250430.csv'
    header=pd.read_csv(path,nrows=0).columns
    cols=['measured_on']+[next(c for c in header if c.endswith(k)) for k in keys]
    d=pd.read_csv(path,usecols=cols); d['measured_on']=pd.to_datetime(d.measured_on,errors='coerce')
    d=d.dropna(subset=['measured_on']);d=d[~d.measured_on.duplicated(keep=False)].set_index('measured_on').sort_index()
    d.columns=keys
    return d.apply(pd.to_numeric,errors='coerce')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('root',type=Path);ap.add_argument('out',type=Path);a=ap.parse_args()
    irr=read(a.root,'irradiance',['149724','149726'])
    env=read(a.root,'environment',['149727','149728','149729','149730','149731'])
    meter=read(a.root,'meter',['150150'])
    z=irr.join(env,how='inner').join(meter,how='inner').replace([np.inf,-np.inf],np.nan).dropna()
    z=z[(z.index.second==0)&(z.index.minute%5==0)]
    d=pd.DataFrame({'poa_W_m2':z[['149724','149726']].mean(1),'ambient_degC':z['149727'],'module_degC':z[['149728','149729','149730','149731']].mean(1),'target':z['150150']})
    count=d.resample('h').size();h=d.resample('h').mean();h=h[(count==12)&(h.poa_W_m2>=100)]
    h['record']=h.index.astype(str);h['group']=np.minimum((h.index.year-2024)*4+(h.index.month-1)//3,4)
    h=h.reset_index(drop=True);h.to_csv(a.out,index=False)
    print('irr/env/meter',len(irr),len(env),len(meter),'exact join finite',len(z),'eligible hours',len(h),'group counts',h.group.value_counts().sort_index().to_dict())
