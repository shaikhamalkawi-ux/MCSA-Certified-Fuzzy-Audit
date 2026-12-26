import argparse,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
SHA={'2015-data-files_Metadata-minute.csv':'f42a9bffb541422bacf2f543d63b962c579c51ad3713104205790a5286d7a83a','2015-data-files_PV-hour.csv':'2ff5b4fee5b177d5addc73e3660ab3ac5b6b382481cf3a8859f12615ca3aab3e','2015-data-files_OutEnv-hour.csv':'1177186bf4ec2a1635e812f4edaa4fa44fa40c6abf5a9d432ad209d46ede970f','1bengzc.csv':'5cb211a2d726be394a8f1fc9799feb6d23f5ab681ac993a11f98938371bf1d73','2bengzc.csv':'066c0d8974b03a970123719dd36f72ff4344269639ec35b4936fc6f575a29fc1','3bengzc.csv':'94c1b5434dc5d77e67ebb749e9ec9df4e48d42ba083b56d7b1834ef63ee4176a','4bengzc.csv':'6d850ae308d33aeb2c44f4f5af8ec928beb0dc28654c7b3bd5e1fe2eaf7f9a3a','5bengzc.csv':'439dd8233854c882b99e18eff84ae8122ab91e48200803220c6d2201eda5eb9f'}
WHUT='83234f14a76322374aa32f4f11ed03f8b4b1bcbf'
def url(f):
 return ('https://s3.amazonaws.com/nist-netzero/2015-data-files/'+f.split('_',1)[1] if f.startswith('2015') else 'https://raw.githubusercontent.com/WHUTBIN/WHUTpipelines-dataset/'+WHUT+'/data/'+f)
def prep(root,out,download=False):
 import urllib.request
 root.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
 summary={'sources':{},'pv':{},'whut':{}}
 for f,sha in SHA.items():
  p=root/f
  if download and not p.exists():urllib.request.urlretrieve(url(f),p)
  assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,f
  summary['sources'][f]=dict(sha256=sha,bytes=p.stat().st_size,url=url(f))
 pv=pd.read_csv(root/'2015-data-files_PV-hour.csv')
 w=pd.read_csv(root/'2015-data-files_OutEnv-hour.csv')
 t=pv.merge(w,on='Timestamp',validate='one_to_one')
 time=pd.to_datetime(t.Timestamp,utc=True);assert len(t)==8760 and time.is_monotonic_increasing and (time.diff().iloc[1:]==pd.Timedelta('1h')).all()
 S=['PV_PVInsolationHArray','OutEnv_OutdoorAmbTemp'];T=['PV_PVBacksideTemp'+str(x) for x in [2,3,4,7]]
 P=['PV_Watts3PhTotalW3PhT'+str(x) for x in [1,2]]
 A=['PV_PVSystem'+str(x)+'ACPowerOSPACPV'+str(x)+'OS' for x in [1,2]]
 raw=t[S+T+P+A]
 fin=np.isfinite(raw).all(1);range_ok=t[S[1]].between(-60,65)&t[T].apply(lambda c:c.between(-60,120)).all(1)
 keep=fin & range_ok & (t[S[0]]>=5)
 pvdata=pd.DataFrame(dict(insolation_kWh=t[S[0]],ambient_degC=t[S[1]],module_degC=t[T].mean(1),target=t[P].sum(1,min_count=2),record=time.dt.strftime('%Y-%m-%dT%H:%M:%SZ'),group=(np.arange(len(t))*5//len(t))))
 primary=pvdata.loc[keep].copy();alt=primary.copy();alt['target']=t[A].sum(1,min_count=2)[keep]
 primary.to_csv(out/'nist.csv',index=False);alt.to_csv(out/'nist_alt.csv',index=False)
 summary['pv']=dict(total=len(t),finite=int(fin.sum()),range_rejected=int((fin&~range_ok).sum()),low_insolation=int((fin&range_ok&~(t[S[0]]>=5)).sum()),eligible=len(primary),group_counts=primary.group.value_counts().sort_index().to_dict(),dates=[t.Timestamp.iloc[0],t.Timestamp.iloc[-1]],temp_channel_minmax={k:[float(t[k].min()),float(t[k].max())] for k in T},meter_negative=int((primary.target<0).sum()),shunt_negative=int((alt.target<0).sum()))
 rec=[]
 for i in range(1,6):
  d=pd.read_csv(root/f'{i}bengzc.csv',usecols=['time','pre1','pre2','flow1','flow2'])
  # First file records minute:second.tenth without hours; relative time is sufficient within a window.
  if i==1:
   st=d.time.str.extract(r'^(\d+):(\d+(?:\.\d+)?)$').astype(float);times=(st[0]*60+st[1]).to_numpy();times=np.where(np.isfinite(times),times,np.nan)
   # Unwrap minute rollover in source order, if present.
   for j in range(1,len(times)):
    if np.isfinite(times[j]) and np.isfinite(times[j-1]) and times[j]-times[j-1]<-3500:times[j:]+=3600
  else:
   ti=pd.to_datetime(d.time,errors='coerce',format='mixed');times=(ti-ti.iloc[0]).dt.total_seconds().to_numpy()
  raw=d[['pre1','pre2','flow1','flow2']].to_numpy(float)
  count=0;reject=0
  for j in range(0,len(d)-99,100):
   x=raw[j:j+100];ts=times[j:j+100];dt=np.diff(ts)
   if not(np.isfinite(x).all() and np.isfinite(ts).all() and np.all((dt>0)&(dt<=.25))): reject+=1;continue
   rec.append(dict(pre1_mean=float(x[:50,0].mean()),flow1_mean=float(x[:50,2].mean()),flow2_mean=float(x[:50,3].mean()),target=float(x[50:,1].mean()),record=(i-1)*100000+j,group=i-1));count+=1
  summary['whut'][str(i)]=dict(raw=len(d),finite_rows=int(np.isfinite(raw).all(1).sum()),full_candidate_windows=len(d)//100,invalid_windows=reject,trailing_rows=len(d)%100,eligible=count)
 pd.DataFrame(rec).to_csv(out/'whut.csv',index=False)
 (out/'intake.json').write_text(json.dumps(summary,indent=2,sort_keys=True))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('native',type=Path);a.add_argument('results',type=Path);a.add_argument('--download',action='store_true');n=a.parse_args();prep(n.native,n.results,n.download)
