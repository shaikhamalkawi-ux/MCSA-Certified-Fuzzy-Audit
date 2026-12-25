import re,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def prep_record(p,m,n=None):
 import h5py
 b=p.read_bytes(); assert len(b)==m['filesize'] and hashlib.md5(b).hexdigest()==m['md5'],p.name
 with h5py.File(p) as f:
  g=next(f[k] for k in f if k!='#refs#');Y=g['Y'];X=g['X']
  def dec(r):return ''.join(map(chr,f[r][()].ravel())) if f[r][()].dtype==np.uint16 else ''
  ys={dec(Y['Name'][i,0]):(f[r][()].ravel(),int(f[Y['XIndex'][i,0]][()].item())-1) for i,r in enumerate(Y['Data'][:,0])};t=[f[r][()].ravel() for r in X['Data'][:,0]]
  keys=['F_nut_sum','tau_des_add','sigEnable','x_meas_table','v_meas_table'];assert all(k in ys for k in keys),(p.name,list(ys)); assert [ys[k][1] for k in keys]==[0,0,0,1,1],(p.name,[ys[k][1] for k in keys]); assert all(np.all(np.diff(v)>0) for v in t[:2]);tt=t[0];prev=np.searchsorted(t[1],tt,side='left')-1;good=prev>=0;prev=np.maximum(0,prev);age=tt-t[1][prev];good &= (age>0)&(age<=.0005)&(ys['sigEnable'][0]==1)
  mat=np.column_stack([ys['tau_des_add'][0],ys['x_meas_table'][0][prev],ys['v_meas_table'][0][prev],ys['F_nut_sum'][0]]);good &= np.isfinite(mat).all(1);idx=np.flatnonzero(good);sel=idx;pos=int(re.search(r'_s_(\d+)_',p.name)[1]);d=pd.DataFrame(mat[sel],columns=['command','position','velocity','force']);d['native_row']=sel;d['native_time']=tt[sel];d['state_row']=prev[sel];d['state_age']=age[sel];d['file']=m['filename'];d['group']=pos
  return d,dict(file=m['filename'],sha256=hashlib.sha256(b).hexdigest(),publisher_md5=m['md5'],dataset_id=m['id'],native_rows=len(tt),eligible_rows=len(idx),sampled=len(sel),age_max=float(age[sel].max()))
