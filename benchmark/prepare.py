"""Prepare independent aggregated engineering tasks from original archives."""
import pathlib,zipfile,re,argparse
import pandas as pd, numpy as np
def hydraulic(root):
    z=zipfile.ZipFile(root/'hydraulic.zip')
    def avg(file,lo,hi):
        with z.open(file+'.txt') as f:
            x=np.loadtxt(f,dtype=float)
        return x[:,lo:hi].mean(1)
    # PS1/ EPS1 at 100Hz, FS1 at 10Hz, TS1 at 1Hz.
    d=pd.DataFrame({'pressure_bar':avg('PS1',0,2000),'flow_l_min':avg('FS1',0,200),'temp_degC':avg('TS1',0,20),'target':avg('EPS1',4000,6000)})
    d['record']=np.arange(len(d)); d['group']=d.record//441
    return d
def battery(root):
    p=root/'kit/10.35097-1969/data/dataset/cell_eocv2.zip';z=zipfile.ZipFile(p);rows=[]
    cols=['timestamp_s','cyc_condition','cyc_charged','v_max_target_V','v_min_target_V','i_dischg_min_A','delta_q_dischg_Ah','num_cycles_checkup','age_temp','age_soc','total_q_dischg_sum_Ah']
    for name in sorted(z.namelist()):
        if not name.endswith('.csv') or 'P000_' in name:continue
        m=re.search(r'P(\d+)_',name)
        if not m:continue
        d=pd.read_csv(z.open(name),sep=';',usecols=cols)
        d=d[(d.cyc_condition==2)&(d.cyc_charged==0)&np.isclose(d.v_max_target_V,4.2)&np.isclose(d.v_min_target_V,2.5)&np.isclose(d.i_dischg_min_A,-1)&d.num_cycles_checkup.between(0,27)]
        d=d[~d.num_cycles_checkup.duplicated(keep=False)].sort_values('num_cycles_checkup')
        if len(d)<2:continue
        t0=d.timestamp_s.iloc[0]
        for i in range(len(d)-1):
            a,b=d.iloc[i],d.iloc[i+1]
            if b.num_cycles_checkup-a.num_cycles_checkup!=1 or b.timestamp_s<=a.timestamp_s:continue
            if not (0<-a.delta_q_dischg_Ah<=4 and 0<-b.delta_q_dischg_Ah<=4):continue
            rows.append(dict(previous_capacity_Ah=-a.delta_q_dischg_Ah,age_temp_degC=a.age_temp,age_soc_pct=a.age_soc,elapsed_days=(a.timestamp_s-t0)/86400,discharge_throughput_Ah=a.total_q_dischg_sum_Ah,target=-b.delta_q_dischg_Ah,record=name,check=int(a.num_cycles_checkup),group=int(m[1])))
    return pd.DataFrame(rows)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('data',type=pathlib.Path);a.add_argument('output',type=pathlib.Path);ns=a.parse_args();ns.output.mkdir(exist_ok=True,parents=True)
    for name,fn in [('hydraulic',hydraulic),('battery',battery)]:
        x=fn(ns.data).replace([np.inf,-np.inf],np.nan).dropna();x.to_csv(ns.output/(name+'.csv'),index=False)
        print(name,len(x),'groups',x.group.nunique(),'records',x.record.nunique(),flush=True)
