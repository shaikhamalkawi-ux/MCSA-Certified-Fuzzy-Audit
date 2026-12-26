"""NIST provider operations log cross-check and matched post-hoc date screen."""
from pathlib import Path
import argparse,hashlib,json,urllib.request,csv
import pandas as pd,numpy as np
FILE='Log_NZERTF_Year2_ForDataRelease.xls';URL='https://s3.amazonaws.com/nist-netzero/'+FILE
SHA='2b8a8a4d678605e2d646d11f5d5044ec68d83346042a77ff4a19e887d465cdaa'
DATES={'2015-02-02':(8,'MODBUS communication lost; midnight reset'),'2015-05-12':(37,'MODBUS communication lost; midnight reset'),'2015-06-30':(47,'Instrument breaker panel power interruption'),'2015-09-16':(64,'PV disconnect and main house meter replacement')}
def run(native,out,download=False):
 p=native/FILE
 if download and not p.exists():urllib.request.urlretrieve(URL,p)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
 log=pd.read_excel(p,header=None)
 for date,(i,summary) in DATES.items():
  assert str(log.iloc[i,0]).startswith(date)
  assert 'lost' in str(log.iloc[i,4]).lower() if i in (8,37) else 'power' in str(log.iloc[i,4]).lower()
 a,b,c=[pd.read_csv(out/(stem+'.csv')) for stem in ['nist','nist_alt','nist_bcpm']]
 assert a.drop(columns='target').equals(b.drop(columns='target')) and a.drop(columns='target').equals(c.drop(columns='target'))
 d=a[['record','group','insolation_kWh']].copy();d['date_local']=pd.to_datetime(d.record,utc=True).dt.tz_convert('America/New_York').dt.strftime('%Y-%m-%d')
 for k,x in [('CT_W',a),('shunt_W',b),('BCPM_W',c)]:d[k]=x.target
 d['logged_date']=d.date_local.isin(DATES)
 d['CT_and_shunt_zero_BCPM_positive']=(d.CT_W==0)&(d.shunt_W==0)&(d.BCPM_W>0)
 d['abs_CT_shunt_W']=abs(d.CT_W-d.shunt_W);d['abs_CT_BCPM_W']=abs(d.CT_W-d.BCPM_W)
 d.loc[d.logged_date|d.CT_and_shunt_zero_BCPM_positive].to_csv(out/'nist_source_log_diagnostic.csv',index=False)
 date_counts={}
 for day,(i,summary) in DATES.items():
  q=d[d.date_local==day];date_counts[day]=dict(log_spreadsheet_row=i+1,event=summary,eligible_hours=len(q),paired_zero=int(q.CT_and_shunt_zero_BCPM_positive.sum()),largest_CT_BCPM_W=float(q.abs_CT_BCPM_W.max()),largest_CT_shunt_W=float(q.abs_CT_shunt_W.max()))
 report=dict(log={'url':URL,'sha256':SHA,'bytes':p.stat().st_size},dates=date_counts,total=len(d),excluded=int(d.logged_date.sum()),retained=int((~d.logged_date).sum()),zero_CT_shunt_BCPM_positive=int(d.CT_and_shunt_zero_BCPM_positive.sum()),zeros_on_logged_dates=int((d.CT_and_shunt_zero_BCPM_positive&d.logged_date).sum()),CT_BCPM_over_500_W=int((d.abs_CT_BCPM_W>500).sum()),CT_BCPM_over_500_logged=int(((d.abs_CT_BCPM_W>500)&d.logged_date).sum()),CT_shunt_over_500_W=int((d.abs_CT_shunt_W>500).sum()),CT_shunt_over_500_logged=int(((d.abs_CT_shunt_W>500)&d.logged_date).sum()))
 # Keep original CSV tokens; no rounding through a dataframe.
 screen=out/'log_screen';screen.mkdir(exist_ok=True)
 for stem in ['nist','nist_alt','nist_bcpm']:
  with (out/(stem+'.csv')).open(newline='') as src,(screen/(stem+'.csv')).open('w',newline='') as dst:
   rr=csv.DictReader(src);ww=csv.DictWriter(dst,fieldnames=rr.fieldnames,lineterminator='\n');ww.writeheader()
   for row,keep in zip(rr,~d.logged_date,strict=True):
    if keep:ww.writerow(row)
 (out/'source_log.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('native',type=Path);p.add_argument('results',type=Path);p.add_argument('--download',action='store_true');n=p.parse_args();run(n.native,n.results,n.download)
