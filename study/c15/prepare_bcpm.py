"""Matched third response and tabular metrology evidence for C15."""
from pathlib import Path
import argparse,hashlib,json,urllib.request
import pandas as pd,numpy as np
FILE='2015-data-files_Elec-hour.csv'
URL='https://s3.amazonaws.com/nist-netzero/2015-data-files/Elec-hour.csv'
SHA='3ada5ec4f2ca8a00a32b83c0c6837496b2599ecf78e9624d5c0789f6a9241740'
def run(root,out,download=False):
 p=root/FILE
 if download and not p.exists():urllib.request.urlretrieve(URL,p)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
 d=pd.read_csv(p,usecols=['Timestamp','Elec_PowerPV1of2','Elec_PowerPV2of2'])
 d['record']=pd.to_datetime(d.Timestamp,utc=True).dt.strftime('%Y-%m-%dT%H:%M:%SZ')
 primary=pd.read_csv(out/'nist.csv')
 z=primary.merge(d,on='record',validate='one_to_one',how='left')
 legs=['Elec_PowerPV1of2','Elec_PowerPV2of2'];assert np.isfinite(z[legs]).all().all() and len(z)==len(primary)
 z['target']=z[legs].sum(1);# Preserve exact source predictor tokens so read/write rounding cannot shift a paired comparison.
 import csv
 with (out/'nist.csv').open(newline='') as src, (out/'nist_bcpm.csv').open('w',newline='') as dst:
  reader=csv.DictReader(src);writer=csv.DictWriter(dst,fieldnames=reader.fieldnames,lineterminator='\n');writer.writeheader()
  for row,power in zip(reader,z.target,strict=True):
   row['target']=repr(float(power));writer.writerow(row)
 (out/'bcpm_intake.json').write_text(json.dumps(dict(source=dict(url=URL,bytes=p.stat().st_size,sha256=SHA),full_hours=len(d),matched=len(z),leg_channels=legs,nonpositive=int((z.target<=0).sum()),max_W=float(z.target.max()),min_W=float(z.target.min())),indent=2))
 # Published numerical calibration results, distinct from individual 2015 meter certificates.
 # DOI 10.6028/NIST.TN.1854, Tables 3-9 and 3-10.
 pd.DataFrame({'power_factor':[1.]*15+[.9,.9],'current_A':[.10,.20,.25,.40,.50,.60,.75,1.,1.5,3.,5.,7.,9.,10.,11.,.25,1.] ,'k2_power_standard_error_percent':[5.6,2.6,1.8,1.5,1.1,2.2,1.5,1.,.7,.7,.7,.5,.6,1.6,.4,4.,.9]}).to_csv(out/'calibration_table39_excerpt.csv',index=False)
 # Actual table additionally includes 15 A row; preserve the documented subset above
 # and add independently transcribed pair (15 A, 1.0%) explicitly.
 d=pd.read_csv(out/'calibration_table39_excerpt.csv');d=pd.concat([d,pd.DataFrame([dict(power_factor=1.,current_A=15.,k2_power_standard_error_percent=1.)])],ignore_index=True).sort_values(['power_factor','current_A'],ascending=[False,True]);d.to_csv(out/'calibration_table39_excerpt.csv',index=False)
 pd.DataFrame({'BCPM_circuit_power_range_W':['less than 30','30 to 240','greater than 240'],'expanded_uncertainty_percent_k2':[5.,2.,1.]}).to_csv(out/'calibration_table310.csv',index=False)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('native',type=Path);a.add_argument('results',type=Path);a.add_argument('--download',action='store_true');n=a.parse_args();run(n.native,n.results,n.download)
