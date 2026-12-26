"""Create the engineering metrology diagnostic from measured paired hourly responses."""
from pathlib import Path
import sys,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt,matplotlib.dates as mdates
import pandas as pd,numpy as np
def run(root,out):
 a,s,b=[pd.read_csv(root/(k+'.csv')) for k in ['nist','nist_alt','nist_bcpm']]
 d=pd.to_datetime(a.record,utc=True).dt.tz_convert('America/New_York');logged=d.dt.strftime('%Y-%m-%d').isin(json.load(open(root/'source_log.json'))['dates'])
 fig,axes=plt.subplots(2,1,figsize=(7.4,4.6),sharex=True,layout='constrained')
 for ax,v,title in [(axes[0],abs(a.target-s.target),'CT meter vs. shunt-labelled output'),(axes[1],abs(a.target-b.target),'CT meter vs. breaker-panel output')]:
  ax.scatter(d[~logged],v[~logged]+1,s=7,alpha=.6,color='#1B6175',linewidths=0,label='Other eligible hours')
  ax.scatter(d[logged],v[logged]+1,s=18,alpha=.9,color='#C8652E',linewidths=0,label='Provider-log event dates')
  ax.axhline(501,color='#555555',lw=.7,ls='--',label='500 W scenario')
  ax.set_yscale('log');ax.set_ylabel('|difference| + 1 (W)');ax.set_title(title,loc='left',fontsize=10,fontweight='bold');ax.grid(axis='y',alpha=.2)
  ax.spines[['top','right']].set_visible(False)
 axes[0].legend(ncols=3,loc='upper left',fontsize=7,frameon=False)
 axes[1].xaxis.set_major_locator(mdates.MonthLocator(interval=2));axes[1].xaxis.set_major_formatter(mdates.DateFormatter('%b %Y'));axes[1].set_xlabel('Local date, NIST Year 2')
 fig.savefig(out,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
