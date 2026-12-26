"""Publication vector figures: read archived C15 results; no model fitting.
Usage: python study/c16/figures.py PRIMARY_RESULTS EXTENSION_RESULTS FIGURES_DIR
"""
import sys, json
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from zoneinfo import ZoneInfo
A,B,O=map(Path,sys.argv[1:]);O.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.titlesize':10,'axes.labelsize':9.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelcolor':'#1D3044','text.color':'#1D3044','axes.edgecolor':'#516372','xtick.color':'#254156','ytick.color':'#254156','mathtext.fontset':'dejavusans','savefig.dpi':400})
ink,teal,gold,red,blue,grey='#133453','#007D75','#BD7919','#B64339','#3975A5','#E7EDF1'
def title(ax,s):ax.set_title(s,loc='left',weight='bold',fontsize=10,pad=9)
def grid(ax,axis='y'):ax.grid(axis=axis,color='#D9E2E9',linewidth=.65);ax.set_axisbelow(True)
def save(fig,name):
 fig.savefig(O/(name+'.pdf'),bbox_inches='tight',pad_inches=.07,metadata={'Creator':'MCSA figure reproduction','Author':''});plt.close(fig)
# 1. Operational decision schematic (vector, no external imagery).
fig,ax=plt.subplots(figsize=(7.4,2.72));ax.set_xlim(0,12);ax.set_ylim(0,4.4);ax.axis('off')
def box(x,y,w,h,head,body,fill,edge):
 p=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.065,rounding_size=.11',linewidth=1.05,edgecolor=edge,facecolor=fill)
 ax.add_patch(p);ax.text(x+w/2,y+h-.26,head,ha='center',va='top',size=9.5,weight='bold',color=ink)
 ax.text(x+w/2,y+.36,body,ha='center',va='center',size=8.1,color=ink,linespacing=1.35)
def arrow(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=12,color='#526B7D',linewidth=1.05))
W=2.65; xs=[.17,3.18,6.19,9.2]
box(xs[0],2.78,W,1.43,'Fix the question','Frozen map and budgets\nCheck local input support','#F2F6F8',blue)
box(xs[1],2.78,W,1.43,'Screen the record','$R\\leq\\tau$ or $R>\\tau+\\epsilon$\nElse check feasibility','#F2F6F8',blue)
box(xs[2],2.78,W,1.43,'Certify both endpoints','$L_f\\leq f\\leq U_f$\n$L_s\\leq \\ell_s\\leq U_s$','#F2F6F8',blue)
box(xs[3],2.78,W,1.43,'Apply error radius','Verified inner interval\n$[U_f+\\xi,L_s-\\xi)$','#E2F1EE',teal)
for i in range(3):arrow((xs[i]+W+.05,3.49),(xs[i+1]-.06,3.49))
arrow((10.525,2.72),(10.525,2.27));ax.plot([2.02,10.525],[2.27,2.27],color='#526B7D',lw=1)
ax.text(6,2.48,'At the independently justified reporting tolerance',ha='center',fontsize=8.3,color=ink)
for x in [2.02,6.,10.525]:arrow((x,2.27),(x,1.76))
box(.16,.14,3.72,1.55,'Report strict direction','Supported and inside the\nverified common interval','#E2F1EE',teal)
box(4.14,.14,3.72,1.55,'Withhold the interpretation','Incompatible record or\nchecked contrary witness','#FCECE8',red)
box(8.67,.14,3.16,1.55,'Review / abstain','Insufficient support, bounds\nor measurement evidence','#FFF4DE',gold)
fig.subplots_adjust(left=.005,right=.995,top=.995,bottom=.005)
save(fig,'workflow')
# 2. Width distribution and erosion — no labels superimposed on data.
w=pd.read_csv(A/'windows_table.csv',float_precision='round_trip')
finite=w[(w.anchor!='center')&(w.status=='finite')]
assert len(finite)==52
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.4,3.5),layout='constrained')
for domain,label,color,marker in [('battery','Battery',blue,'o'),('hydraulic','Hydraulic',teal,'s'),('solar','PV',gold,'D')]:
 u=finite[finite.domain==domain];ax.scatter(u.uf,100*u.relative_lb,label=f'{label} ({len(u)})',edgecolor=color,marker=marker,s=32,facecolor='none',lw=1.2)
ax.set(xlabel='Feasibility upper bound (SD)',ylabel='Guaranteed relative width (%)',yscale='log',ylim=(.002,6))
ax.legend(frameon=False,fontsize=8.3,loc='upper right',borderaxespad=.65);grid(ax);title(ax,'A   Finite operating windows')
x=np.sort(np.r_[0,finite.width_lb.to_numpy()/2,.05]);y=[(finite.width_lb>2*t).sum() for t in x]
bx.step(x,y,where='post',color=ink,lw=1.7)
ks=[0,.001,.005,.01,.025,.05];counts=[int((finite.width_lb>2*k).sum()) for k in ks];assert counts==[52,42,24,12,5,0]
offset=[(9,7),(11,-3),(5,8),(5,8),(5,7),(-8,8)]
for k,n,(dx,dy) in zip(ks,counts,offset):
 bx.scatter(k,n,c=gold,s=27,zorder=3);bx.annotate(str(n),(k,n),xytext=(dx,dy),textcoords='offset points',fontsize=8.3,ha='right' if k==.05 else 'left')
bx.set(ylim=(-2,60),xlim=(-.001,.053),xlabel='Response radius (SD)',ylabel='Positive inner widths remaining');title(bx,'B   Sensitivity of 52 windows');grid(bx)
save(fig,'width')
# 3. Dedicated sampling comparison, distinct from measurement metrology.
a=json.loads((A/'sampling_summary.json').read_text())['results']['all'];b=json.loads((A/'sampling_exact_summary.json').read_text())['all']
fig,ax=plt.subplots(figsize=(6.85,3.2),layout='constrained')
for k,src,col,lab,mark,ls in [('uniform',a,ink,'Uniform random','o','-'),('consecutive',a,red,'Contiguous','s','--'),('leverage',a,blue,'Leverage','D','-'),('adaptive',b,teal,'Two-stage','^','-.')]:
 vals=[100*src[str(p)][k] if str(p) in src else 100*v[k] for p,v in zip([1,5,10,25,50],src.values())]
 ax.plot([1,5,10,25,50],vals,color=col,label=lab,marker=mark,linestyle=ls,lw=1.55,ms=5)
ax.set(xlabel='Requested sample fraction (%)',xticks=[1,5,10,25,50],ylabel='Mandatory-row hit probability (%)',ylim=(10,103),xlim=(-.5,52))
ax.legend(frameon=False,fontsize=9,loc='lower right',ncols=2);grid(ax)
save(fig,'sampling')
# 4. Combine the genuinely related PV measurement comparisons in one figure.
pv=pd.read_csv(A/'pv_paired_inverter.csv');pm=pd.read_csv(A/'solar_meter_diagnostic.csv');assert (pv.record==pm.record).all() and len(pv)==3565
a,s,b=[pd.read_csv(B/(k+'.csv')) for k in ('nist','nist_alt','nist_bcpm')]
assert len(a)==3170 and a.record.equals(s.record) and a.record.equals(b.record)
d=pd.to_datetime(a.record,utc=True).dt.tz_convert('America/New_York')
logged=d.dt.strftime('%Y-%m-%d').isin(json.loads((B/'source_log.json').read_text())['dates'])
assert logged.sum()==40
fig=plt.figure(figsize=(7.55,4.15),layout='constrained')
gs=fig.add_gridspec(2,2,width_ratios=[.95,1.25])
ax=fig.add_subplot(gs[:,0]);bx=fig.add_subplot(gs[0,1]);cx=fig.add_subplot(gs[1,1],sharex=bx)
for good,col,txt,marker in [(pv.group!=3,blue,'Other periods','o'),(pv.group==3,red,'2024 Q4','x')]:
 ax.scatter(pv.target[good]/1000,pm.target[good]/1000,s=6 if marker=='o' else 8,alpha=.55,c=col,marker=marker,linewidths=.45 if marker=='x' else 0,label=txt)
ax.plot([0,4.5],[0,4.5],ls='--',c=ink,lw=.9,label='Identity')
ax.set(xlabel='Inverter sum (MW)',ylabel='Signed meter (MW)',ylim=(-2.1,15.1));ax.legend(frameon=False,fontsize=8.2,loc='upper left',markerscale=1.8);grid(ax);title(ax,'A   PVDAQ: matched hours')
for q,v,lab in [(bx,abs(a.target-s.target),'B   NIST: CT vs. shunt-labelled'),(cx,abs(a.target-b.target),'C   NIST: CT vs. breaker panel')]:
 q.scatter(d[~logged],v[~logged]+1,s=6,alpha=.6,color='#1B6175',linewidths=0,label='Other eligible hours')
 q.scatter(d[logged],v[logged]+1,s=14,alpha=.94,color='#C8652E',marker='D',linewidths=0,label='Logged event dates',zorder=4)
 q.axhline(501,color='#666666',lw=.8,ls='--',label='500 W scenario')
 q.set_yscale('log');q.set_ylabel('$|\\Delta P|+1$ (W)',fontsize=8.5);title(q,lab);grid(q)
 q.set_ylim(.85,1.4e4)
 # Unobscured labels are supplied by a single figure-level legend.
cx.xaxis.set_major_locator(mdates.MonthLocator(interval=3,tz=ZoneInfo('America/New_York')))
cx.xaxis.set_major_formatter(mdates.DateFormatter('%b %y',tz=ZoneInfo('America/New_York')))
cx.set_xlabel('NIST local date');bx.tick_params(labelbottom=False)
handles=[Line2D([],[],marker='o',ls='',color='#1B6175',label='Other hours',markersize=4),Line2D([],[],marker='D',ls='',color='#C8652E',label='Log dates',markersize=4),Line2D([],[],ls='--',color='#666666',label='500 W scenario',lw=.8)]
# Place shared legend below the panels, outside all data.
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.71,-.005),frameon=False,ncol=3,fontsize=7.4,handlelength=1.1,columnspacing=.7)
save(fig,'pv_measurement_paths')
# Preserve the reviewer-friendly 95th/maximum pair separators in S3.
f=pd.read_csv(A/'fits.csv')
domains={'battery':'Battery','hydraulic':'Hydraulic','solar':'PV'}
families={'affine':'Affine','quadratic':'Quadratic','hinge_spline':'Spline','rbf':'RBF','tsk':'TSK'}
lines=[]
for r in f.itertuples():
 q=w[(w.family==r.family)&(w.fold==r.fold)&(w.domain==r.domain)&(w.anchor!='center')]
 n=[int((q.status==k).sum()) for k in ('inherited','finite','no_interval','unsupported')]
 assert sum(n)==27
 lines.append(f'{domains[r.domain]} & {r.fold} & {families[r.family]} & {r.nrmse:.4f} & {r.mae:.4f} & {r.rmse:.4f} & {int(r.grid0)}/{int(r.grid1)} & {int(r.full0)}/{int(r.full1)} & '+' & '.join(map(str,n))+r'\\')
(O/'fits.tex').write_text('\n'.join(lines)+'\n')
