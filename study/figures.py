"""Rebuild vector figures, study summary and split tables."""
import sys,json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.ticker import PercentFormatter
root,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelcolor':'#1D3044','text.color':'#1D3044','axes.edgecolor':'#516372','xtick.color':'#254156','ytick.color':'#254156'})
ink,teal,gold,red,blue='#133453','#007D75','#BD7919','#B64339','#3975A5'
def save(name):
    plt.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.05)
    plt.close()
def grid(a,axis='y'):
    a.grid(axis=axis,color='#dfe6ed',linewidth=.6);a.set_axisbelow(True)
w=pd.read_csv(root/'windows_table.csv',float_precision='round_trip')
f=pd.read_csv(root/'fits.csv');finite=w[(w.anchor!='center')&(w.status=='finite')]
fig,(ax,bx)=plt.subplots(2,1,figsize=(7,3.65),layout='constrained',height_ratios=[1,1.35])
q=w[(w.anchor=='center')&(w.fold==4)&(w.family=='affine')&(w.feature=='pressure_bar')].iloc[0]
u,l=q.uf,float(q.lp)
ax.set(xlim=(1.08,1.43),ylim=(-.22,.91),yticks=[],xticks=[])
for i,j,t,col in [(1.08,u,'Incompatible',red),(u,l,'',teal),(q.upper_lp,1.43,'Both signs witnessed',ink)]:
    ax.barh(.40,j-i,left=i,height=.40,color=col)
    ax.text((i+j)/2,.4,t,ha='center',va='center',color='white',weight='bold')
for x,t in [(1.10636,'95th percentile   1.10636'),(1.38611,'Maximum   1.38611')]:
    ax.plot([x,x],[.03,.67],color=gold,lw=1.6);ax.text(x,-.02,t,ha='left' if x<1.2 else 'right',va='top',fontsize=8)
ax.set_title('A    Forward hydraulic audit    /    Pressure contrast, affine fit',loc='left',weight='bold',fontsize=10)
ax.annotate('Positive',xy=((u+l)/2,.6),xytext=((u+l)/2,.80),ha='center',color=teal,weight='bold',arrowprops=dict(arrowstyle='-',color=teal))
for sp in ax.spines.values():sp.set_visible(False)
bx.set_title('B    Guaranteed positive interval under response perturbation',loc='left',weight='bold',fontsize=10,pad=7)
for y,x in enumerate([.003,.002,.001,0]):
    i,j=u+x,l-x
    bx.plot([i,j],[y,y],lw=3,color=teal);bx.scatter([i,j],[y,y],s=34,facecolors=[teal,'white'],edgecolors=teal,zorder=3)
bx.set(yticks=range(4),yticklabels=['0.003','0.002','0.001','0'],ylabel='Radius (SD)',xlabel='Measurement tolerance (training output SD)',ylim=(-.55,3.55),xlim=(1.197,1.205))
grid(bx,'x');save('hydraulic')
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.2,3.1),layout='constrained')
for domain,label,color,marker in [('battery','Battery',blue,'o'),('hydraulic','Hydraulic',teal,'s'),('solar','PV',gold,'D')]:
    u0=finite[finite.domain==domain]
    ax.scatter(u0.uf,100*u0.relative_lb,label=f'{label}  ({len(u0)})',edgecolor=color,marker=marker,s=27,facecolor='none',lw=1.1)
ax.set(xlabel='Feasibility upper bound (SD)',ylabel='Guaranteed relative width (%)',yscale='log',ylim=(.002,6))
ax.legend(frameon=False,fontsize=8,loc='lower right');grid(ax)
ax.set_title('A    Finite operating windows',loc='left',weight='bold',fontsize=10)
x=np.sort(np.r_[0,finite.width_lb.to_numpy()/2,.05]);y=[(finite.width_lb>2*t).sum() for t in x]
bx.step(x,y,where='post',color=ink,lw=1.8)
for k in [0,.005,.01,.025,.05]:
    y=(finite.width_lb>2*k).sum();bx.scatter(k,y,c=gold,s=20,zorder=3);bx.annotate(str(y),(k,y),xytext=(3,5),textcoords='offset points',fontsize=8)
bx.set(ylim=(-2,60),xlim=(-.001,.053),xlabel='Response radius (SD)',ylabel='Positive inner widths remaining')
bx.set_title('B    Sensitivity of 52 windows',loc='left',weight='bold',fontsize=10)
grid(bx);save('width')
def load(k):return json.loads((root/(k+'.json')).read_text())
a=load('sampling_summary')['results']['all'];b=load('sampling_exact_summary')['all']
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.4,3.1),layout='constrained')
p=pd.read_csv(root/'pv_channel_pairs.csv');print('channels',p.columns.tolist())
pv=pd.read_csv(root/'pv_paired_inverter.csv');pm=pd.read_csv(root/'solar_meter_diagnostic.csv')
assert (pv.record==pm.record).all()
other=pv.group!=3
for good,col,txt in [(other,blue,'Other periods'),(~other,red,'2024 Q4')]:
    ax.scatter(pv.target[good]/1000,pm.target[good]/1000,s=4,alpha=.50,c=col,edgecolors='none',label=txt,rasterized=True)
ax.plot([0,4],[0,4],ls='--',c=ink,lw=1)
ax.set(xlabel='Inverter sum (MW)',ylabel='Signed meter (MW)',ylim=(-2.1,15.1))
ax.legend(frameon=False,fontsize=8,loc='upper left',markerscale=3);grid(ax)
ax.set_title('A    Matched PV hours',loc='left',weight='bold',fontsize=10)
for key,src,col,lab,mark in [('uniform',a,ink,'Random','o'),('consecutive',a,red,'Contiguous','s'),('leverage',a,blue,'Leverage','D'),('adaptive',b,teal,'Two stage','^')]:
    bx.plot([1,5,10,25,50],[100*v[key] for v in src.values()],lw=1.1,c=col,label=lab,marker=mark,ms=4)
bx.set(xlabel='Requested sample fraction (%)',xticks=[1,5,10,25,50],ylabel='Mandatory-row detection (%)',ylim=(10,103))
bx.legend(frameon=False,fontsize=8,loc='lower right');grid(bx)
bx.set_title('B    Fixed-record sampling',loc='left',weight='bold',fontsize=10)
save('channels')
lab={'battery':'Battery','hydraulic':'Hydraulic','solar':'PV'}
lines=[]
for k,v in a.items():
    lines.append(k+' & '+' & '.join(f'{100*z:.2f}' for z in [v[q] for q in ['uniform','stratified','consecutive','systematic','leverage']]+[b[k]['adaptive']])+r'\\')
(out/'designs.tex').write_text('\n'.join(lines))
lines=[]
for (d,k),m in f.groupby(['domain','fold']):
    r=m.iloc[0];lines.append(f'{lab[d]} & {k} & {r.n} & {r.q95:.3f} & {r.maximum:.3f} & {r.mean_rmse:.3f} & {m.rmse.min():.3f}--{m.rmse.max():.3f} & {m.full0.sum()}/{m.full1.sum()}'+r'\\')
(out/'splits.tex').write_text('\n'.join(lines))
lines=[]
models={'affine':'Affine','quadratic':'Quadratic','hinge_spline':'Spline','rbf':'RBF','tsk':'TSK'}
for r in f.itertuples():
    v=w[(w.family==r.family)&(w.fold==r.fold)&(w.domain==r.domain)&(w.anchor!='center')]
    line=f'{lab[r.domain]} & {r.fold} & {models[r.family]} & {r.nrmse:.4f} & {r.mae:.4f} & {r.rmse:.4f} & {int(r.grid0)}{int(r.grid1)} & {int(r.full0)}{int(r.full1)}'
    lines.append(line+' & '+' & '.join(str((v.status==a).sum()) for a in ['inherited','finite','no_interval','unsupported'])+r'\\')
(out/'fits.tex').write_text('\n'.join(lines))

# Ternary operating regions. The symbols distinguish the source of protection.
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgba
q=w[(w.domain=='hydraulic')&(w.fold==4)&(w.h==.25)&(w.anchor!='center')]
fig,axes=plt.subplots(1,3,figsize=(7.3,2.55),sharey=True)
fig.subplots_adjust(wspace=.12,left=.167,bottom=.23,top=.79,right=.98)
for ax,(field,lab0) in zip(axes,[('pressure_bar','Pressure'),('flow_l_min','Flow'),('temp_degC','Temperature')]):
    ax.set_xlim(0,3);ax.set_ylim(5,0);ax.set_title(lab0,weight='bold',pad=8)
    for i,fam in enumerate(models):
        for j,region in enumerate(['low','middle','high']):
            e=q[(q.feature==field)&(q.family==fam)&(q.anchor==region)].iloc[0]
            v=e.status
            bg={1:teal,-1:ink,0:'#E3E9EE'}[e.sign]
            if v=='finite':bg='#AE5E12'
            if v=='unsupported':bg='white'
            s={1:'+',-1:'−',0:'·'}[e.sign]
            if v=='unsupported':s='×'
            ax.add_patch(Rectangle((j,i),1,1,facecolor=bg,edgecolor='white',lw=1.15))
            ax.text(j+.5,i+.50,s,ha='center',va='center',fontsize=13,color='white' if e.sign else ink,fontweight='bold')
    ax.set_xticks([.5,1.5,2.5],['Low','Mid','High'],fontsize=8)
    ax.set_yticks(np.arange(5)+.5,list(models.values()),fontsize=8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():sp.set_visible(False)
for x,col,t in [(.025,teal,'Inherited +'),(.206,ink,'Inherited −'),(.40,'#AE5E12','Finite +'),(.55,'#E3E9EE','No inner interval'),(.815,'white','×   Excluded')]:
    fig.add_artist(Rectangle((x,.016),.017,.047,facecolor=col,transform=fig.transFigure))
    fig.text(x+.023,.038,t,va='center',fontsize=8)
save('operating')
