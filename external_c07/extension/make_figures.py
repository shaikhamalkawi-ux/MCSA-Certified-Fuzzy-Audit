from prepare import *
from bounds import avoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import sys
root=Path(sys.argv[1]);data=json.loads(Path(sys.argv[2]).read_text());out=Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8397a6','text.color':'#152f42','axes.labelcolor':'#152f42','xtick.color':'#334e60','ytick.color':'#334e60'})
blue='#135e8b';green='#0a7665';red='#b23d2c'
mid=[q for q in data['rows'] if q['eps']==.05 and q['full']=='EMPTY']
z=next(tasks(root,'Silverbox'));R=abs(z['Q']@z['b']-z['a']);t=z['tau'];ix=z['ix']
fig,ax=plt.subplots(figsize=(4.45,2.85));bins=np.array_split(np.arange(len(R)),400)
ii=np.array([k[R[k].argmax()] for k in bins]);ax.vlines(ii/1000,0,R[ii],lw=.7,color='#92b4c1');ax.scatter(ix/1000,R[ix],s=6,c=blue)
j=np.flatnonzero(R>t+.05);ax.scatter(j/1000,R[j],marker='v',s=11,c=red)
for y,lab,col in [(t,'τ',green),(t+.05,'τ + ε',red)]:
 ax.axhline(y,color=col,ls='--',lw=1);ax.text(.7,y+.006,lab,color=col)
ax.set(xlim=(0,40),ylim=(0,max(R)*1.1),xlabel='Eligible row (thousands)',ylabel='Absolute residual (training SD)')
fig.legend(handles=[Line2D([0],[0],lw=3,color='#92b4c1',label='Bin maximum'),Line2D([0],[0],color=blue,ls='',marker='o',ms=4,label='Grid'),Line2D([0],[0],color=red,ls='',marker='v',ms=4,label='Beyond τ + ε')],ncol=3,loc='upper center',frameon=False,fontsize=8.2,columnspacing=1.1,handlelength=1)
fig.tight_layout(rect=[0,0,1,.91]);fig.savefig(out/'silver.pdf',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(4.45,3.65))
for k,x in enumerate(mid):
 if k%2==0:ax.axhspan(k-.47,k+.47,color='#edf3f5',zorder=-1)
 for des,col,dy,marker in [('srs',blue,-.13,'o'),('phase',red,.13,'s')]:
  l,h=[100*x[des+'_'+b] for b in ['lo','hi']];ax.plot([l,h],[k+dy,k+dy],color=col,lw=2);ax.scatter([l,h],[k+dy,k+dy],s=14,color=col,marker=marker)
names={'A0':'NASA A0','A5':'NASA A5','S0':'Silverbox S0','S1':'Silverbox S1','D0':'DaRUS D0','D1':'DaRUS D1','D2':'DaRUS D2'}
ax.set_yticks(range(len(mid)),[names.get(x['label'],'L '+x['label']) for x in mid],fontsize=8.4);ax.set_ylim(len(mid)-.4,-.6);ax.set_xlim(-2,102);ax.grid(axis='x',lw=.5,color='#ccdbe0');ax.set_xlabel('Probability of a feasible sample (%)')
fig.legend(handles=[Line2D([],[],marker=m,color=c,label=l,lw=1.8,ms=4) for m,c,l in [('o',blue,'Random subset'),('s',red,'Shifted grid')]],ncol=2,frameon=False,loc='upper center',fontsize=8.7)
fig.tight_layout(rect=[0,0,1,.94]);fig.savefig(out/'risk.pdf',bbox_inches='tight');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(7.1,2.6))
for ax,n,k,lab in [(axs[0],751201,2,'Lyon 2254 / 42'),(axs[1],28641,1,'Lyon 2254 / 1100')]:
 s=np.unique(np.linspace(0,n,501).astype(int));v=[100*float(avoid(n,k,int(m))) for m in s];ax.plot(100*s/n,v,lw=2,c=blue)
 threshold=next(v['sample95'] for v in mid if v['full_rows']==n and v['mandatory']==k)
 ax.axhline(5,ls=':',color=green);ax.axvline(100*threshold/n,ls=':',color=green);ax.scatter([100*threshold/n],[100*float(avoid(n,k,threshold))],s=20,color=green);ax.annotate(f'{threshold:,} rows',(100*threshold/n,5),xytext=(-7,17),textcoords='offset points',ha='right',fontsize=8)
 ax.set(xlabel='Share inspected (%)',title=lab,xlim=(0,100),ylim=(0,102))
axs[0].set_ylabel('Avoidance probability (%)');fig.tight_layout();fig.savefig(out/'rare.pdf',bbox_inches='tight')

