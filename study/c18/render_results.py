from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
s=json.loads((root/'summary.json').read_text());items=list(s['domains'])
names=['Battery','Hydraulic power','PVDAQ','NIST CT','NIST shunt*','NIST BCPM*','WHUT pressure']
a=[s['domains'][d]['90'] for d in items];y=np.arange(len(items))
plt.rcParams.update({'font.size':9.2,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.2,4.25),gridspec_kw={'width_ratios':[1.1,1]})
ax.axvline(90,color='#888',ls='--',lw=1.2);ax.scatter([100*q['marginal_covered']/q['audit_n'] for q in a],y-.11,c='#26768d',label='Individual responses',marker='o',s=31)
ax.scatter([100*q['pair_covered']/q['pairs_n'] for q in a],y+.11,c='#bc8840',label='Measured differences',marker='s',s=27)
ax.set_yticks(y,names);ax.set_ylim(len(y)-.45,-.6);ax.set_xlim(0,104);ax.set_xlabel('Empirical coverage (%)');ax.set_title('(a) Predictive coverage',loc='left',fontweight='bold');ax.grid(axis='x',alpha=.22);ax.legend(loc='lower left',bbox_to_anchor=(0,-.31),ncol=1,frameon=False,fontsize=8.5)
left=np.zeros(len(a))
for label,color,values in [('SCP only','#B66D35',[q['cp_calls']-q['both'] for q in a]),('Both','#317580',[q['both'] for q in a]),('MCSA only','#7B9D5B',[q['mcsa_calls']-q['both'] for q in a])]:
    bx.barh(y,values,left=left,height=.52,color=color,label=label)
    for iy,(n,l) in enumerate(zip(values,left)):
        if n>=7:bx.text(l+n/2,iy,str(n),ha='center',va='center',color='white' if color!='#7B9D5B' else '#14231b',fontsize=8.2,fontweight='bold')
    left+=values
for iy,tot in enumerate(left):
    bx.text(tot+1.5,iy,str(int(tot)),va='center',fontsize=8)
bx.set_yticks(y,[]);bx.set_ylim(len(y)-.45,-.6);bx.set_xlim(0,max(left)*1.18);bx.set_xlabel('Supported contrasts called');bx.set_title('(b) Distinct reporting decisions',loc='left',fontweight='bold');bx.grid(axis='x',alpha=.22);bx.legend(loc='lower left',bbox_to_anchor=(0,-.27),ncol=3,frameon=False,fontsize=8.5)
fig.subplots_adjust(left=.20,right=.98,top=.88,bottom=.26,wspace=.19)
fig.text(.20,.025,'* Repeated response definitions from the same NIST hours; not independent installations.',fontsize=8.4,color='#4B5563')
fig.savefig(out/'conformal.pdf',bbox_inches='tight');fig.savefig(out/'conformal.png',dpi=180,bbox_inches='tight');plt.close(fig)
