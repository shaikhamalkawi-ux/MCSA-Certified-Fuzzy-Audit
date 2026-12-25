"""Rebuild the inherited C08 temporal comparison with embedded TrueType fonts."""
from pathlib import Path
import argparse,json
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype']=42
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
D={d['name']:d for f in a.base.glob('*.json') for d in [json.loads(f.read_text())]}
selected=['F16_SineSw','NanoDrone','FSM200','ARTS_0.1Hz','PAMY2_Fast_full','PAMY2_Slow_full']
fig,ax=plt.subplots(figsize=(5.3,3.1))
for j,(k,color,lab) in enumerate([('srs','#1765a2','Random'),('phase_grid','#369d78','Phase grid'),('window','#c75b2a','Window')]):
 for i,name in enumerate(selected):
  v=next(v for v in D[name]['temporal_sampling'][1]['bounds'] if v['b']==128 and v['design']==k)
  l,u=100*v['hit_lower'],100*v['hit_upper'];y=i+(j-1)*.21
  ax.plot([l,u],[y,y],color=color,linewidth=2.3,solid_capstyle='round')
  ax.plot([l,u],[y,y],'.',color=color,markersize=3,label=lab if i==0 else None)
ax.set_yticks(range(len(selected)),['F16 sweep','NanoDrone','FSM 200 mV','ARTS 0.1 Hz','PAMY2 Fast','PAMY2 Slow'])
ax.invert_yaxis();ax.set_xlim(0,101);ax.set_xlabel('Conditional detection probability (%)')
ax.grid(axis='x',alpha=.2);ax.legend(loc='upper center',bbox_to_anchor=(.5,-.25),ncol=3,fontsize=8,frameon=False)
ax.spines[['top','right']].set_visible(False);fig.subplots_adjust(left=.30,right=.98,bottom=.29,top=.96);fig.savefig(a.output);plt.close(fig)
