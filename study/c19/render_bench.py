"""Plot protected direction counts by latent-class membership and radius."""
import argparse,csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
def main(src,dst):
    rows=list(csv.DictReader((Path(src)/"evaluations.csv").open()))
    data=[]
    for x in ("0","1/4","1/2"):
        rr=[r for r in rows if r["xi"]==x and r["robust_sign"] in ("POSITIVE","NEGATIVE")]
        a=sum(r["truth_in_robust"]=="True" for r in rr)
        b=sum(r["truth_in_robust"]=="False" and r["robust_sign"]==r["truth"] for r in rr)
        c=sum(r["truth_in_robust"]=="False" and r["robust_sign"]!=r["truth"] for r in rr)
        data.append((a,b,c))
    a,b,c=np.array(data).T
    plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","pdf.fonttype":42})
    fig,ax=plt.subplots(figsize=(7.2,3.1),layout="constrained")
    pos=np.arange(3);left=np.zeros(3,dtype=int)
    for v,col,label in [(a,"#166b72","Latent model included"),(b,"#849ca7","Excluded, direction agrees"),(c,"#b56730","Excluded, direction differs")]:
        ax.barh(pos,v,left=left,color=col,label=label,height=.56)
        for j,(w,l) in enumerate(zip(v,left)):ax.text(l+w/2,j,str(w),ha="center",va="center",color="white" if col!="#849ca7" else "#132f40",fontsize=9.3,fontweight="bold")
        left+=v
    for j,n in enumerate(left):ax.text(n+8,j,str(n),va="center",fontweight="bold")
    ax.set_yticks(pos,["0","0.25","0.50"]);ax.invert_yaxis();ax.set_ylabel("Response-error radius ξ")
    ax.set_xlabel("Protected direction calls (1,440 query/tolerance choices at each radius)")
    ax.set_xlim(0,635);ax.grid(axis="x",alpha=.17);ax.set_axisbelow(True)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.02),ncol=3,frameon=False,fontsize=8.3)
    d=Path(dst);d.mkdir(exist_ok=True,parents=True);fig.savefig(d/"bench.pdf",bbox_inches="tight");fig.savefig(d/"bench.png",dpi=180,bbox_inches="tight")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("src");p.add_argument("dst");a=p.parse_args();main(a.src,a.dst)
