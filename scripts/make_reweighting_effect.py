"""Main-paper Figure 3 and Table 4 (M4 versus M2), from preserved records."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.size":9,"pdf.fonttype":42})
import sys, pandas as pd
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"generated"/"figures"; OUT.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(ROOT/"results"/"exp2_runs.csv")
d["Dataset"]=d["Dataset"].str.replace("port","Port ")
m=d.groupby(["Dataset","k","Mode"])[["Nodes","OptTime"]].median().unstack("Mode")
order=["Port 1","Port 2","Port 3","Port 4","50 stocks","100 stocks"]
DATA=[(f"{a} / {k}",r[("Nodes",2)],r[("Nodes",4)],r[("OptTime",2)],r[("OptTime",4)])
      for a in order for k,r in m.loc[a].iterrows()]
C="#D55E00"; y=range(len(DATA))
fig,ax=plt.subplots(1,2,figsize=(6.5,4.6),sharey=True)
for a,(i,j),t in zip(ax,((1,2),(3,4)),("(a) Completed node count","(b) Median optimization time")):
    for k,d in enumerate(DATA):
        v=d[j]/d[i]
        a.plot([1,v],[k,k],color="#BBBBBB",lw=1.2,zorder=1)
        a.plot(v,k,"D",ms=6,mec=C,mfc=C if v<1 else "white",mew=1.3,zorder=3)
    a.axvline(1,color="black",lw=.9,ls="--",zorder=2)
    for s in (2.5,5.5,7.5,9.5,13.5): a.axhline(s,color="#DDDDDD",lw=.6,zorder=0)
    a.set_title(t,fontsize=9.5); a.set_xlabel("M4 / M2 (below 1 favors M4)"); a.set_xlim(.65,1.35)
    a.grid(axis="x",color="#EEEEEE",lw=.6); a.set_axisbelow(True)
    for s in ("top","right"): a.spines[s].set_visible(False)
ax[0].set_yticks(list(y)); ax[0].set_yticklabels([d[0] for d in DATA]); ax[0].set_ylabel("Dataset / cardinality $k$")
ax[0].set_ylim(len(DATA)-.4,-.6)
fig.tight_layout(); fig.savefig(OUT/"reweighting_effect.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"reweighting_effect.png",dpi=180)

import numpy as np
t=pd.DataFrame(DATA,columns=["Configuration","NodesM2","NodesM4","TimeM2","TimeM4"])
t["NodeRatio"]=t.NodesM4/t.NodesM2; t["TimeRatio"]=t.TimeM4/t.TimeM2
t.to_csv(OUT/"reweighting_effect.csv",index=False)
gm=lambda v:100*(np.exp(np.log(v).mean())-1); is100=t.Configuration.str.startswith("100"); is50=t.Configuration.str.startswith("50")
rows=[(n,int(q.sum()),round(gm(t[q].NodeRatio),1),round(gm(t[q].TimeRatio),1),int((t[q].NodeRatio<1).sum()),int((t[q].TimeRatio<1).sum())) for n,q in
      (("Ports 1-4",~is100&~is50),("50 stocks",is50),("100 stocks",is100),("All",is100|~is100),("All except 100 stocks",~is100))]
o=pd.DataFrame(rows,columns=["Group","Configurations","NodeChangePercent","TimeChangePercent","FewerNodes","Faster"])
o.to_csv(ROOT/"generated"/"tables"/"reweighting_effect.csv",index=False); print(o.to_string(index=False))
