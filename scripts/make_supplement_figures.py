"""Main-paper Figure 1 and supplement Figures S2-S5, from preserved records; no solver runs.

Run after regenerate_tables.py. Main-paper Figure 1 is computed from the exact two-asset
instance and needs no recorded data. Figure S1 is drawn in ESM_1.tex.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import minimize, minimize_scalar
ROOT=Path(__file__).resolve().parents[1]; R=str(ROOT/"results")+"/"; OUT=ROOT/"generated"/"figures"; OUT.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,"axes.axisbelow":True})
COL={1:"#333333",2:"#0072B2",4:"#D55E00"}; MK={1:"o",2:"s",4:"D"}; GRID=dict(color="#E6E6E6",lw=.6)
# ---------- Main-paper Figure 1: two-asset example ----------
Q=np.array([[5.,2],[2,4]]); a_=lambda x:Q@np.array([x,1-x])
def V(d):
    f=lambda p:.5*a_(p[1])@np.linalg.solve(Q-np.diag([p[0]*d[0],(1-p[0])*d[1]]),a_(p[1]))
    return min(minimize(f,(l,.6),bounds=[(1e-6,1-1e-6),(.55,3)],tol=1e-13).fun for l in(.2,.45,.7))
def P(d):
    f=lambda x:.5*np.array([x,1-x])@(Q-np.diag(d))@np.array([x,1-x])+.5*(np.sqrt(d[0])*abs(x)+np.sqrt(d[1])*abs(1-x))**2
    return min(minimize_scalar(f,bounds=(.55,1),method="bounded",options={"xatol":1e-11}).fun,minimize_scalar(f,bounds=(1,3),method="bounded").fun,f(.55),f(1))
x=np.linspace(.02,3.98,300); y=4-4/(5-x); v=np.array([V(d) for d in zip(x,y)]); pp=np.array([P(d) for d in zip(x,y)])
assert (v<=pp+1e-7).all() and v.max()<11/5
LA=(8/3,16/7); DS=(3,2); print("V(Lambda)",V(LA),"V(D*)",V(DS),"P(D*)",P(DS),"max V",v.max(),"at",x[v.argmax()],"max P",pp.max(),"min gap",(pp-v).min())
fig,ax=plt.subplots(1,2,figsize=(6.6,3.2))
xx=np.linspace(0,4,400); yy=np.where(xx<4,4-4/(5-xx),0)
ax[0].fill_between(xx,0,yy,color="#DCE9F3",lw=0); ax[0].plot(xx,yy,color=COL[2],lw=2)
for d,c,m,t,o in((LA,COL[1],"o",r"$\Lambda$",(-13,-12)),(DS,COL[4],"D",r"$D_*$",(7,4))):
    ax[0].plot(*d,m,ms=7,color=c,mec="white",mew=1,zorder=4); ax[0].annotate(t,d,xytext=o,textcoords="offset points",color="#222222")
t=np.linspace(1,4,2); ax[0].plot(xx,5-xx,"--",color="#888888",lw=1); ax[0].text(1.45,3.72,"$d_1+d_2=5$",color="#555555",fontsize=8,ha="left")
ax[0].text(1.1,1.3,"admissible\ndiagonals",ha="center",color="#444444"); ax[0].text(.12,2.72,"$K(w)$, $w>0$",color="#222222",fontsize=8.5)
ax[0].set(xlim=(0,4.3),ylim=(0,4.2),xlabel="$d_1$",ylabel="$d_2$"); ax[0].set_title("(a) Admissible diagonals",fontsize=9.5)
ax[1].plot(x,pp,color="#777777",lw=2,ls=(0,(5,2))); ax[1].plot(x,v,color=COL[2],lw=2)
ax[1].axhline(11/5,color="#999999",lw=.8,ls=":")
ax[1].plot(LA[0],V(LA),"o",ms=7,color=COL[1],mec="white",mew=1,zorder=4); ax[1].plot(DS[0],V(DS),"D",ms=7,color=COL[4],mec="white",mew=1,zorder=4)
ax[1].annotate(r"$\Lambda$",(LA[0],V(LA)),xytext=(-5,8),textcoords="offset points"); ax[1].annotate("$D_*$",(DS[0],V(DS)),xytext=(8,-3),textcoords="offset points")
i=60; ax[1].text(2.65,2.145,"perspective $P_D$",fontsize=8.5,color="#444444",va="center",ha="center"); ax[1].text(x[70],np.interp(x[70],x,v)-.085,"Lagrangian $V(D)$",fontsize=8.5,color="#222222"); ax[1].text(4.0,2.207,"$11/5$",fontsize=8,color="#555555",ha="right",va="bottom")
ax[1].set(xlabel="$d_1$ along the boundary",ylabel="optimized bound",xlim=(0,4.05)); ax[1].grid(axis="y",**GRID); ax[1].set_title("(b) Bounds along the boundary",fontsize=9.5)
fig.tight_layout(); fig.savefig(OUT/"two_asset_geometry.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"two_asset_geometry.png",dpi=180)
# ---------- S2: individual runs ----------
d=pd.read_csv(R+"exp2_runs.csv"); s=d[d.Dataset=="100 stocks"]; ks=[4,6,8,10]
fig,ax=plt.subplots(figsize=(6.2,2.9))
for j,k in enumerate(ks):
    ref=s[(s.k==k)&(s.Mode==1)].OptTime.median()
    for o,m in zip((-.22,0,.22),(1,2,4)):
        t=np.sort(s[(s.k==k)&(s.Mode==m)].OptTime)/ref
        ax.plot([j+o]*2,[t[0],t[-1]],color=COL[m],lw=1.5,alpha=.5); ax.plot([j+o]*3,t,MK[m],ms=5.5,color=COL[m],mec="white",mew=.8,label={1:"M1",2:"M2",4:"M4"}[m] if j==0 else None)
ax.axhline(1,color="black",lw=.8,ls="--"); ax.set_xticks(range(4)); ax.set_xticklabels([f"$k={k}$" for k in ks]); ax.grid(axis="y",**GRID)
ax.set_ylabel("Time / median M1 time"); ax.legend(frameon=False,ncol=3,loc="upper right"); fig.tight_layout(); fig.savefig(OUT/"supp_repetitions.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"supp_repetitions.png",dpi=180)
# ---------- S3: campaigns ----------
e3=pd.read_csv(R+"exp3_runs.csv"); e5=pd.read_csv(R+"exp5a_runs.csv"); med=s.groupby(["k","Mode"]).OptTime.median()
S=[("Main campaign (medians)",{k:(med[k,2],med[k,4],1) for k in ks})]
def grab(e,q):
    e=e[(e.n==100)&q]; return {k:(e[(e.k==k)&(e.Mode==2)].OptTime.iloc[0],e[(e.k==k)&(e.Mode==4)].OptTime.iloc[0],e[(e.k==k)&(e.Mode==2)].Completed.iloc[0]) for k in ks}
S+=[(r"Tolerance test, $\tau=0.1$",grab(e3,np.isclose(e3.MultTol,.1))),(r"Tolerance test, $\tau=0.01$",grab(e3,np.isclose(e3.MultTol,.01))),("Target $b=0.05$",grab(e5,np.isclose(e5.b,.05))),("Target $b=0.15$",grab(e5,np.isclose(e5.b,.15)))]
fig,axs=plt.subplots(1,4,figsize=(6.8,2.5),sharey=True,sharex=True)
for a,k in zip(axs,ks):
    for i,(n,q) in enumerate(S):
        m2,m4,c=q[k]; r=m4/m2; assert r<1
        a.plot([r,1],[i,i],color="#BBBBBB",lw=1.2,zorder=1); a.plot(r,i,"D",ms=6,color=COL[4],mfc=COL[4] if c else "white",mew=1.3,zorder=3)
        if not c: a.annotate("",(r-.075,i),(r-.018,i),arrowprops=dict(arrowstyle="->",color=COL[4],lw=1.2))
    a.axvline(1,color="black",lw=.8,ls="--"); a.set_title(f"$k={k}$",fontsize=9.5); a.set_xlim(.68,1.04); a.set_xticks([.7,.8,.9,1.0]); a.grid(axis="x",**GRID); a.tick_params(axis="x",labelsize=8)
axs[0].set_yticks(range(5)); axs[0].set_yticklabels([n for n,_ in S]); axs[0].set_ylim(4.5,-.5); fig.tight_layout(rect=(0,.05,1,1)); fig.text(.62,.02,"M4 time / M2 time",ha="center",fontsize=9); fig.savefig(OUT/"supp_campaigns.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"supp_campaigns.png",dpi=180)
# ---------- S4: scaling share ----------
order=["port1","port2","port3","port4","50 stocks","100 stocks"]; lab=[o.replace("port","Port ") for o in order]
g=d[d.Mode.isin([2,4])].groupby(["Dataset","Mode"])[["ScaleTime","OptTime"]].sum(); sh=(100*g.ScaleTime/g.OptTime).unstack()
print(sh.loc[order].round(1)); T=d[d.Mode.isin([2,4])].groupby("Mode")[["ScaleTime","OptTime"]].sum(); print(100*T.ScaleTime/T.OptTime)
fig,ax=plt.subplots(figsize=(6.2,2.7)); w=.34
for o,m in((-.18,2),(.18,4)):
    b=ax.bar(np.arange(6)+o,sh.loc[order,m],w,color=COL[m],label=f"M{m}"); ax.bar_label(b,fmt="%.0f",fontsize=8,padding=2,color="#333333")
ax.set_xticks(range(6)); ax.set_xticklabels(lab); ax.set_ylabel("Scaling share of time (%)"); ax.grid(axis="y",**GRID); ax.set_ylim(0,sh.values.max()*1.25); ax.legend(frameon=False,ncol=2,loc="upper right"); fig.tight_layout(); fig.savefig(OUT/"supp_scaling_share.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"supp_scaling_share.png",dpi=180)
# ---------- S5: gap closure ----------
q=pd.read_csv(R+"../generated/tables/root_gap_audit.csv"); G=[("Ports 1–4",q.Dataset.str.startswith("port"),"#009E73","^"),("50 stocks",q.Dataset=="50 stocks","#0072B2","s"),("100 stocks",q.Dataset=="100 stocks","#D55E00","D")]
fig,ax=plt.subplots(1,2,figsize=(6.6,3),sharey=True)
for a,c,xl,t in zip(ax,("RunGapClosedPercent","RunRelativeGainPercent"),("Root gap closed by M4 (%)","Relative bound improvement of M4 (%)"),("(a) Gap closure","(b) Relative improvement")):
    for n,mm,cc,mk in G: a.plot(q[mm][c],q[mm].NodeRatio,mk,ms=6.5,color=cc,mec="white",mew=.8,label=n)
    rr=np.corrcoef(q[c],np.log(q.NodeRatio))[0,1]; print(c,rr); a.set_xlabel(xl); a.grid(**GRID); a.set_title(f"{t}: $r={rr:.3f}$",fontsize=9.5); a.set_xlim(left=0)
ax[0].set_yscale("log"); ax[0].set_yticks([.3,.4,.5,.6,.8]); ax[0].set_yticklabels(["0.3","0.4","0.5","0.6","0.8"]); ax[0].minorticks_off(); ax[0].set_ylabel("Node ratio, M4 / M1 (log scale)"); ax[0].legend(frameon=False,loc="lower left",fontsize=8)
fig.tight_layout(); fig.savefig(OUT/"supp_gap_closure.pdf",metadata={"CreationDate":None}); fig.savefig(OUT/"supp_gap_closure.png",dpi=180)
