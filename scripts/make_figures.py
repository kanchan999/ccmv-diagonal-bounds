"""Publication figures from preserved coauthor records; no solver runs.

Requires Python 3, matplotlib and numpy. Run after regenerate_tables.py.
PDFs are vector artwork. PNGs are previews; CSVs expose every plotted value.
"""
from pathlib import Path
import csv, json, statistics, os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/ccmv-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

P=Path(__file__).resolve().parents[1]
E=P/'results'; F=P/'generated'/'figures'; F.mkdir(parents=True,exist_ok=True)
def read(n):
    with (E/n).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
def export(name,rows):
    with (F/(name+'.csv')).open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def save(fig,name):
    fig.savefig(F/(name+'.pdf'),bbox_inches='tight',metadata={'Creator':'Matplotlib; preserved coauthor results','CreationDate':None})
    fig.savefig(F/(name+'.png'),bbox_inches='tight',dpi=180)
    plt.close(fig)
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,'axes.titlesize':10,
    'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,
    'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
colors={1:'#333333',2:'#0072B2',3:'#777777',4:'#D55E00','SDP':'#009E73','CPLEX':'#0072B2','Gurobi':'#009E73'}
markers={1:'o',2:'s',3:'^',4:'D','SDP':'v','CPLEX':'s','Gurobi':'^'}
data=read('exp2_runs.csv')
order={'port1':0,'port2':1,'port3':2,'port4':3,'50 stocks':4,'100 stocks':5}
cases=sorted({(r['Dataset'],int(r['k'])) for r in data},key=lambda c:(order[c[0]],c[1]))
def rows(c,m):return [r for r in data if r['Dataset']==c[0] and int(r['k'])==c[1] and int(r['Mode'])==m]
def med(rr,k):return statistics.median(float(r[k]) for r in rr)
def label(c):return c[0].replace('port','Port ')+' / '+str(c[1])
assert len(data)==216 and all(len(rows(c,m))==3 for c in cases for m in range(1,5))

# 1. Paired ratios, showing all configurations without treating timeouts as completion.
fig,axs=plt.subplots(1,2,figsize=(7.0,5.8),sharey=True,gridspec_kw={'wspace':.16})
out=[]
for idx,c in enumerate(cases):
    for j,m in enumerate([2,3,4]):
        rr=rows(c,m); done=all(int(r['Completed']) for r in rr)
        nr=med(rr,'Nodes')/med(rows(c,1),'Nodes') if done else None
        tr=med(rr,'OptTime')/med(rows(c,1),'OptTime') if done else None
        out.append(dict(Dataset=c[0],k=c[1],Mode=m,Completed=int(done),NodeRatio=nr,MedianTimeRatio=tr))
        if done:
            for ax,value in zip(axs,[nr,tr]):
                ax.plot(value,idx+(j-1)*.20,marker=markers[m],color=colors[m],ms=4.4,linestyle='none')
for ax in axs:
    ax.axvline(1,color='#333333',lw=.8,ls='--')
    ax.grid(axis='x',color='#dddddd',lw=.5)
    ax.set_axisbelow(True)
    for y in [2.5,5.5,7.5,9.5,13.5]:ax.axhline(y,color='#dddddd',lw=.6)
    ax.set_ylim(17.65,-.7)
axs[0].set_xlim(.15,1.12);axs[0].set_xticks([.2,.4,.6,.8,1])
axs[1].set_xlim(.65,2.85);axs[1].set_xticks([1,1.5,2,2.5])
axs[0].set_yticks(range(18),[label(c) for c in cases])
axs[0].set_ylabel('Dataset / cardinality k')
axs[0].set_title('(a) Completed node count')
axs[1].set_title('(b) Median optimization time')
for ax in axs:ax.set_xlabel('Ratio to M1 (lower is better)')
handles=[Line2D([],[],color=colors[m],marker=markers[m],ls='none',label=f'M{m}') for m in [2,3,4]]
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.56,1.01),ncol=3,frameon=False)
fig.subplots_adjust(top=.91,bottom=.1,left=.22,right=.99)
export('node_time_tradeoff',out);save(fig,'node_time_tradeoff')

# 2. Common-pool root-gap closure relative to the common feasible incumbent.
root=read('exp4_root_diagonals.csv')
mapping=[('Lambda_scaled',2,'M2'),('kw',3,'M3'),('kw_scaled',4,'M4'),('SDP_tracemax','SDP','Approx. trace-SDP')]
fig,ax=plt.subplots(figsize=(7,3.35));out=[]
for diagonal,key,name in mapping:
    yy=[]
    for c in cases:
        rr={r['Diagonal']:r for r in root if r['Dataset']==c[0] and int(r['k'])==c[1]}
        base=float(rr['Lambda']['RootLB_common']);v=float(rr[diagonal]['RootLB_common'])
        assert base>0
        incumbent=med(rows(c,1),'Objective')
        assert incumbent>base
        value=100*(v-base)/(incumbent-base);yy.append(value)
        out.append(dict(Dataset=c[0],k=c[1],Diagonal=diagonal,ReferenceBound=base,CommonPoolBound=v,Incumbent=incumbent,ImprovementPercent=100*(v/base-1),GapClosedPercent=value))
    for start,stop in [(0,3),(3,6),(6,8),(8,10),(10,14),(14,18)]:
        ax.plot(range(start,stop),yy[start:stop],marker=markers[key],color=colors[key],lw=.85,ms=4,label=name if start==0 else None)
for x in [2.5,5.5,7.5,9.5,13.5]:ax.axvline(x,color='#dddddd',lw=.7)
ax.axhline(0,color='#333333',lw=.7,ls='--')
ax.set_xticks(range(18),[label(c) for c in cases],rotation=55,ha='right')
ax.set_ylabel('Reference root gap closed (%)')
ax.set_ylim(-2.5,30);ax.set_yticks([0,10,20,30]);ax.set_xlim(-.5,17.5)
ax.grid(axis='y',color='#dddddd',lw=.5);ax.set_axisbelow(True)
ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.18),frameon=False)
fig.subplots_adjust(left=.095,right=.99,bottom=.32,top=.83)
export('root_bound_comparison',out);save(fig,'root_bound_comparison')

# 3. Thread-matched observations: ranges for custom medians, single commercial times.
custom=read('custom_1thread_runs.csv'); commercial=json.loads((E/'commercial_baseline.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(7,3.6),sharey=True,gridspec_kw={'wspace':.12});out=[]
for ax,n in zip(axs,[50,100]):
    for m in [1,4]:
        ts=[];lo=[];hi=[]
        for k in [4,6,8,10]:
            rr=[r for r in custom if r['Dataset']==f'{n} stocks' and int(r['k'])==k and int(r['Mode'])==m and float(r['b'])==.1]
            assert len(rr)==3 and all(r['Completed']=='1' and r['Threads']=='1' for r in rr)
            vals=[float(r['OptTime']) for r in rr];t=statistics.median(vals)
            ts.append(t);lo.append(t-min(vals));hi.append(max(vals)-t)
            out.append(dict(n=n,k=k,Method=f'M{m}',Time=t,Minimum=min(vals),Maximum=max(vals),Completed=1,Observations=3))
        ax.errorbar([4,6,8,10],ts,yerr=[lo,hi],color=colors[m],marker=markers[m],lw=1,ms=4,capsize=2,label=f'M{m}')
    for method,offset in [('CPLEX',-.07),('Gurobi',.07)]:
        rr=sorted([r for r in commercial if r['N']==n and r['Method']==method],key=lambda r:r['K'])
        solved=[r for r in rr if r['Completed']]
        ax.plot([r['K'] for r in solved],[r['Time'] for r in solved],color=colors[method],marker=markers[method],lw=1,ms=4,label=method)
        for r in rr:
            out.append(dict(n=n,k=r['K'],Method=method,Time=r['Time'],Minimum=None,Maximum=None,Completed=int(r['Completed']),Observations=1))
            if not r['Completed']:
                assert r['Time']==1800
                ax.plot(r['K']+offset,1800,marker='x',ms=6,mew=1.3,color=colors[method],linestyle='none')
    ax.axhline(1800,color='#777777',lw=.7,ls='--')
    ax.set_title(f'{n} stocks');ax.set_xlabel('Cardinality k');ax.set_xticks([4,6,8,10]);ax.set_xlim(3.6,10.4)
    ax.set_yscale('log');ax.set_ylim(.04,3800);ax.grid(axis='y',which='major',color='#dddddd',lw=.5);ax.set_axisbelow(True)
axs[0].set_ylabel('Reported solve time (s, log scale)')
axs[1].text(4.05,2170,'1800 s limit',fontsize=7,color='#555555')
handles,labels=axs[0].get_legend_handles_labels()
lookup=dict(zip(labels,handles));labels=['M1','M4','CPLEX','Gurobi'];handles=[lookup[k] for k in labels]
handles.append(Line2D([],[],color='#333333',marker='x',ls='none'));labels.append('Timeout')
fig.legend(handles,labels,ncol=5,loc='upper center',bbox_to_anchor=(.55,1.0),frameon=False)
fig.subplots_adjust(left=.10,right=.99,top=.81,bottom=.16)
export('commercial_times',out);save(fig,'commercial_times')

print('Created three vector PDF figures, previews, and auditable plotted-data CSVs.')
