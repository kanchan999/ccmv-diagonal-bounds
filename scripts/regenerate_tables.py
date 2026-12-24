"""Regenerate tables, supplement and reporting diagnostics from preserved records.
Python standard library only. This script does not run MATLAB or modify evidence.
"""
from pathlib import Path
import csv,json,math,statistics,re,hashlib
P=Path(__file__).resolve().parents[1];E=P/'results';G=P/'generated'/'tables';G.mkdir(parents=True,exist_ok=True)
def read(n):return list(csv.DictReader(open(E/n,encoding='utf-8-sig')))
a=read('exp2_runs.csv'); t=read('exp3_runs.csv'); d=read('exp4_root_diagonals.csv'); b=read('exp5a_runs.csv'); one=read('custom_1thread_runs.csv'); gu=read('gurobi_targetreturn_summary.csv')
base=json.loads((E/'commercial_baseline.json').read_text())
order={'port1':0,'port2':1,'port3':2,'port4':3,'50 stocks':4,'100 stocks':5}
cases=sorted({(r['Dataset'],int(r['k'])) for r in a},key=lambda x:(order[x[0]],x[1]))
def ds(s):return s.replace('port','Port~')
def group(rows,keys):
 z={}
 for r in rows:z.setdefault(tuple(r[k] for k in keys),[]).append(r)
 return z
def gmean(z):return math.exp(statistics.mean(math.log(v) for v in z))
def med(rows,f):return statistics.median(float(x[f]) for x in rows)
def line(x):return ' & '.join(map(str,x))+r' \\'
def table(cap,label,cols,head,body,placement='tbp',small=False):
 return '\\begin{table}['+placement+']\n\\centering\n'+''+'\\setlength{\\tabcolsep}{3pt}\n\\caption{'+cap+'}\n\\label{'+label+'}\n\\begin{tabular}{'+cols+'}\n\\toprule\n'+line(head)+'\n\\midrule\n'+'\n'.join(line(x) for x in body)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n'
def time(v):return f'{v:.2f}' if v>=1 else f'{v:.3f}'
def dag(v,done):return v+('' if done else r'$^{\dagger}$')
A=group(a,['Dataset','k','Mode']);O=group(one,['Dataset','k','Mode','b']);T=group(t,['Dataset','k','Mode']);D=group(d,['Dataset','k'])
get=lambda c,m:A[(c[0],str(c[1]),str(m))]
common=[c for c in cases if all(int(r['Completed']) for m in range(1,5) for r in get(c,m))]
assert len(a)==216 and len(common)==17 and sum(int(x['Completed']) for x in a)==213
assert len(one)==144 and all(x['Threads']=='1' and x['Completed']=='1' for x in one)
stats={};summary=[]
for m in range(1,5):
 nr=gmean([med(get(c,m),'Nodes')/med(get(c,1),'Nodes') for c in common]);tr=gmean([med(get(c,m),'OptTime')/med(get(c,1),'OptTime') for c in common]);comp=sum(all(int(r['Completed']) for r in get(c,m)) for c in cases)
 fewer=sum(med(get(c,m),'Nodes')<med(get(c,1),'Nodes') for c in common);fast=sum(med(get(c,m),'OptTime')<med(get(c,1),'OptTime') for c in common)
 stats[m]={'node_ratio':nr,'time_ratio':tr,'completed_configs':comp,'fewer_nodes':fewer,'faster':fast}
 summary.append([f'M{m}',f'{comp}/18',f'{nr:.4f}',f'{tr:.4f}',('--' if m==1 else f'{fewer}/17'),('--' if m==1 else f'{fast}/17')])
fr={}
fr['MODES']=table('Diagonal choices in the common search framework. A failed enlargement retains its starting diagonal.','tab:modes','cll',['Variant','Description','Diagonal'],[['M1','Reference',r'$\Lambda$'],['M2','Scaled reference',r'$\Lambda/f_\Lambda$'],['M3','Weighted',r'$K(w)$'],['M4','Scaled weighted',r'$K(w)/f_K$']])
fr['SUMMARY']=table('Completion in all three repetitions on the eighteen configurations, and geometric-mean ratios on the seventeen common completed configurations. Ratios use M1 as reference.','tab:common-summary','lrrrrr',['Variant','Completed','Node ratio','Time ratio','Fewer nodes','Faster'],summary)
rt=[];nt=[];rng=[];roots=[];support=[]
for c in cases:
 rt.append([ds(c[0]),c[1]]+[dag(time(med(get(c,m),'OptTime')),all(int(r['Completed']) for r in get(c,m))) for m in range(1,5)])
 nt.append([ds(c[0]),c[1]]+[dag(f"{int(med(get(c,m),'Nodes')):,}",all(int(r['Completed']) for r in get(c,m))) for m in range(1,5)])
 rng.append([ds(c[0]),c[1]]+[dag(f"{min(float(r['OptTime']) for r in get(c,m)):.2f}--{max(float(r['OptTime']) for r in get(c,m)):.2f}",all(int(r['Completed']) for r in get(c,m))) for m in range(1,5)])
 roots.append([ds(c[0]),c[1]]+[f"{float(get(c,m)[0]['RootLB']):.7f}" for m in range(1,5)])
 r=get(c,1)[0];assets=r['Assets'].strip('[]').replace('|',', ')
 assert len({x['Objective'] for m in range(1,5) for x in get(c,m)})==1
 support.append([ds(c[0]),c[1],f"{float(r['Objective']):.10f}",assets])
combined=[]
for c in cases:
 nodes=[];seconds=[]
 for m in range(1,5):
  done=all(int(r['Completed']) for r in get(c,m))
  nodes.append(dag(f"{int(med(get(c,m),'Nodes')):,}",done))
  seconds.append(dag(time(med(get(c,m),'OptTime')),done))
 combined.extend([line([ds(c[0]),c[1],'Nodes']+nodes),line(['','','Time (s)']+seconds),r'\addlinespace[3pt]'])
fr['TIMES']=r'\begin{table}[tbp]'+'\n'+r'\centering'+'\n'+r'\small\setstretch{1.0}\setlength{\tabcolsep}{4pt}'+'\n'+r'\caption{Node counts and median optimization times over three repetitions with MATLAB thread cap 24. Explicit metric rows identify each configuration. A dagger denotes a timeout in every repetition; its node count is the median number processed before termination, not a complete tree.}'+'\n'+r'\label{tab:runtime-all}'+'\n'+r'\begin{tabular}{lrlrrrr}\toprule'+'\n'+line(['Dataset',r'$k$','Metric','M1','M2','M3','M4'])+'\n'+r'\midrule'+'\n'+'\n'.join(combined)+'\n'+r'\bottomrule\end{tabular}\end{table}'+'\n'
tolstats={};tb=[]
for m in range(1,5):
 pp=[]
 for key,rr in T.items():
  if int(key[2])!=m:continue
  p={float(x['MultTol']):x for x in rr}
  if all(int(x['Completed']) for x in rr):pp.append(p)
 ratios={field:gmean([float(p[.01][field])/float(p[.1][field]) for p in pp]) for field in ['Nodes','OptTime','MultIters']};tolstats[m]=ratios
 tb.append([f'M{m}',len(pp),f"{ratios['Nodes']:.4f}",f"{ratios['OptTime']:.4f}",f"{ratios['MultIters']:.4f}"])
fr['TOLERANCE']=table('Sensitivity to tightening the multiplier tolerance from 0.1 to 0.01. Ratios are geometric means of tighter/default values over pairs completed at both settings. Each setting has one timing.','tab:tolerance','lrrrr',['Variant','Pairs','Node ratio','Time ratio','Iteration ratio'],tb)
labels=['Lambda','Lambda_scaled','kw','kw_scaled','SDP_tracemax'];rcommon=[];rown=[]
for c in cases:
 vv={r['Diagonal']:r for r in D[(c[0],str(c[1]))]}
 for target,field in [(rcommon,'RootLB_common'),(rown,'RootLB_own')]:target.append([ds(c[0]),c[1]]+[f"{float(vv[x][field]):.5f}" for x in labels])
pool_sizes={c:sum(int(r['MultItersOwn'])+1 for r in D[(c[0],str(c[1]))]) for c in cases}
rcommon=[row[:2]+[pool_sizes[c]]+row[2:] for c,row in zip(cases,rcommon)]
fr['ROOT']=table('Root lower bounds on a common finite multiplier pool. $P$ is the number of pool entries counting repetitions, not the number of distinct pairs. SDP denotes the approximate trace-SDP construction; its optimality is not certified.','tab:root-common','lrrrrrrr',['Dataset',r'$k$',r'$P$',r'$\Lambda$',r'Scaled $\Lambda$',r'$K(w)$',r'Scaled $K(w)$','SDP'],rcommon,small=True).replace(r'\centering',r'\centering\small')

B={(int(x['N']),int(x['K']),x['Method']):x for x in base};cb=[]
for n in [50,100]:
 for k in [4,6,8,10]:
  rr=[B[(n,k,m)] for m in ['CPLEX','Gurobi']]
  cb.append([n,k]+[time(med(O[(f'{n} stocks',str(k),str(m),'0.1')],'OptTime')) for m in [1,4]]+[dag(f"{x['Time']:.2f}",x['Completed']) for x in rr]+[f"{x['Gap']:.2f}" for x in rr])
fr['COMMERCIAL']=table('Single-thread comparison at $b=0.1$. Custom times are medians of three optimization times; commercial times are individual solver-reported times, in seconds. A dagger denotes a timeout. C/G gaps are CPLEX/Gurobi termination gaps in percent. All methods return matching incumbent objectives.','tab:commercial-baseline','rrrrrrrr',[r'$n$',r'$k$','M1','M4','CPLEX','Gurobi','C gap','G gap'],cb,small=True)
# Supplement: existing detailed records plus descriptive post-processing.
sup=r'''\documentclass[12pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage{amsmath,amssymb,booktabs,setspace}
\usepackage[hidelinks]{hyperref}
\onehalfspacing
\setlength{\emergencystretch}{1.5em}
\renewcommand{\thetable}{S\arabic{table}}
\begin{document}
\title{Online Supplement\\Diagonal Lower Bounds for Cardinality-Constrained\\Portfolio Optimization: Scaling, Reweighting,\\and Computational Trade-offs}
\author{Anup \and Yogesh Kumar \and Namita Srivastava \and Kanchan Rajwar}\date{}\maketitle
This supplement reports the detailed computational records accompanying the
main paper. A dagger denotes a time-limited search. Root bounds are not
final global bounds for interrupted searches. All indices refer to the
supplied file ordering. The repeated four-variant data use MATLAB thread cap
24; the commercial comparisons use one thread for every method.
'''
sup+=table('Common incumbent objectives and selected supports in the repeated four-variant study. M1, M2 and M4 complete every listed configuration. M3 times out at 100 stocks, $k=10$.','tab:s-support','lr rp{7.5cm}',['Dataset',r'$k$','Objective','Selected asset indices'],support,placement='ht',small=True)+r'\clearpage'+'\n'
sup+=table('Minimum--maximum optimization times in seconds over three repetitions, with MATLAB thread cap 24. The corresponding medians appear in the main paper.','tab:s-ranges','lrrrrr',['Dataset',r'$k$','M1','M2','M3','M4'],rng,placement='ht',small=True)+r'\clearpage'+'\n'
sup+=table('Completed node counts, identical across repetitions. The daggered entry is the median number of nodes processed before timeout, not a completed-tree size.','tab:s-nodes','lrrrrr',['Dataset',r'$k$','M1','M2','M3','M4'],nt,placement='ht',small=True)
x=get(('100 stocks',10),3);sup+='For the time-limited M3 configuration, processed nodes range from '+f"{min(int(r['Nodes']) for r in x):,}"+' to '+f"{max(int(r['Nodes']) for r in x):,}"+'.\n'+r'\clearpage'+'\n'
sup+=table('Root bounds returned by the finite multiplier procedure in the repeated four-variant campaign ($b=0.1$, default tolerance 0.1). These are identical across repetitions at the recorded precision.','tab:s-root','lrrrrr',['Dataset',r'$k$','M1','M2','M3','M4'],roots,placement='ht',small=True)+r'\clearpage'+'\n'
sup+=table('Root comparison using each diagonal\'s own finite multiplier search. SDP denotes the approximate trace-SDP construction. The main paper gives the common-pool comparison.','tab:s-own','lrrrrrr',['Dataset',r'$k$',r'$\Lambda$',r'Scaled $\Lambda$',r'$K(w)$',r'Scaled $K(w)$','SDP'],rown,placement='ht',small=True)+r'\clearpage'+'\n'
cost=[]
for dataset in order:
 rr=[r for r in d if r['Dataset']==dataset];cc={lab:[float(r['ConstrTime_s']) for r in rr if r['Diagonal']==lab] for lab in labels}
 cost.append([ds(dataset)]+[f'{statistics.mean(z):.6f}' for z in [cc['Lambda'],[v+w for v,w in zip(cc['Lambda'],cc['Lambda_scaled'])],cc['kw'],[v+w for v,w in zip(cc['kw'],cc['kw_scaled'])],cc['SDP_tracemax']]])
sup+=table('Recorded root construction costs in seconds, averaged over tested cardinalities within a dataset. Scaled columns include base construction plus scaling. Shared inverse construction is excluded from the four heuristic columns; SDP includes its own linear algebra. These are not end-to-end speed comparisons.','tab:s-cost','lrrrrr',['Dataset',r'$\Lambda$',r'Scaled $\Lambda$',r'$K(w)$',r'Scaled $K(w)$','SDP'],cost,placement='ht',small=True)
sup+=r'''The SDP diagonal is constructed once per dataset and reused across
cardinalities. Its reported time is consequently repeated, not an average
of independent SDP solves. All ninety root records report admissibility;
the numerical Cholesky and eigenvalue checks do not provide an SDP dual
gap or an exact-arithmetic certificate. Root-search and scoring times are
not included in this construction table.

Across all repeated M2 runs, scaling time is 43.0\% of total optimization
time; across M4 runs it is 34.9\%. These are accumulated, instrumented
routine times. There are 26,640,003 accepted scaling calls and zero
fallbacks across these two variants in this campaign. Calls can involve more
than one attempted factorization. The scaling instrumentation is retained
in the reported algorithm timings.
\clearpage
'''
for n in [50,100]:
 tr=[]
 for k in [4,6,8,10]:
  for m in range(1,5):
   pp={float(x['MultTol']):x for x in T[(f'{n} stocks',str(k),str(m))]};u,v=pp[.1],pp[.01]
   tr.append([k,f'M{m}']+[dag(f"{int(x['Nodes']):,}",int(x['Completed'])) for x in [u,v]]+[dag(time(float(x['OptTime'])),int(x['Completed'])) for x in [u,v]]+[f"{int(x['MultIters']):,}" for x in [u,v]])
 sup+=table(f'Tolerance comparison on the {n}-stock panel. Subscripts indicate multiplier tolerance. Iterations are accumulated over bound calls; time is in seconds. Objectives are unchanged at the reported precision.','tab:s-tol'+str(n),'rlrrrrrr',[r'$k$','Variant',r'$N_{0.1}$',r'$N_{0.01}$',r'$T_{0.1}$',r'$T_{0.01}$',r'$I_{0.1}$',r'$I_{0.01}$'],tr,placement='ht',small=True)+r'\clearpage'+'\n'
for target in [.05,.15]:
 cp=read(f'commercial_CPLEX_raw/CPLEX_b{target}/comparison_results.csv');cmap={(int(x['N']),int(x['K'])):x for x in cp};gmap={(int(x['n']),int(x['k'])):x for x in gu if float(x['b'])==target};cr=[]
 for n in [50,100]:
  for k in [4,6,8,10]:
   c=cmap[(n,k)];g=gmap[(n,k)];done=int(c['Completed']);c_gap=0 if done else 100*float(c['RelativeGap'])
   cr.append([n,k]+[time(med(O[(f'{n} stocks',str(k),str(m),str(target))],'OptTime')) for m in [1,4]]+[dag(f"{float(c['SolverTime']):.2f}",done),dag(f"{float(g['Runtime']):.2f}",g['Status']=='OPTIMAL'),f'{c_gap:.2f}',f"{100*float(g['MIPGap']):.2f}"])
 sup+=table(f'Single-thread comparison at $b={target}$. Custom times are medians of three runs; CPLEX and Gurobi times are individual solver times. C/G gaps are percentage termination gaps.','tab:s-target'+str(target).replace('.',''),'rrrrrrrr',[r'$n$',r'$k$','M1','M4','CPLEX','Gurobi','C gap','G gap'],cr,placement='ht',small=True)
sup+=r'''Objectives and supports coincide with the stock rows in Table~S1.
The requested commercial relative and absolute gaps are zero. For completed
CPLEX runs, the zero gap follows from the logged integer-optimal status;
the raw parser leaves the corresponding gap fields missing. Time-limited
CPLEX gaps above use the rounded percentages printed in its logs. Matching
incumbents do not establish that a time-limited solver certified optimality.
\clearpage
'''
# Last page: independent support checks and single-thread repetition range detail.
rr=[]
for n in [50,100]:
 for k in [4,6,8,10]:
  arr=[O[(f'{n} stocks',str(k),str(m),'0.1')] for m in [1,4]]
  rr.append([n,k]+[f"{min(float(x['OptTime']) for x in q):.3f}--{max(float(x['OptTime']) for x in q):.3f}" for q in arr]+[f"{int(q[0]['Nodes']):,}" for q in arr])
sup+=table('Single-thread custom repetition ranges at $b=0.1$, in seconds, and exact node counts. All three repetitions complete for each entry. Medians appear in the main paper.','tab:s-single-ranges','rrrrrr',[r'$n$',r'$k$','M1 range','M4 range','M1 nodes','M4 nodes'],rr,placement='ht',small=True)
sup+=r'''A check independent of the recorded match flags compares the 144
single-thread rows with the original CSVs. Every node count is identical,
and every objective agrees at the recorded decimal precision. All forty-eight
reported medians equal those recomputed from their three repetitions.
These observations concern the tested runs, not all machines or thread settings.

Solving the continuous portfolio problem on the recorded supports reproduces
the 344 original custom records (repeated, tolerance and additional-target
experiments) within $4.8\times10^{-11}$ in objective. Re-evaluating the sixteen
saved additional-target CPLEX portfolios gives maximum objective discrepancy
$2.3\times10^{-15}$, budget residual below $3.4\times10^{-16}$, and no return
or cardinality violation at the checks' numerical tolerance. These checks
validate incumbents, not every lower bound or pruning decision.

The eight stock portfolios have returns between 0.168760 and 0.207018
in input units. Thus all three tested targets are below their attained
returns. Time-limited node counts from the original additional-target
campaign are not interpreted as complete trees or as evidence of an
invariant search tree across targets.

\section*{Code, data, and reproduction}
The code and recorded results accompanying this paper are available at
\url{https://github.com/kanchan999/ccmv-diagonal-bounds}.
The \href{https://github.com/kanchan999/ccmv-diagonal-bounds/releases/tag/paper}{paper archive}
contains the files used for the reported results.
The repository contains MATLAB sources, benchmark inputs, recorded results,
and available commercial logs. Its README gives commands to verify the
records and regenerate the tables and figures without new optimization
runs; \texttt{docs/EVIDENCE.md} identifies missing baseline commercial logs.
Xu et al.'s original code and data are at
\url{https://github.com/INFORMSJoC/2022.0344}; their attribution and GPL-3.0
license are retained.
\end{document}
'''
from reporting_analysis import build_reporting_analysis
extra, reporting = build_reporting_analysis(E, G)
sup = sup.replace(r'\section*{Code, data, and reproduction}', extra + r'\section*{Code, data, and reproduction}')
for name,txt in fr.items():(G/(name.lower()+'.tex')).write_text(txt)
(G.parent/'supplement_tables.tex').write_text(sup)
all18={};scaling_diagnostics={}
for m in [2,4]:
 all18[m]={field:gmean([med(get(c,m),field)/med(get(c,1),field) for c in cases]) for field in ['Nodes','OptTime']}
 rows=[r for r in a if int(r['Mode'])==m]
 sums={field:sum(float(r[field]) for r in rows) for field in ['ScaleCalls','ScaleAttempts','ScaleAccepted','ScaleFallbacks','ScaleTime','Nodes','OptTime']}
 sums['RejectedTrials']=int(sums['ScaleAttempts']-sums['ScaleAccepted'])
 sums['TrialsPerCall']=sums['ScaleAttempts']/sums['ScaleCalls']
 sums['CallsPerProcessedNode']=sums['ScaleCalls']/sums['Nodes']
 scaling_diagnostics[m]=sums
(G/'statistics.json').write_text(json.dumps({'four_mode':stats,'all18_M1_M2_M4':all18,'scaling_diagnostics':scaling_diagnostics,'tolerance':tolstats,'counts':{'four_mode':len(a),'single_thread':len(one),'common_completed':len(common)}},indent=2))
print('Regenerated supplement tables, main tables, reporting diagnostics and statistics.')
