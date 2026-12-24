"""Descriptive analysis of preserved observations; no optimization is executed."""
import csv, json, math, statistics
from pathlib import Path

def build_reporting_analysis(evidence, generated):
    read=lambda n:list(csv.DictReader((evidence/n).open(encoding='utf-8-sig')))
    a=read('exp2_runs.csv');root=read('exp4_root_diagonals.csv');port=read('reconstructed_portfolios.csv')
    order={'port1':0,'port2':1,'port3':2,'port4':3,'50 stocks':4,'100 stocks':5}
    cases=sorted({(r['Dataset'],int(r['k'])) for r in a},key=lambda c:(order[c[0]],c[1]))
    rows=lambda c,m:[r for r in a if (r['Dataset'],int(r['k']),int(r['Mode']))==(*c,m)]
    med=lambda c,m,f:statistics.median(float(r[f]) for r in rows(c,m))
    common=[c for c in cases if all(r['Completed']=='1' for m in range(1,5) for r in rows(c,m))]
    corr=lambda x,y:statistics.correlation(x,y)
    audit=[]
    for c in cases:
        u=med(c,1,'Objective');b1=med(c,1,'RootLB');b4=med(c,4,'RootLB')
        cr={r['Diagonal']:float(r['RootLB_common']) for r in root if (r['Dataset'],int(r['k']))==c}
        assert u>b1 and u>cr['Lambda']
        audit.append(dict(Dataset=c[0],k=c[1],Incumbent=u,RunM1Root=b1,RunM4Root=b4,RunReferenceGapPercent=100*(u-b1)/u,RunGapClosedPercent=100*(b4-b1)/(u-b1),RunRelativeGainPercent=100*(b4/b1-1),NodeRatio=med(c,4,'Nodes')/med(c,1,'Nodes'),PoolM1Root=cr['Lambda'],PoolM4Root=cr['kw_scaled'],PoolGapClosedPercent=100*(cr['kw_scaled']-cr['Lambda'])/(u-cr['Lambda']),PoolRelativeGainPercent=100*(cr['kw_scaled']/cr['Lambda']-1)))
    with (generated/'root_gap_audit.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(audit[0]));w.writeheader();w.writerows(audit)
    logs=[math.log(r['NodeRatio']) for r in audit]
    correlations={k:corr([r[k] for r in audit],logs) for k in ['RunGapClosedPercent','RunRelativeGainPercent','PoolGapClosedPercent','PoolRelativeGainPercent']}
    gm=lambda vals:math.exp(statistics.mean(math.log(v) for v in vals))
    hard=[c for c in common if med(c,1,'OptTime')>=1]
    sensitivity={m:{'common_n':len(common),'ratio':gm([med(c,m,'OptTime')/med(c,1,'OptTime') for c in common]),'shift_10_ratio':gm([(med(c,m,'OptTime')+10)/(med(c,1,'OptTime')+10) for c in common]),'hard_n':len(hard),'hard_ratio':gm([med(c,m,'OptTime')/med(c,1,'OptTime') for c in hard])} for m in [2,3,4]}
    returns=[]
    for d in order:
        rr=[r for r in port if r['Dataset']==d]
        returns.append({'Dataset':d,'MinReturn':min(float(r['Return']) for r in rr),'MaxReturn':max(float(r['Return']) for r in rr),'MinSlack':min(float(r['Return'])-float(r['Target']) for r in rr)})
    assert all(r['MinSlack']>0 for r in returns)
    report={'root_gap_correlations':correlations,'time_sensitivity':sensitivity,'return_ranges':returns,'new_optimization_runs':0}
    (generated/'reporting_analysis.json').write_text(json.dumps(report,indent=2)+'\n')
    def table(caption,label,cols,head,body):
        line=lambda row:' & '.join(str(x) for x in row)+r' \\'+'\n'
        return r'\begin{table}[ht]\centering\small\setlength{\tabcolsep}{3pt}'+'\n'+r'\caption{'+caption+'}\n'+r'\label{'+label+'}\n'+r'\begin{tabular}{'+cols+r'}\toprule'+'\n'+line(head)+r'\midrule'+'\n'+''.join(line(row) for row in body)+r'\bottomrule\end{tabular}\end{table}'+'\n'
    ds=lambda name:name.replace('port','Port~')
    body=[[ds(r['Dataset']),r['k'],f"{r['Incumbent']:.4f}",f"{r['RunM1Root']:.4f}",f"{r['RunM4Root']:.4f}",f"{r['RunReferenceGapPercent']:.1f}",f"{r['RunGapClosedPercent']:.1f}",f"{r['NodeRatio']:.3f}"] for r in audit]
    tex=r'''\clearpage
\section*{Root-gap and timing diagnostics}
These diagnostics use the existing records. Let $U$ be the common feasible
incumbent, $B_{\mathrm{M1}},B_{\mathrm{M4}}$ the evaluated root bounds, and $N_{\mathrm{M1}},N_{\mathrm{M4}}$ the completed
node counts. Define $G_{\mathrm{M1}}=100(U-B_{\mathrm{M1}})/U$ and
$\mathrm{GC}_{\mathrm{M4}}=100(B_{\mathrm{M4}}-B_{\mathrm{M1}})/(U-B_{\mathrm{M1}})$. All denominators below are positive.
'''
    tex+=table(r'Actual four-variant root-search diagnostics, from the same records as Tables S1, S3, and S4. $G_{\mathrm{M1}}$ and $\mathrm{GC}_{\mathrm{M4}}$ are percentages; values are computed before rounding.','tab:s-root-gap','lrrrrrrr',['Dataset',r'$k$',r'$U$',r'$B_{\mathrm{M1}}$',r'$B_{\mathrm{M4}}$',r'$G_{\mathrm{M1}}$',r'$\mathrm{GC}_{\mathrm{M4}}$',r'$N_{\mathrm{M4}}/N_{\mathrm{M1}}$'],body)
    tex+=r'''Across these eighteen configurations, Pearson correlation with
$\log(N_{\mathrm{M4}}/N_{\mathrm{M1}})$ is $-0.838$ for $\mathrm{GC}_{\mathrm{M4}}$, compared with $0.105$ for
$(B_{\mathrm{M4}}-B_{\mathrm{M1}})/B_{\mathrm{M1}}$. Using the independently evaluated common-pool bounds
underlying Figure~4 gives $-0.861$ and $0.196$, respectively. Figure~4
and this table therefore have different multiplier protocols. The six
underlying dataset families are reused across cardinalities, and branching
can change across variants; these associations are descriptive, not causal.
\clearpage
'''
    body=[[f'M{m}',f"{v['ratio']:.4f}",f"{v['shift_10_ratio']:.4f}",f"{v['hard_ratio']:.4f}"] for m,v in sensitivity.items()]
    tex+=table('Sensitivity of median-time aggregation relative to M1. The first two columns use the same seventeen configurations completed by every variant. The final column uses the ten of those configurations whose M1 median is at least one second.','tab:s-time-sensitivity','lrrr',['Variant','Unshifted','10-second shift',r'$T_{\mathrm{M1}}\geq1$ s'],body)
    tex+=r'''The shifted ratio is
$\exp\{|\mathcal C|^{-1}\sum_{c\in\mathcal C}
\log[(\widetilde T_{M,c}+10)/(\widetilde T_{\mathrm{M1},c}+10)]\}$.
The shift is ten seconds in both numerator and denominator. It reduces
the influence of very short runs and is a descriptive sensitivity choice;
it does not replace the unshifted comparison. The subset column uses the
unshifted formula. None of these comparisons treats a timeout as a
completed solve.
'''
    body=[[ds(r['Dataset']),f"{r['MinReturn']:.6f}",f"{r['MaxReturn']:.6f}",f"{r['MinSlack']:.6f}"] for r in returns]
    tex+=table('Returns and minimum return slack in the saved support reconstructions. Repeated records do not add independent portfolios. Port 1--4 use target 0.1; stock records include targets 0.05, 0.1, and 0.15.','tab:s-return-slack','lrrr',['Dataset','Minimum return','Maximum return','Minimum slack'],body)
    tex+=r'''All reported portfolios have positive slack. This observation
concerns the recorded supports and targets; it establishes neither that
the return multiplier is zero at every branch-and-bound node nor global
equivalence to the problem with the return constraint deleted.

'''
    return tex,report
