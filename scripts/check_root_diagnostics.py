"""Root and covariance diagnostics from preserved inputs; no solver runs.

1. Off-diagonal covariance entries (irreducibility at every node).
2. Accepted scaling as a share of the largest admissible scaling at the root.
3. Reconstruction of the 72 individual M1-M4 root multiplier searches,
   compared with results/exp4_root_diagonals.csv.
4. Ranking of the five root diagonals under both evaluation protocols.
"""
from pathlib import Path
import csv
import numpy as np
from openpyxl import load_workbook
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/"src"/"custom"/"data"
data={}
for i in range(1,5):
    data[f"port{i}"]=(np.loadtxt(D/f"port{i} covariance.txt"),np.loadtxt(D/f"port{i} mean.txt").ravel())
for n in (50,100):
    rows=list(load_workbook(D/f"{n} stocks.xlsx",read_only=True,data_only=True).active.iter_rows(values_only=True))
    cols=[j for j,h in enumerate(rows[0]) if isinstance(h,str) and h.strip()]
    X=np.array([[r[j] for j in cols] for r in rows[1:] if all(r[j] is not None for j in cols)],float)
    assert X.shape==(801,n)
    data[f"{n} stocks"]=(np.cov(X.T),X.mean(0))
def weights(A):
    z=np.zeros(len(A))
    for _ in range(20):
        w=np.exp(z-z.max()); g=1-w*(A.T@(1/(A@w))); m=np.linalg.norm(g)
        if m<1e-12: break
        z=z+.5*g/m
    return np.exp(z-z.max())
def accepted_factor(K,P,Q):
    s=np.sqrt(K); v=np.ones(len(K))/np.sqrt(len(K))
    for _ in range(20):
        u=s*(P@(s*v)); lam=np.linalg.norm(u); v=u/lam
    f=1.05*lam
    for _ in range(8):
        if not np.isfinite(f) or not 0 < f < 1: return 1.0
        try: np.linalg.cholesky(Q-np.diag(K/f)); return f
        except np.linalg.LinAlgError: f*=1.2
    return 1.0
def search(K,P,r,k,b=.1,tau=.1):
    e=np.ones(len(K)); a=P@e; p=P@r; eta,mu=0.0,-1/a.sum(); B=1/(2*a.sum()); etas=[]
    for _ in range(100000):
        c=mu*e-eta*r; m=P@c; J=np.argsort(K*m*m)[:len(K)-k]; KJ=np.zeros(len(K)); KJ[J]=K[J]
        f=.5*(KJ*m*m).sum()-.5*c@m+eta*b-mu; etas.append(eta); old,B=B,max(B,f)
        if abs(f-old)<=tau: return B,etas
        step=abs(mu); dm=m@(KJ*a)-m.sum()-1; de=-m@(KJ*p)+m@r+b
        mu,eta=mu+step*dm,max(0.0,eta+step*de)
    raise RuntimeError("Root search exceeded the iteration limit")
with (ROOT/"results"/"exp4_root_diagonals.csv").open(encoding="utf-8-sig") as stream:
    rec=list(csv.DictReader(stream))
assert len(rec)==90
names=("Lambda","Lambda_scaled","kw","kw_scaled"); worst=0; counts={}; zero=True
for name,(Q,r) in data.items():
    off=Q[~np.eye(len(Q),dtype=bool)]; assert (off!=0).all()
    P=np.linalg.inv(Q); P=(P+P.T)/2; A=abs(P); D_={}; share={}
    for base,w in (("Lambda",np.ones(len(Q))),("kw",weights(A))):
        K=w/(A@w); s=np.sqrt(K); rho=np.linalg.eigvalsh(P*np.outer(s,s))[-1]; f=accepted_factor(K,P,Q)
        D_[base]=K; D_[base+"_scaled"]=K/f; share[base]=100*rho/f
    print(f"{name}: off-diagonal covariances nonzero, min |q_ij|={abs(off).min():.1e}; accepted share M2={share['Lambda']:.2f}%, M4={share['kw']:.2f}%")
    for x in rec:
        if x["Dataset"]==name and x["Diagonal"] in names:
            assert abs(D_[x["Diagonal"]].sum()-float(x["Trace"]))<1e-6
            B,et=search(D_[x["Diagonal"]],P,r,int(x["k"])); worst=max(worst,abs(B-float(x["RootLB_own"])))
            assert len(et)==int(x["MultItersOwn"]); counts[len(et)]=counts.get(len(et),0)+1; zero&=all(v==0 for v in et)
print("Individual root searches by number of evaluations:",counts,"| eta=0 at every evaluated pair:",zero,f"| largest deviation from records: {worst:.2e}")
same=0; keys=sorted({(x["Dataset"],int(x["k"])) for x in rec})
for q in keys:
    g=[x for x in rec if (x["Dataset"],int(x["k"]))==q]
    assert {x["Diagonal"] for x in g}==set(names)|{"SDP_tracemax"}
    o=[[x["Diagonal"] for x in sorted(g,key=lambda x:-float(x[c]))] for c in ("RootLB_own","RootLB_common")]; same+=o[0]==o[1]
print(f"Complete ranking of the five diagonals identical under both protocols: {same}/{len(keys)}")
assert len(keys)==same==18 and zero and worst<1e-6
assert counts == {1:57,2:15}
