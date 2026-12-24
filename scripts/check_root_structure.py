"""Check irreducibility and sign balance of the root inverse for all six datasets.

Floating-point check of the statements after Theorem 9; no solver runs.
"""
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
D=Path(__file__).resolve().parents[1]/"src"/"custom"/"data"
Q={f"port{i}":np.loadtxt(D/f"port{i} covariance.txt") for i in range(1,5)}
for n in (50,100):
    rows=list(load_workbook(D/f"{n} stocks.xlsx",read_only=True,data_only=True).active.iter_rows(values_only=True))
    cols=[j for j,h in enumerate(rows[0]) if isinstance(h,str) and h.strip()]
    X=np.array([[r[j] for j in cols] for r in rows[1:] if all(r[j] is not None for j in cols)],float)
    assert X.shape==(801,n),X.shape
    Q[f"{n} stocks"]=np.cov(X.T)
for name,q in Q.items():
    P=np.linalg.inv(q); P=(P+P.T)/2; s=np.sign(P); c=np.sqrt(np.diag(P))
    nonzero=bool((P!=0).all()); balanced=bool(np.array_equal(s,np.outer(s[0],s[0])))
    print(f"{name}: n={len(q)}, all entries nonzero={nonzero}, balanced={balanced}, min scaled |entry|={(abs(P)/np.outer(c,c)).min():.1e}")
    assert nonzero and not balanced
