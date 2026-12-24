"""Check that every regenerated supplement table body appears in ESM_1.tex."""
from pathlib import Path
import re
G=Path(__file__).resolve().parents[1]/"generated"
bodies=lambda p:re.findall(r"\\midrule.*?\\bottomrule",(G/p).read_text(),re.S)
norm=lambda x:re.sub(r"\s+"," ",x)
a=[norm(x) for x in bodies("supplement_tables.tex")]; b=[norm(x) for x in bodies("ESM_1.tex")]
assert len(a)==len(b)==14 and a==b,(len(a),len(b),[i for i,(x,y) in enumerate(zip(a,b)) if x!=y])
print("All 14 supplement tables match the regenerated records.")
