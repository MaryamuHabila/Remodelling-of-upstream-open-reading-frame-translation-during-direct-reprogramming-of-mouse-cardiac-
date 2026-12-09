"""11 - Summarise the R DESeq2 cross-check (08_deltaTE_DESeq2_check.R) against the PyDESeq2 S1 run.
Writes r_py_same_class_pct, r_py_same_class_regulated_pct, r_py_te_rho, r_py_genes to results/numbers.json."""
import pandas as pd
from common import *

a = args(__doc__.splitlines()[0])
fr, fp = RESULTS / "R_deltaTE_S1.csv", RESULTS / "deltaTE_local_S1.csv"
if not (fr.exists() and fp.exists()):
    raise SystemExit("R check not run (results/R_deltaTE_S1.csv missing): delete the R sentence in Methods")
r = pd.read_csv(fr).set_index("Gene"); p = pd.read_csv(fp).set_index("Gene")
norm = lambda s: s.astype(str).str.replace("_", " ").str.replace("not significant", "ns")
g = r.index.intersection(p.index)
a_, b_ = norm(r.loc[g, "class"]), norm(p.loc[g, "class"])
same = a_ == b_
reg = (a_ != "ns") | (b_ != "ns")
x, y = r.loc[g, "log2FC_TE"], p.loc[g, "dTE_log2FC"]
m = x.notna() & y.notna()
record(r_py_genes=int(len(g)), r_py_same_class_pct=round(100 * same.mean(), 1),
       r_py_same_class_regulated_pct=round(100 * same[reg].mean(), 1),
       r_py_te_rho=round(float(x[m].corr(y[m], method="spearman")), 3))
rho = float(x[m].corr(y[m], method="spearman"))
record(r_py_te_rho_text=("> 0.99" if rho > 0.99 else f"= {rho:.2f}"))
print(f"genes {len(g)}; same class {100*same.mean():.1f}%; among regulated {100*same[reg].mean():.1f}%; TE rho {x[m].corr(y[m], method='spearman'):.3f}")
