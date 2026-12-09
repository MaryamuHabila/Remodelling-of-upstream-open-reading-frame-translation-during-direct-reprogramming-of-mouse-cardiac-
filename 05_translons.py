"""Figure 5 - Translated ORFs outside annotated CDSs, and how their detection tracks frame fidelity.

Inputs (eirnabio):
  Translon Explorer, single mode, all four Ribo-seq files pooled, one CSV per ORF type:
    'Upstream ORF Real.csv', 'Overlapping Upstream ORF Real.csv' (or 'overlapping UPSTREAM Open reading.csv'),
    'Nested ORF.csv', 'N-terminal extension.csv', 'non coding Real.csv',
    'overlapping  downstream ORF.csv', 'plus one frameshift.csv', 'readthrough.csv'
  per-library and per-condition uORF calls: single_Day0_1.csv, single_Day0_2.csv, single_Day0_pooled.csv,
    single_Day5_1.csv, single_Day5_2.csv, single_Day5_pooled.csv
  results/numbers.json from 01 (periodicity scores) and deltaTE_main.zip (classes of host genes)
Outputs: figures/<journal>/Fig5.*, results/translons_all_types.csv, results/uorf_host_genes.csv
"""
import numpy as np, pandas as pd, json
import matplotlib.pyplot as plt
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)

types = {"uORF": "Upstream ORF Real.csv", "Overlapping uORF": "*verlapping *pstream ORF Real.csv",
         "N-terminal extension": "N-terminal extension.csv", "Nested ORF": "Nested ORF.csv",
         "Non-coding RNA ORF": "non coding Real.csv", "Overlapping dORF": "overlapping*downstream ORF.csv",
         "+1 frameshift": "plus one frameshift.csv", "Readthrough": "readthrough.csv"}
alt = {"Overlapping uORF": "overlapping UPSTREAM Open reading.csv"}
tabs = []
for t, pat in types.items():
    p = find(a.eb, pat, required=False) or (find(a.eb, alt[t], required=False) if t in alt else None)
    if p is None:
        print("not found:", pat); continue
    d = translon_table(p); d["ORF type"] = t; tabs.append(d)
allt = pd.concat(tabs).drop_duplicates(["Transcript", "Start", "Stop"])
allt.to_csv(RESULTS / "translons_all_types.csv", index=False)
cnt = allt["ORF type"].value_counts().reindex(types.keys()).fillna(0).astype(int)
record(**{f"n_translon_{k.replace(' ', '_').replace('+', 'plus').replace('-', '_')}": int(v) for k, v in cnt.items()},
       n_translon_total=int(len(allt)))
up = allt[allt["ORF type"].isin(["uORF", "Overlapping uORF"])]
sc = up["Start codon"].value_counts()
record(n_uorf_all=int(len(up)), n_uorf_genes=int(up.Gene.nunique()),
       n_uorf_AUG=int(sc.get("ATG", 0)), n_uorf_CUG=int(sc.get("CTG", 0)), n_uorf_GUG=int(sc.get("GTG", 0)))

lib = {}
for k in ["Day0_1", "Day0_2", "Day0_pooled", "Day5_1", "Day5_2", "Day5_pooled"]:
    p = find(a.eb, f"single_{k}.csv", required=False)
    lib[k] = translon_table(p) if p is not None else None
nlib = {k: (len(v) if v is not None else np.nan) for k, v in lib.items()}
record(**{f"n_uorf_lib_{k}": int(v) for k, v in nlib.items() if v == v})
nums = json.loads(NUMBERS.read_text()) if NUMBERS.exists() else {}
score = {"Day0_1": nums.get("score_D0_1"), "Day0_2": nums.get("score_D0_2"),
         "Day5_1": nums.get("score_D5_1"), "Day5_2": nums.get("score_D5_2")}

g0 = set(lib["Day0_pooled"].Gene) if lib["Day0_pooled"] is not None else set()
g5 = set(lib["Day5_pooled"].Gene) if lib["Day5_pooled"] is not None else set()
record(n_uorf_both_days=len(g0 & g5), uorf_both_days=", ".join(sorted(g.capitalize() for g in g0 & g5)))

# deltaTE class of each host gene (platform, whole-transcript RNA) and robust core if present
z = find(a.eb, "deltaTE_main.zip")
cls = {}
for c in ["forwarded_up", "forwarded_down", "exclusive_up", "exclusive_down", "intensified_up",
          "intensified_down", "buffered_up", "buffered_down"]:
    for g in gene_list(z, c):
        cls[g] = c
core = pd.read_csv(RESULTS / "robust_core_genes.csv", index_col=0)["class"] if (RESULTS / "robust_core_genes.csv").exists() else pd.Series(dtype=str)
host = up.copy()
host["detected_day0_pooled"] = host.Gene.isin(g0)
host["detected_day5_pooled"] = host.Gene.isin(g5)
for k in ["Day5_1", "Day5_2"]:
    if lib[k] is not None:
        host[f"detected_{k}"] = [((lib[k].Transcript == t) & (lib[k].Start == s)).any() for t, s in zip(host.Transcript, host.Start)]
host["deltaTE_class_platform"] = host.Gene.map(cls).fillna("not significant")
host["robust_core_class"] = host.Gene.map(core).fillna("")
for fc in ["deltaRNA", "deltaRibo", "deltaTE"]:
    t = read_zip_member(z, f"fold_changes/{fc}.txt")
    if t is not None:
        t = t.set_index("Gene")
        host[f"{fc}_log2FC"] = host.Gene.map(t["log2FoldChange"]).round(2)
        host[f"{fc}_padj"] = host.Gene.map(t["padj"])
for g in ["JPH2", "ATP2A2", "BGN", "LOXL1", "HSPA5", "ATF5", "SLC35A4"]:
    r = host[host.Gene == g]
    if len(r):
        for fc in ["deltaRNA", "deltaRibo", "deltaTE"]:
            if f"{fc}_log2FC" in r:
                v = r[f"{fc}_log2FC"].iloc[0]
                if v == v:
                    record(**{f"{fc}_{g}": float(v)})
        record(**{f"class_{g}": r.deltaTE_class_platform.iloc[0].replace("_", " ")})
host.sort_values(["detected_day5_pooled", "Probability"], ascending=False).to_csv(RESULTS / "uorf_host_genes.csv", index=False)

# ---------------- figure
fig = new_fig(a.journal, "double", 150)
gs = fig.add_gridspec(2, 3, left=0.17, right=0.98, top=0.94, bottom=0.16, hspace=0.6, wspace=0.65,
                      width_ratios=[1.3, 0.8, 1.2])
ax = fig.add_subplot(gs[0, 0])
yy = np.arange(len(cnt))
ax.barh(yy, cnt.values, color="#4D4D4D", height=0.65)
for i, v in enumerate(cnt.values):
    ax.text(v * 1.1 if v > 0 else 0.6, i, str(v), va="center", fontsize=8)
ax.set_yticks(yy, cnt.index); ax.invert_yaxis(); ax.set_xscale("log"); ax.set_xlim(0.5, cnt.max() * 4)
ax.set_xticks([1, 10, 100], ["1", "10", "100"])
ax.set_xlabel("Translated ORFs (4 libraries pooled)"); ax.set_title("ORF types beyond annotated CDSs")
panel(ax, "A", dx=-0.62)

ax = fig.add_subplot(gs[0, 1])
cod = ["ATG", "CTG", "GTG"]
for i, t in enumerate(["uORF", "Overlapping uORF"]):
    v = up[up["ORF type"] == t]["Start codon"].value_counts().reindex(cod).fillna(0)
    ax.bar(np.arange(3) + (i - 0.5) * 0.38, v.values, 0.38, color=["#4D4D4D", "#BBBBBB"][i], label=t)
ax.set_xticks(range(3), ["AUG", "CUG", "GUG"]); ax.set_ylabel("ORFs")
ax.set_title("Start codons"); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
panel(ax, "B", dx=-0.45)

ax = fig.add_subplot(gs[0, 2])
for k in ["Day0_1", "Day0_2", "Day5_1", "Day5_2"]:
    if score[k] is not None and nlib[k] == nlib[k]:
        ax.scatter(score[k], nlib[k], s=30, color=C_D0 if k.startswith("Day0") else C_D5, zorder=3)
        ax.annotate(k.replace("Day", "D").replace("_", "-"), (score[k], nlib[k]), xytext=(4, 2),
                    textcoords="offset points", fontsize=8)
ax.set_xlabel("Periodicity score (modal length)"); ax.set_ylabel("uORFs called in library")
ax.set_title("uORF calls follow frame fidelity"); ax.set_xlim(0.4, 1.05); ax.margins(y=0.15)
panel(ax, "C", dx=-0.3)

ax = fig.add_subplot(gs[1, :])
show = host[host.detected_day5_pooled | host.detected_day0_pooled].drop_duplicates("Gene").sort_values("Gene")
if len(show) == 0:
    show = host.drop_duplicates("Gene").sort_values("Gene").head(25)
rows = ["detected_day0_pooled", "detected_Day5_1", "detected_Day5_2", "detected_day5_pooled"]
rows = [r for r in rows if r in show]
rlab = {"detected_day0_pooled": "Day 0 (pooled)", "detected_Day5_1": "D5-1", "detected_Day5_2": "D5-2",
        "detected_day5_pooled": "Day 5 (pooled)"}
for i, r in enumerate(rows):
    for j, v in enumerate(show[r].values):
        ax.scatter(j, i, s=28, color=(C_D0 if "0" in r.split("_")[1] else C_D5) if v else "white",
                   edgecolor="#999999", lw=0.5)
fam_col = {k: CLASS_COL[k.split("_")[0]] if k != "not significant" else "#FFFFFF" for k in set(show.deltaTE_class_platform)}
for j, c in enumerate(show.deltaTE_class_platform.values):
    ax.scatter(j, len(rows), s=34, marker="s", color=fam_col[c], edgecolor="#999999", lw=0.5)
ax.set_yticks(range(len(rows) + 1), [rlab[r] for r in rows] + ["deltaTE class"])
ax.set_xticks(range(len(show)), [g.capitalize() for g in show.Gene], rotation=90, fontstyle="italic")
ax.set_xlim(-0.7, len(show) - 0.3); ax.set_ylim(len(rows) + 0.6, -0.6)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.tick_params(length=0)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=CLASS_COL[f], label=f.capitalize()) for f in ["forwarded", "exclusive", "intensified", "buffered"]]
          + [Patch(facecolor="white", edgecolor="#999999", label="not significant")],
          loc="upper center", bbox_to_anchor=(0.45, -0.52), ncol=5, handlelength=1)
ax.set_title("uORFs per gene: where they were called and the host gene's deltaTE class")
panel(ax, "D", dx=-0.12, dy=1.08)
save(fig, "Fig5", a.journal)
print(cnt); print(nlib)
