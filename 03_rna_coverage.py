"""Figure 3 - Day 5 RNA-seq coverage is shifted towards 3' ends.

Inputs:
  1/origin_tx_rpf.csv                (has RNA rows too)
  1/metagene_stop_rna.csv*           RNA-seq columns, reads around stop codons
  1/counts_tx_raw_rna.csv.zip        per-transcript 5'UTR / CDS / 3'UTR counts, one CSV per file
  eirnabio/silhouette_rna.csv, eirnabio/silhouette_ribo.csv
  eirnabio/deltaTE_main.zip          gene_lists/*.txt for the regulatory classes
Outputs: figures/<journal>/Fig3.*, results/rna_3prime_shift_by_gene.csv
"""
import numpy as np, pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)

ot = read_csv(find(a.qc, "origin_tx_rpf.csv")).set_index("Sample")
lead_c = [c for c in ot.columns if "leader" in c][0]; tr_c = [c for c in ot.columns if "trailer" in c][0]
rat = pd.DataFrame({"3' trailer / CDS": ot[tr_c] / ot["CDS"], "5' leader / CDS": ot[lead_c] / ot["CDS"]}).loc[SAMPLES_RNA]
rat.round(3).to_csv(RESULTS / "rna_region_ratios.csv")
for s in SAMPLES_RNA:
    k = label(s).replace("-", "_")
    record(**{f"rna_trailer_cds_{k}": round(float(rat.loc[s, "3' trailer / CDS"]), 2),
              f"rna_leader_cds_pct_{k}": round(float(rat.loc[s, "5' leader / CDS"] * 100), 2)})

mg = read_csv(find(a.qc, "metagene_stop_rna.csv*")).set_index("Position")

tx = counts_by_sample(find(a.qc, "counts_tx_raw_rna.csv.zip"))
frames = []
for s in SAMPLES_RNA:
    d = tx[s].copy()
    u5, cd, u3 = [[c for c in d.columns if c.startswith(p)][0] for p in ("5'UTR", "CDS", "3'UTR")]
    d = d[["Gene", "Transcript", u5, cd, u3]].rename(columns={u5: "u5", cd: "cds", u3: "u3"})
    d["sample"] = s
    frames.append(d)
txl = pd.concat(frames)
wide = txl.pivot_table(index=["Gene", "Transcript"], columns="sample", values=["u5", "cds", "u3"], aggfunc="sum").fillna(0)
tot = wide["u5"] + wide["cds"] + wide["u3"]
ok = (tot.min(axis=1) >= 20) & (wide["u3"].sum(axis=1) > 0)
share3 = (wide["u3"] / tot)[ok]
d0 = share3[[s for s in SAMPLES_RNA if s.startswith("Day0")]].mean(axis=1)
d5 = share3[[s for s in SAMPLES_RNA if s.startswith("Day5")]].mean(axis=1)
delta = (d5 - d0).rename("delta_3prime_share")
pos = float((delta > 0).mean() * 100)
w = stats.wilcoxon(d5, d0)
record(rna_tx_tested=int(ok.sum()), rna_3share_median_d0=round(float(d0.median() * 100), 1),
       rna_3share_median_d5=round(float(d5.median() * 100), 1), rna_3share_up_pct=round(pos, 1),
       rna_3share_wilcoxon_p=float(w.pvalue),
       rna_3share_wilcoxon_p_text=("< 10^−300^" if w.pvalue == 0 else (f"= {w.pvalue:.1e}" if w.pvalue < 0.001 else f"= {w.pvalue:.3f}")))
gene_delta = delta.groupby(level=0).median()
gene_delta.to_csv(RESULTS / "rna_3prime_shift_by_gene.csv")

sil = {}
for nm in ("rna", "ribo"):
    p = find(a.eb, f"silhouette_{nm}.csv", required=False)
    if p is not None:
        sil[nm] = read_csv(p)
for nm, d in sil.items():
    record(**{f"sil_{nm}_n": int(len(d)), f"sil_{nm}_dmax_neg_pct": round(float((d["D-max"] < 0).mean() * 100), 1)})

# classes from the platform's deltaTE output
zmain = find(a.eb, "deltaTE_main.zip")
cls = {}
for c in ["forwarded_up", "forwarded_down", "exclusive_up", "exclusive_down",
          "intensified_up", "intensified_down", "buffered_up", "buffered_down"]:
    for g in gene_list(zmain, c):
        cls[g] = c
gd = gene_delta.to_frame()
gd["class"] = [cls.get(g, "not significant") for g in gd.index]
groups = ["not significant", "forwarded_up", "forwarded_down", "buffered_up", "buffered_down"]
vals = [gd.loc[gd["class"] == g, "delta_3prime_share"].values * 100 for g in groups]
ns = gd.loc[gd["class"] == "not significant", "delta_3prime_share"]
for g in ["buffered_up", "buffered_down", "forwarded_up", "forwarded_down"]:
    v = gd.loc[gd["class"] == g, "delta_3prime_share"]
    if len(v) > 5 and len(ns) > 5:
        p = stats.mannwhitneyu(v, ns).pvalue
        record(**{f"shift3_{g}_median": round(float(v.median() * 100), 1), f"shift3_{g}_p": float(p),
                  f"shift3_{g}_n": int(len(v))})
record(shift3_nonsig_median=round(float(ns.median() * 100), 1) if len(ns) else None)

# ---------------- figure
fig = new_fig(a.journal, "double", 160)
gs = fig.add_gridspec(2, 3, left=0.08, right=0.98, top=0.94, bottom=0.12, hspace=0.85, wspace=0.55)

ax = fig.add_subplot(gs[0, 0])
x = np.arange(len(SAMPLES_RNA))
ax.bar(x, rat["3' trailer / CDS"], 0.65, color=[C_D0, C_D0, C_D5, C_D5])
ax.set_xticks(x, [label(s) for s in SAMPLES_RNA]); ax.set_ylabel("RNA-seq reads, 3' trailer / CDS")
ax.set_title("More 3' trailer reads at day 5"); ax.margins(y=0.1)
panel(ax, "A", dx=-0.3)

ax = fig.add_subplot(gs[0, 1:])
win = mg.loc[-100:300] if len(mg.loc[-100:300]) else mg
for s in SAMPLES_RNA:
    if s in win:
        y = win[s] / win[s].sum() * 100
        y = y.rolling(9, center=True, min_periods=1).mean()
        ax.plot(y.index, y.values, color=C_D0 if s.startswith("Day0") else C_D5, lw=0.9,
                ls="-" if "rep1" in s else "--", label=label(s))
ax.axvline(0, color="black", lw=0.5)
ax.set_xlabel("Position relative to stop codon (nt; 9-nt running mean)"); ax.set_ylabel("RNA-seq reads in window (%)")
ax.set_title("RNA-seq coverage around stop codons"); ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.3), handlelength=1.8)
panel(ax, "B", dx=-0.1)

ax = fig.add_subplot(gs[1, 0])
ax.hist(delta * 100, bins=np.linspace(-40, 40, 61), color=C_D5, alpha=0.85)
ax.axvline(0, color="black", lw=0.6)
ax.set_xlabel("Change in 3' UTR share of\nRNA-seq reads, day 5 - day 0 (%)"); ax.set_ylabel("Transcripts")
ax.set_title(f"{pos:.0f}% of transcripts shift 3'")
panel(ax, "C", dx=-0.3)

ax = fig.add_subplot(gs[1, 1])
bins = np.linspace(-6, 6, 49)
for nm, col in (("ribo", "#E08214"), ("rna", C_RNA)):
    if nm in sil:
        ax.hist(sil[nm]["D-max"].clip(-6, 6), bins=bins, histtype="step", lw=1.2, color=col,
                label="Ribo-seq" if nm == "ribo" else "RNA-seq", density=True)
ax.axvline(0, color="black", lw=0.6)
ax.set_xlabel("Silhouette D-max (day 5 vs day 0)"); ax.set_ylabel("Density")
ax.set_title("Shift of reads along transcripts"); ax.legend(loc="upper left")
panel(ax, "D", dx=-0.3)

ax = fig.add_subplot(gs[1, 2])
bp = ax.boxplot(vals, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="black"))
cmap = ["#BBBBBB", CLASS_COL["forwarded"], CLASS_COL["forwarded"], CLASS_COL["buffered"], CLASS_COL["buffered"]]
for b, c in zip(bp["boxes"], cmap):
    b.set_facecolor(c); b.set_alpha(0.8)
ax.axhline(0, color="black", lw=0.5)
ax.set_xticks(range(1, 6), ["n.s.", "fwd up", "fwd down", "buf up", "buf down"], rotation=35, ha="right")
ax.set_ylabel("3' UTR share change (%)"); ax.set_title("3' shift by regulatory class")
panel(ax, "E", dx=-0.35)
save(fig, "Fig3", a.journal)
