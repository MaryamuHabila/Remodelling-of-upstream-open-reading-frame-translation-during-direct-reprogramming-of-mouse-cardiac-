"""Figure 2 - 5' leader Ribo-seq reads are concentrated on a few genes and sites.

Inputs:
  1/counts_gene_raw_rpf.csv.zip            gene-level counts by region, one CSV per file
  eirnabio/diffleader_ribo.csv             Diff CDS/Leader, Ribo-seq, Day 0 vs Day 5
  eirnabio/diffleader_ribo_26to32.csv      same, 26-32 nt reads only
  eirnabio/diffleader_ribo_null.csv        replicate-swap comparison (rep1 vs rep2 groups)
  eirnabio/diffleader_rna.csv              same test run on RNA-seq
  eirnabio/pause_detection_single_day0.zip, pause_detection_single_day5*.zip  (Averages_*.csv)
Outputs: figures/<journal>/Fig2.*, results/leader_hotspots.csv, results/diffleader_summary.csv
"""
import numpy as np, pandas as pd, re
import matplotlib.pyplot as plt
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)
TOPN = 20  # genes per library that define the 'leader hotspot' set (my pick; reported in Methods)

cnt = counts_by_sample(find(a.qc, "counts_gene_raw_rpf.csv.zip"))
_rz = find(a.qc, "counts_gene_raw_rna.csv.zip", required=False)
if _rz is not None:
    for k, v in counts_by_sample(_rz).items():
        cnt.setdefault(k, v)
lead = {}
for s, d in cnt.items():
    col = [c for c in d.columns if c.startswith("5'UTR")][0]
    lead[s] = d.set_index("Gene")[col].groupby(level=0).sum()
lead = pd.DataFrame(lead).fillna(0)
cds = pd.DataFrame({s: d.set_index("Gene")[[c for c in d.columns if c.startswith("CDS")][0]].groupby(level=0).sum()
                    for s, d in cnt.items()}).fillna(0)

rows, curves = [], {}
for s in SAMPLES_RPF + SAMPLES_RNA:
    if s not in lead:
        continue
    v = lead[s].sort_values(ascending=False)
    cs = v.cumsum() / v.sum() * 100
    curves[s] = cs.values[:200]
    rows.append(dict(sample=s, leader_reads=int(v.sum()), top1_gene=v.index[0], top1_pct=round(cs.iloc[0], 1),
                     top10_pct=round(cs.iloc[9], 1), genes_for_50pct=int((cs < 50).sum() + 1),
                     genes_with_leader_reads=int((v > 0).sum())))
hs = pd.DataFrame(rows).set_index("sample")
hs.to_csv(RESULTS / "leader_hotspots.csv")
print(hs)
for s in hs.index:
    k = label(s).replace("-", "_")
    record(**{f"lead_top10_pct_{k}": float(hs.loc[s, "top10_pct"]),
              f"lead_genes50_{k}": int(hs.loc[s, "genes_for_50pct"])})
rp = hs.loc[[s for s in SAMPLES_RPF if s in hs.index]]
record(lead_top10_pct_rpf_min=float(rp.top10_pct.min()), lead_top10_pct_rpf_max=float(rp.top10_pct.max()))
rn = hs.loc[[s for s in SAMPLES_RNA if s in hs.index]]
if len(rn):
    record(lead_top10_pct_rna_min=float(rn.top10_pct.min()), lead_top10_pct_rna_max=float(rn.top10_pct.max()))

hot = set()
for s in SAMPLES_RPF:
    hot |= set(lead[s].sort_values(ascending=False).index[:TOPN])
pd.Series(sorted(hot)).to_csv(RESULTS / "leader_hotspot_genes.txt", index=False, header=False)
record(n_hotspot_genes=len(hot), hotspot_topn=TOPN)

# per-million-mapped leader reads of the union of the top-5 genes, Day 0 vs Day 5
tot = {s: cnt[s].drop(columns=[c for c in cnt[s].columns if not c.endswith("count")]).sum().sum() for s in cnt}
lpm = lead.div(pd.Series(tot)) * 1e6
top5 = []
for s in SAMPLES_RPF:
    top5 += list(lead[s].sort_values(ascending=False).index[:5])
top5 = list(dict.fromkeys(top5))[:10]

# ---------------- Diff CDS/Leader
def dl(name):
    p = find(a.eb, name, required=False)
    if p is None:
        return None
    d = read_csv(p)
    d["sig"] = d["Significant"].astype(str).str.lower().eq("true")
    return d
ribo, r2632, null, rna = (dl("diffleader_ribo.csv"), dl("diffleader_ribo_26to32.csv"),
                          dl("diffleader_ribo_null.csv"), dl("diffleader_rna.csv"))
summ = {}
for nm, d in [("Ribo-seq, all lengths", ribo), ("Ribo-seq, 26-32 nt", r2632),
              ("Replicate swap", null), ("RNA-seq", rna)]:
    if d is not None:
        summ[nm] = dict(tested=len(d), significant=int(d.sig.sum()),
                        sig_up=int((d.sig & (d["Fold change (log2)"] > 0)).sum()))
summ = pd.DataFrame(summ).T
sig_r = set(ribo.loc[ribo.sig, "Gene"])
sig_h = sig_r & hot
summ.loc["Ribo-seq, all lengths", "sig_hotspot"] = len(sig_h)
if r2632 is not None:
    summ.loc["Ribo-seq, 26-32 nt", "overlap_with_all_lengths"] = len(sig_r & set(r2632.loc[r2632.sig, "Gene"]))
if rna is not None:
    summ.loc["RNA-seq", "overlap_with_ribo"] = len(sig_r & set(rna.loc[rna.sig, "Gene"]))
summ.to_csv(RESULTS / "diffleader_summary.csv")
print(summ)
record(dl_tested=int(len(ribo)), dl_sig=int(ribo.sig.sum()),
       dl_sig_up=int((ribo.sig & (ribo["Fold change (log2)"] > 0)).sum()),
       dl_sig_hotspot=len(sig_h),
       dl_sig_null=int(null.sig.sum()) if null is not None else None,
       dl_tested_null=int(len(null)) if null is not None else None,
       dl_sig_2632=int(r2632.sig.sum()) if r2632 is not None else None,
       dl_overlap_2632=int(summ.loc["Ribo-seq, 26-32 nt", "overlap_with_all_lengths"]) if r2632 is not None else None,
       dl_sig_rna=int(rna.sig.sum()) if rna is not None else None,
       dl_overlap_rna=int(summ.loc["RNA-seq", "overlap_with_ribo"]) if rna is not None else None)
# genes that stay significant with 26-32 nt reads, are not hotspots and are not significant in RNA
keep = sig_r - hot
if r2632 is not None:
    keep &= set(r2632.loc[r2632.sig, "Gene"])
if rna is not None:
    keep -= set(rna.loc[rna.sig, "Gene"])
ribo[ribo.Gene.isin(keep)].sort_values("Fold change (log2)").to_csv(RESULTS / "diffleader_filtered_candidates.csv", index=False)
record(dl_filtered=len(keep))

# ---------------- top pause sites by region
def pause_regions(pattern):
    p = find(a.eb, pattern, required=False)
    if p is None:
        return None
    d = read_zip_member(p, ".csv") if False else None
    import zipfile
    with zipfile.ZipFile(p) as z:
        n = [x for x in z.namelist() if "Averages" in x][0]
        with z.open(n) as fh:
            d = pd.read_csv(fh)
    d.columns = [c.strip() for c in d.columns]
    d = d.sort_values("Pause Score", ascending=False)
    # adjacent nucleotides of one site are listed twice; keep one row per 3-nt window
    d["site"] = d["Tran"] + ":" + (d["Position"] // 3).astype(str)
    d = d.drop_duplicates("site")
    return d
pz = {"Day 0": pause_regions("pause_detection_single_day0*.zip"),
      "Day 5": pause_regions("pause_detection_single_day5*.zip")}
reg_tab = {}
for k, d in pz.items():
    if d is not None:
        top = d.head(100)
        reg_tab[k] = top["Region"].str.strip().value_counts(normalize=True) * 100
        record(**{f"pause_sites_{k[-1]}": int(len(d)),
                  f"pause_top100_leader_pct_{k[-1]}": round(float(reg_tab[k].get("5' Leader", 0)), 0)})
reg_tab = pd.DataFrame(reg_tab).fillna(0)
reg_tab.to_csv(RESULTS / "pause_top100_regions.csv")

# ---------------- figure
fig = new_fig(a.journal, "double", 165)
gs = fig.add_gridspec(2, 3, left=0.08, right=0.98, top=0.94, bottom=0.16, hspace=0.6, wspace=0.55,
                      width_ratios=[1, 1, 1])
ax = fig.add_subplot(gs[0, 0])
for s, cs in curves.items():
    col = C_D0 if s.startswith("Day0") else C_D5
    ls = "-" if s.endswith("rpf") else ":"
    ax.plot(np.arange(1, len(cs) + 1), cs, color=col, ls=ls, lw=1 if s.endswith("rpf") else 0.8,
            label=label(s) + (" Ribo" if s.endswith("rpf") else " RNA"))
ax.set_xscale("log"); ax.set_xticks([1, 10, 100], ["1", "10", "100"])
ax.set_xlabel("Genes ranked by leader reads"); ax.set_ylabel("Cumulative leader reads (%)")
ax.set_ylim(0, 102); ax.set_title("Few genes hold most leader reads")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=C_D0, label="Day 0"), Line2D([], [], color=C_D5, label="Day 5"),
                   Line2D([], [], color="black", label="Ribo-seq"), Line2D([], [], color="black", ls=":", label="RNA-seq")],
          loc="lower right", handlelength=1.6)
panel(ax, "A", dx=-0.3)

ax = fig.add_subplot(gs[0, 1:])
yy = np.arange(len(top5))
d0 = lpm.loc[top5, [s for s in SAMPLES_RPF if s.startswith("Day0")]].mean(axis=1)
d5 = lpm.loc[top5, [s for s in SAMPLES_RPF if s.startswith("Day5")]].mean(axis=1)
ax.barh(yy + 0.2, d0, 0.38, color=C_D0, label="Day 0")
ax.barh(yy - 0.2, d5, 0.38, color=C_D5, label="Day 5")
ax.set_yticks(yy, [g.capitalize() for g in top5], fontstyle="italic")
ax.invert_yaxis(); ax.set_xscale("log")
ax.set_xlabel("5' leader Ribo-seq reads per million mapped (mean of 2)")
ax.set_title("Largest leader read pile-ups by gene")
ax.legend(loc="lower right")
panel(ax, "B", dx=-0.12)

ax = fig.add_subplot(gs[1, 0:2])
x, y = ribo["Min mapped reads (log2)"], ribo["Fold change (log2)"]
ax.scatter(x[~ribo.sig], y[~ribo.sig], s=3, color="#CCCCCC", lw=0, label=f"not significant ({(~ribo.sig).sum():,})", rasterized=True)
m = ribo.sig & ~ribo.Gene.isin(hot)
ax.scatter(x[m], y[m], s=6, color="#E08214", lw=0, label=f"significant ({m.sum():,})")
m = ribo.sig & ribo.Gene.isin(hot)
ax.scatter(x[m], y[m], s=10, facecolor="none", edgecolor="black", lw=0.6,
           label=f"significant, leader hot-spot gene ({m.sum():,})")
ax.axhline(0, color="black", lw=0.5)
ax.set_xlabel("Minimum mapped reads, leader or CDS (log2)"); ax.set_ylabel("Change in CDS/leader ratio,\nday 5 vs day 0 (log2)")
ax.set_title("Differential CDS/leader ratio, Ribo-seq")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3, markerscale=1.5, handletextpad=0.2, columnspacing=0.8)
panel(ax, "C", dx=-0.1)

ax = fig.add_subplot(gs[1, 2])
labs = list(summ.index)
short = {"Ribo-seq, all lengths": "Ribo all", "Ribo-seq, 26-32 nt": "Ribo 26-32",
         "Replicate swap": "Rep. swap", "RNA-seq": "RNA"}
ax.bar(range(len(labs)), summ.significant.values, 0.65,
       color=["#E08214", "#E08214", "#BBBBBB", C_RNA][:len(labs)])
for i, v in enumerate(summ.significant.values):
    ax.text(i, v, f"{int(v)}", ha="center", va="bottom", fontsize=8)
ax.set_xticks(range(len(labs)), [short.get(l, l) for l in labs], rotation=30, ha="right")
ax.set_ylabel("Significant transcripts"); ax.set_title("Hits per comparison")
ax.margins(y=0.15)
panel(ax, "D", dx=-0.35)
save(fig, "Fig2", a.journal)

# supplementary: top-100 pause sites by region
if len(reg_tab):
    fig = new_fig(a.journal, "single", 70)
    ax = fig.add_axes([0.22, 0.25, 0.5, 0.62])
    order = ["5' Leader", "CDS Start", "CDS", "CDS Stop", "3' Trailer", "non-coding"]
    cols = ["#E08214", "#FDB863", "#2166AC", "#92C5DE", "#4DAC26", "#999999"]
    bottom = np.zeros(reg_tab.shape[1])
    for r, c in zip(order, cols):
        v = reg_tab.loc[r].values if r in reg_tab.index else np.zeros(reg_tab.shape[1])
        ax.bar(range(reg_tab.shape[1]), v, 0.6, bottom=bottom, color=c, label=r)
        bottom += v
    ax.set_xticks(range(reg_tab.shape[1]), reg_tab.columns)
    ax.set_ylabel("Top 100 pause sites (%)"); ax.set_ylim(0, 100)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1)
    save(fig, "S1_Fig", a.journal)
