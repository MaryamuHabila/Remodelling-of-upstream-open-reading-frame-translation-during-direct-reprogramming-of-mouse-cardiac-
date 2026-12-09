"""Figure 1 - Ribo-seq library features differ between day 0 and day 5.

Inputs (folder '1' unless stated):
  readlen_region_rpf_counts.csv      read length x region counts (all Ribo-seq files)
  periodicity_aggregated_rpf.csv     per file, per read length, frame counts
  origin_tx_rpf.csv                  per file, reads by transcript region (transcript level)
  origin_gene_rpf.csv                per file, reads by region incl. OTHER (gene level)
  metagene_start_rpf_nooffset.csv    5' ends around start codons, per file
  nuc5_rpf_mapped.csv                5' nucleotide composition, per file
  eirnabio/utr3_periodicity.csv      % in-frame reads in CDS and 3' UTR, per file
Outputs: figures/<journal>/Fig1.*, results/fig1_*.csv, numbers in results/numbers.json
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)

# ---------------- data
rl = read_csv(find(a.qc, "readlen_region_rpf_counts.csv")).set_index("Readlength")
per = read_csv(find(a.qc, "periodicity_aggregated_rpf.csv"))
per.columns = ["file", "len", "f1", "f2", "f3"]
ot = read_csv(find(a.qc, "origin_tx_rpf.csv")).set_index("Sample")
og = read_csv(find(a.qc, "origin_gene_rpf.csv")).set_index("Sample")
mg = read_csv(find(a.qc, "metagene_start_rpf_nooffset.csv")).set_index("Position")
n5 = read_csv(find(a.qc, "nuc5_rpf_mapped.csv"))
u3 = utr3_breakdown(find(a.eb, "utr3_periodicity.csv"))

# ---------------- numbers
win = rl.loc[20:40]
rl_pct = win.div(win.sum()) * 100
modal = win.idxmax()
leader_col = [c for c in rl.columns if "leader" in c.lower()][0]
cds_col = [c for c in rl.columns if c.strip() == "CDS"][0]
record(rl_modal_leader=int(modal[leader_col]), rl_modal_cds=int(modal[cds_col]),
       rl_leader_24_pct=round(float(rl_pct.loc[24, leader_col]), 1),
       rl_cds_28to30_pct=round(float(rl_pct.loc[28:30, cds_col].sum()), 1))

per["tot"] = per[["f1", "f2", "f3"]].sum(axis=1)
srt = np.sort(per[["f1", "f2", "f3"]].values, axis=1)
per["score"] = 1 - srt[:, 1] / np.where(srt[:, 2] > 0, srt[:, 2], np.nan)
rows = []
for f in SAMPLES_RPF:
    d = per[per.file == f]
    m = d.loc[d.tot.idxmax()]
    rows.append(dict(sample=f, modal_len=int(m.len), score_modal=round(m.score, 2),
                     frac_25_35_in_28_30=round(d[d.len.between(28, 30)].tot.sum() / d.tot.sum() * 100, 1)))
ps = pd.DataFrame(rows).set_index("sample")
ps.to_csv(RESULTS / "fig1_periodicity_by_sample.csv")

otp = ot.div(ot.sum(axis=1), axis=0) * 100
ogp = og.div(og.sum(axis=1), axis=0) * 100
pd.concat([otp.add_prefix("tx_"), ogp.add_prefix("gene_")], axis=1).round(2).to_csv(RESULTS / "fig1_read_origin.csv")
u3c = u3[u3.Region.str.contains("CDS")].set_index("Filename")
u3u = u3[u3.Region.str.contains("UTR")].set_index("Filename")

for f in SAMPLES_RPF:
    k = label(f).replace("-", "_")
    record(**{f"score_{k}": float(ps.loc[f, "score_modal"]),
              f"modal_{k}": int(ps.loc[f, "modal_len"]),
              f"inframe_cds_{k}": round(float(u3c.loc[f, "inframe"]), 1),
              f"inframe_utr3_{k}": round(float(u3u.loc[f, "inframe"]), 1),
              f"leader_tx_pct_{k}": round(float(otp.loc[f].filter(like="leader").iloc[0]), 1),
              f"cds_tx_pct_{k}": round(float(otp.loc[f, "CDS"]), 1),
              f"cds_gene_pct_{k}": round(float(ogp.loc[f, "CDS"]), 1),
              f"other_gene_pct_{k}": round(float(ogp.loc[f].filter(like="OTHER").iloc[0]), 1),
              f"leader_cds_ratio_{k}": round(float(ot.loc[f].filter(like="leader").iloc[0] / ot.loc[f, "CDS"]), 2)})
c0 = n5[n5.Position == 0].set_index("Filename")
for f in SAMPLES_RPF:
    if f in c0.index:
        record(**{f"nuc5_C_{label(f).replace('-', '_')}": round(float(c0.loc[f, "C"]), 1)})

# ---------------- figure
fig = new_fig(a.journal, "double", 185)
gs = fig.add_gridspec(3, 2, left=0.08, right=0.98, top=0.95, bottom=0.07, hspace=0.95, wspace=0.32)

ax = fig.add_subplot(gs[0, 0])
regcols = {leader_col: "#E08214", cds_col: "#2166AC",
           [c for c in rl.columns if "trailer" in c.lower()][0]: "#4DAC26"}
for c, col in regcols.items():
    ax.plot(rl_pct.index, rl_pct[c], color=col, lw=1.2, label=c.strip().replace("s", "") if c != cds_col else "CDS")
ax.set_xlabel("Read length (nt)"); ax.set_ylabel("Reads in region (%)")
ax.set_title("Leader reads peak at 24 nt, CDS reads at 29 nt")
ax.legend(loc="upper right", handlelength=1.2)
ax.set_xlim(20, 40); ax.set_xticks(range(20, 41, 4)); ax.margins(y=0.05)
panel(ax, "A")

ax = fig.add_subplot(gs[0, 1])
for f in SAMPLES_RPF:
    d = per[(per.file == f) & per.len.between(25, 35)]
    col = C_D0 if f.startswith("Day0") else C_D5
    ls = "-" if "rep1" in f else "--"
    ax.plot(d.len, d.score, color=col, ls=ls, marker="o", ms=2.5, lw=1, label=label(f))
ax.set_xlabel("Read length (nt)"); ax.set_ylabel("Periodicity score")
ax.set_ylim(0, 1.05); ax.set_title("Triplet periodicity is weaker at day 0")
ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.27), handlelength=1.8, columnspacing=1)
panel(ax, "B")

ax = fig.add_subplot(gs[1, 0])
x = np.arange(len(SAMPLES_RPF)); w = 0.38
ax.bar(x - w / 2, [u3c.loc[f, "inframe"] for f in SAMPLES_RPF], w, color=[C_D0, C_D0, C_D5, C_D5], label="CDS")
ax.bar(x + w / 2, [u3u.loc[f, "inframe"] for f in SAMPLES_RPF], w, color="white",
       edgecolor=[C_D0, C_D0, C_D5, C_D5], hatch="////", lw=0.8, label="3' UTR")
ax.axhline(100 / 3, color="black", lw=0.6, ls=":")
ax.text(3.55, 100 / 3 + 1.5, "no frame", fontsize=8, ha="right")
ax.set_xticks(x, [label(f) for f in SAMPLES_RPF]); ax.set_ylabel("Reads in annotated frame (%)")
ax.set_ylim(0, 100); ax.set_title("In-frame CDS reads: day 0 below day 5")
ax.legend(loc="upper left", handlelength=1.2)
panel(ax, "C", dx=-0.2)

ax = fig.add_subplot(gs[1, 1])
order = SAMPLES_RPF + SAMPLES_RNA
regs = [c for c in ot.columns]
cols = {"leader": "#E08214", "Start": "#FDB863", "CDS": "#2166AC", "Stop": "#92C5DE", "trailer": "#4DAC26"}
bottom = np.zeros(len(order))
for c in regs:
    col = [v for k, v in cols.items() if k in c][0]
    vals = otp.loc[order, c].values
    ax.bar(np.arange(len(order)), vals, 0.75, bottom=bottom, color=col, label=c.strip())
    bottom += vals
ax.set_xticks(np.arange(len(order)), [label(s) for s in SAMPLES_RPF] + [label(s) for s in SAMPLES_RNA], rotation=0)
ax.text(1.5, 103, "Ribo-seq", ha="center", fontsize=8); ax.text(5.5, 103, "RNA-seq", ha="center", fontsize=8)
ax.set_ylabel("Mapped reads (%)"); ax.set_ylim(0, 110)
ax.set_title("Day 0 Ribo-seq reads fall mostly outside the CDS", pad=10)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, handlelength=1, columnspacing=0.8)
ax.tick_params(axis="x", labelsize=8)
panel(ax, "D")

ax = fig.add_subplot(gs[2, 0])
win_mg = mg.loc[-50:100]
if win_mg.empty: print("metagene window -50..100 not in file")
for f in SAMPLES_RPF:
    if f not in win_mg or win_mg[f].sum() == 0:
        continue
    y = win_mg[f] / win_mg[f].sum() * 100
    ax.plot(y.index, y.values, color=C_D0 if f.startswith("Day0") else C_D5,
            lw=0.7, ls="-" if "rep1" in f else "--", label=label(f))
ax.axvline(0, color="black", lw=0.5)
ax.set_xlabel("5' end position relative to start codon (nt)"); ax.set_ylabel("Reads in window (%)")
ax.set_title("Start-codon metagene of read 5' ends")
ax.legend(ncol=2, loc="upper left", handlelength=1.8)
panel(ax, "E")

ax = fig.add_subplot(gs[2, 1])
bottom = np.zeros(len(SAMPLES_RPF))
ncol = {"A": "#4DAC26", "C": "#2166AC", "G": "#E08214", "T": "#D6604D"}
present = [f for f in SAMPLES_RPF if f in c0.index]
bottom = np.zeros(len(present))
for nt, col in ncol.items():
    v = c0.loc[present, nt].values
    ax.bar(range(len(present)), v, 0.7, bottom=bottom, color=col, label=nt if nt != "T" else "U")
    bottom += v
ax.set_xticks(range(len(present)), [label(f) for f in present])
ax.set_ylabel("First nucleotide of read (%)"); ax.set_ylim(0, 100)
ax.set_title("First nucleotide of Ribo-seq reads")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4, handlelength=1)
panel(ax, "F")

save(fig, "Fig1", a.journal)
print(ps)
