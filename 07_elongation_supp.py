"""S3 Fig - Codon-level occupancy and termination, day 0 vs day 5 (supporting the frame audit).

Inputs (eirnabio):
  single_Day0_1_Day0_2_Asite_codon.csv, single_Day5_1_Day5_2_Asite_codon.csv   (Codon occupancy exports)
  term_metagene_firststop.csv          (Group 1 = day 0, Group 2 = day 5; check the order you selected)
  Day0_rep1_and_2_rrts_single_all.csv, Day5_rep1_and_2_rrts_single_all.csv
Outputs: figures/<journal>/S3_Fig.*, results/codon_occupancy_d5_vs_d0.csv
The RRTS exports contain links with the project short code. Do NOT put the Link column in any
supplementary table: this script drops it.
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)
STOP = {"TAA", "TAG", "TGA"}

c0 = read_csv(find(a.eb, "single_Day0*Asite_codon.csv")).set_index("Codon")
c5 = read_csv(find(a.eb, "single_Day5*Asite_codon.csv")).set_index("Codon")
col = "Normalised count (A-site)"
d = pd.DataFrame({"day0": c0[col], "day5": c5[col]}).dropna()
d["stop"] = d.index.isin(STOP)
sense = d[~d.stop]
# express each condition relative to its own mean sense codon so that library depth and frame quality cancel
d["rel0"] = d.day0 / sense.day0.mean(); d["rel5"] = d.day5 / sense.day5.mean()
d["log2_d5_over_d0"] = np.log2(d.rel5 / d.rel0)
d.to_csv(RESULTS / "codon_occupancy_d5_vs_d0.csv")
st = d[d.stop]
record(stop_rel_occ_d0=round(float(st.rel0.mean()), 2) if len(st) else None,
       stop_rel_occ_d5=round(float(st.rel5.mean()), 2) if len(st) else None,
       codon_occ_spearman=round(float(sense[["day0", "day5"]].corr("spearman").iloc[0, 1]), 3))

tm = read_csv(find(a.eb, "term_metagene_firststop.csv"))
rr = {}
for k in ["Day0", "Day5"]:
    p = find(a.eb, f"{k}_rep1_and_2_rrts_single_all.csv", required=False)
    if p is not None:
        t = read_csv(p).drop(columns=["Link"], errors="ignore")
        t.to_csv(RESULTS / f"rrts_{k}.csv", index=False)
        rr[k] = t
record(**{f"rrts_n_{k}": len(v) for k, v in rr.items()})

fig = new_fig(a.journal, "double", 70)
gs = fig.add_gridspec(1, 3, left=0.08, right=0.98, top=0.88, bottom=0.2, wspace=0.6, width_ratios=[1, 1.4, 0.7])
ax = fig.add_subplot(gs[0])
ax.scatter(d.rel0[~d.stop], d.rel5[~d.stop], s=8, color="#7A7A7A", lw=0)
ax.scatter(d.rel0[d.stop], d.rel5[d.stop], s=16, color=C_D5, lw=0)
for cd, r in d[d.stop].iterrows():
    ax.annotate(cd.replace("T", "U"), (r.rel0, r.rel5), xytext=(3, 2), textcoords="offset points", fontsize=8, color=C_D5)
lim = [0, max(d.rel0.max(), d.rel5.max()) * 1.1]
ax.plot(lim, lim, ls=":", color="#999999", lw=0.6)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("A-site occupancy, day 0\n(relative to mean sense codon)")
ax.set_ylabel("A-site occupancy, day 5")
ax.set_title("A-site codon occupancy")
panel(ax, "A", dx=-0.3)

ax = fig.add_subplot(gs[1])
w = tm[(tm.Pos >= -60) & (tm.Pos <= 30)]
if len(w) == 0:
    print("termination metagene has no rows in -60..+30; plotting the full export"); w = tm
for g, c, lab in [("Group 1", C_D0, "Day 0"), ("Group 2", C_D5, "Day 5")]:
    tot = tm[[f"{g} minusframe", f"{g} inframe", f"{g} plusframe"]].sum(axis=1)
    y = (w[f"{g} inframe"] / tot.mean())
    ax.plot(w.Pos, y.rolling(3, center=True, min_periods=1).sum(), color=c, lw=0.9, label=lab)
ax.axvline(0, color="black", lw=0.5)
ax.set_xlabel("Position relative to stop codon (nt)"); ax.set_ylabel("In-frame reads\n(relative to window mean)")
ax.set_title("Termination metagene, in-frame reads"); ax.legend(loc="upper left")
panel(ax, "B", dx=-0.2)

ax = fig.add_subplot(gs[2])
ks = list(rr)
ax.bar(range(len(ks)), [len(rr[k]) for k in ks], color=[C_D0 if k == "Day0" else C_D5 for k in ks], width=0.6)
for i, k in enumerate(ks):
    ax.text(i, len(rr[k]) + 0.3, str(len(rr[k])), ha="center", va="bottom", fontsize=8)
ax.set_xticks(range(len(ks)), [k.replace("Day", "Day ") for k in ks]); ax.set_ylabel("Transcripts")
ax.set_title("Readthrough calls"); ax.margins(y=0.2)
ax.yaxis.get_major_locator().set_params(integer=True)
panel(ax, "C", dx=-0.6)
save(fig, "S3_Fig", a.journal)
print(d[d.stop])
