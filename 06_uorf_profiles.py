"""Figure 6 - Frame-resolved Ribo-seq over 5' leaders of candidate genes, day 0 vs day 5.

Inputs (eirnabio):
  <GENE>_<transcript>_<code>_subcodon*.csv   Sub-codon profile exports, one per gene and condition.
        The file name must contain 'day5' for the day 5 export; anything else is read as day 0
        (e.g. 'ATP2A2_ENSMUST00000031423_ozO_subcodon.csv' = day 0).
  results/translons_all_types.csv            from 05_translons.py (ORF coordinates)
  optional: config/cds_coordinates.tsv       gene, transcript, cds_start, cds_stop (1-based, inclusive)
        If absent, the annotated CDS is taken as the longest AUG-initiated ORF in the exported
        sequence; check the printed coordinates against Transcriptome Info > ORF Table.
Outputs: figures/<journal>/Fig6.*, figures/<journal>/S2_Fig.*, results/uorf_cds_ratios.csv
Measures are within-transcript (uORF reads / CDS reads in the same library), so they do not
depend on between-library normalisation or on RNA-seq.
"""
import re, numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from common import *

a = args(__doc__.splitlines()[0])
style(a.journal)
MAIN = ["JPH2", "ATP2A2", "BGN"]           # main figure: change here if your data point elsewhere
SUPP = ["ATF5", "SLC35A4", "LOXL1"]        # supplementary (ATF5 and SLC35A4: known uORF genes)

files = [p for p in a.eb.iterdir() if re.search(r"_subcodon.*\.csv$", p.name, re.I)]
prof = {}
for p in files:
    m = re.match(r"([A-Za-z0-9\-]+)_(ENSMUST\d+)_", p.name)
    if not m:
        continue
    day = "Day 5" if re.search(r"day_?5", p.name, re.I) else "Day 0"
    d = read_csv(p)
    prof[(m.group(1).upper(), day)] = (m.group(2), d)
print("profiles:", sorted(prof))

orfs = pd.read_csv(RESULTS / "translons_all_types.csv") if (RESULTS / "translons_all_types.csv").exists() else pd.DataFrame()
cfg = ROOT / "config" / "cds_coordinates.tsv"
cds_cfg = pd.read_csv(cfg, sep="\t").set_index("transcript") if cfg.exists() else pd.DataFrame()
STOPS = {"UAA", "UAG", "UGA", "TAA", "TAG", "TGA"}


def longest_orf(seq):
    seq = seq.upper().replace("T", "U")
    best = (0, 0, 0)
    for f in range(3):
        i = f
        while i + 3 <= len(seq):
            if seq[i:i + 3] == "AUG":
                j = i
                while j + 3 <= len(seq) and seq[j:j + 3] not in STOPS:
                    j += 3
                if j + 3 <= len(seq) and j - i > best[1] - best[0]:
                    best = (i + 1, j + 3, f)
                i = j + 3
            else:
                i += 3
    return best[0], best[1]


def first_stop(seq, start):
    seq = seq.upper().replace("T", "U")
    j = start - 1
    while j + 3 <= len(seq) and seq[j:j + 3] not in STOPS:
        j += 3
    return min(j + 3, len(seq))


def frame_col(pos):
    return f"Frame {((pos - 1) % 3) + 1} (unambiguous)"


def inframe(d, start, stop):
    seg = d[(d.Position >= start) & (d.Position <= stop)]
    col = frame_col(start)
    tot = seg[[c for c in seg.columns if c.startswith("Frame") and "unambiguous" in c]].sum().sum()
    return float(seg[col].sum()), float(tot)


rows, meta = [], {}
for gene in sorted({g for g, _ in prof}):
    tx = [prof[k][0] for k in prof if k[0] == gene][0]
    d_any = [prof[k][1] for k in prof if k[0] == gene][0]
    seq = "".join(d_any.Sequence.astype(str))
    ntx = orfs[(orfs.Transcript == tx) & (orfs["ORF type"] == "N-terminal extension")] if len(orfs) else pd.DataFrame()
    if tx in cds_cfg.index:
        cs, ce = int(cds_cfg.loc[tx, "cds_start"]), cds_cfg.loc[tx, "cds_stop"]
        ce = int(ce) if ce == ce else first_stop(seq, cs)
        src = "config"
    elif len(ntx):
        cs = int(ntx.Stop.max()) + 1; ce = first_stop(seq, cs)
        src = "end of the N-terminal extension called on this transcript"
    else:
        cs, ce = longest_orf(seq); src = "longest AUG ORF - CHECK against Transcriptome Info"
    print(f"{gene} {tx}: CDS {cs}-{ce} ({src}); transcript {len(seq)} nt")
    meta[gene] = dict(tx=tx, cds=(cs, ce), length=len(seq))
    up = orfs[(orfs.Transcript == tx) & orfs["ORF type"].isin(["uORF", "Overlapping uORF", "N-terminal extension"])] if len(orfs) else pd.DataFrame()
    meta[gene]["orfs"] = up
    for day in ["Day 0", "Day 5"]:
        if (gene, day) not in prof:
            continue
        d = prof[(gene, day)][1]
        cds_in, cds_tot = inframe(d, cs + 15, ce - 15)
        lead_tot = d[d.Position < cs][[c for c in d.columns if c.startswith("Frame") and "unambiguous" in c]].sum().sum()
        for _, o in up.iterrows():
            u_in, u_tot = inframe(d, int(o.Start), int(o.Stop))
            rows.append(dict(gene=gene, transcript=tx, orf_type=o["ORF type"], start=int(o.Start), stop=int(o.Stop),
                             start_codon=o["Start codon"], day=day, uorf_inframe=u_in, uorf_total=u_tot,
                             frame_purity_pct=round(u_in / u_tot * 100, 1) if u_tot else np.nan,
                             cds_inframe=cds_in, leader_total=lead_tot,
                             uorf_per_1000_cds=round(u_in / cds_in * 1000, 2) if cds_in else np.nan))
rat = pd.DataFrame(rows)
rat.to_csv(RESULTS / "uorf_cds_ratios.csv", index=False)
print(rat.to_string())
for _, r in rat.iterrows():
    k = f"{r.gene}_{r.start}_{r.day[-1]}"
    record(**{f"u_ratio_{k}": r.uorf_per_1000_cds, f"u_purity_{k}": r.frame_purity_pct,
              f"u_reads_{k}": int(r.uorf_inframe), f"cds_reads_{r.gene}_{r.day[-1]}": int(r.cds_inframe)})


def draw(genes, name, height):
    genes = [g for g in genes if g in meta]
    if not genes:
        print("no profiles for", name); return
    fig = new_fig(a.journal, "double", height)
    n = len(genes)
    gs = fig.add_gridspec(n, 2, left=0.10, right=0.98, top=0.95, bottom=0.07, hspace=0.75, wspace=0.28,
                          width_ratios=[3, 1])
    for i, g in enumerate(genes):
        cs, ce = meta[g]["cds"]
        xmax = min(meta[g]["length"], cs + 240)
        sub = gs[i, 0].subgridspec(3, 1, height_ratios=[1, 1, 0.45], hspace=0.08)
        ax0 = None
        for j, day in enumerate(["Day 5", "Day 0"]):
            ax = fig.add_subplot(sub[j], sharex=ax0); ax0 = ax0 or ax
            if (g, day) in prof:
                d = prof[(g, day)][1]
                d = d[d.Position <= xmax]
                cds_in = rat[(rat.gene == g) & (rat.day == day)].cds_inframe
                norm = 1000 / cds_in.iloc[0] if len(cds_in) and cds_in.iloc[0] > 0 else 1
                for f in range(3):
                    col = f"Frame {f + 1} (unambiguous)"
                    ax.bar(d.Position, d[col] * norm, width=1.0, color=FRAME_COLS[f], lw=0)
            ax.axvline(cs, color="black", lw=0.6)
            ax.set_xlim(0, xmax)
            ax.text(0.01, 0.92, day, transform=ax.transAxes, fontsize=8, va="top",
                    color=C_D5 if day == "Day 5" else C_D0)
            ax.tick_params(labelbottom=False)
            if j == 0:
                ax.set_title(f"{g.capitalize()} ({meta[g]['tx']})", fontstyle="italic")
                panel(ax, "ABCDEFGH"[2 * i], dx=-0.09, dy=1.1)
            ax.set_ylabel("Reads per\n1,000 CDS", fontsize=8)
        tr = fig.add_subplot(sub[2], sharex=ax0)
        tr.add_patch(Rectangle((cs, 0.1), min(ce, xmax) - cs, 0.8, color="#4D4D4D"))
        for _, o in meta[g]["orfs"].iterrows():
            f = (int(o.Start) - 1) % 3
            tr.add_patch(Rectangle((o.Start, 0.15), o.Stop - o.Start, 0.7, color=FRAME_COLS[f]))
            tr.text((o.Start + o.Stop) / 2, 1.05, o["Start codon"].replace("T", "U"), ha="center", va="bottom", fontsize=8)
        tr.set_ylim(0, 1.6); tr.set_yticks([])
        for sp in ["left", "top", "right"]:
            tr.spines[sp].set_visible(False)
        tr.set_xlabel("Position in transcript (nt); grey = annotated CDS, coloured = called ORFs")
        axb = fig.add_subplot(gs[i, 1])
        r = rat[rat.gene == g]
        labs = list(dict.fromkeys(f"{s.replace('T', 'U')} {p}" for s, p in zip(r.start_codon, r.start)))
        x = np.arange(len(labs))
        for k, day in enumerate(["Day 0", "Day 5"]):
            v = [r[(r.day == day) & (r.start == int(l.split()[1]))].uorf_per_1000_cds.mean() for l in labs]
            axb.bar(x + (k - 0.5) * 0.38, v, 0.38, color=C_D0 if day == "Day 0" else C_D5, label=day)
        axb.set_xticks(x, labs, rotation=30, ha="right"); axb.set_ylabel("In-frame ORF reads\nper 1,000 CDS reads")
        axb.set_title("ORF : CDS"); axb.margins(y=0.4)
        if i == 0:
            axb.legend(loc="upper center", ncol=2, handlelength=1, columnspacing=0.8)
        panel(axb, "ABCDEFGH"[2 * i + 1], dx=-0.45)
    save(fig, name, a.journal)


draw(MAIN, "Fig6", 200)
draw(SUPP, "S2_Fig", 200)
