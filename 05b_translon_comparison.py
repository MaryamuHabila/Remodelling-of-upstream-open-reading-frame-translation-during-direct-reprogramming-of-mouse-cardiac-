"""05b - Translon Explorer comparison mode (day 5 vs day 0): which ORFs change relative to their CDS?

Input:  eirnabio/translon_comparison_D5_vs_D0.zip  (the ZIP downloaded from comparison mode,
        reference condition = day 0). The detailed results CSV inside it is found automatically.
Output: results/translon_comparison_all.csv, results/translon_comparison_uORF_relative_sig.csv,
        numbers in results/numbers.json (cmp_*), and a short printed summary.
The 'relative' test (ORF counts against the CDS of the same transcript) is the one that speaks to
uORF remodelling; the standard log2FC also moves with mRNA and overall translation.
"""
import re, zipfile, io
import numpy as np, pandas as pd
from common import *

a = args(__doc__.splitlines()[0])
zips = sorted(a.eb.glob("translon_comparison*.zip"))
if not zips:
    raise SystemExit("put the comparison-mode ZIP(s) in eirnabio as translon_comparison_D5_vs_D0*.zip")
frames = []
for z in zips:
  with zipfile.ZipFile(z) as zf:
      csvs = [n for n in zf.namelist() if n.lower().endswith(".csv") and "__macosx" not in n.lower()]
      print("files in the ZIP:\n  " + "\n  ".join(zf.namelist()))
      det = [n for n in csvs if "detail" in n.lower()] or [n for n in csvs if "result" in n.lower()] or csvs
      best = None
      for n in det:  # take the CSV that has a relative-fold-change column
          d = pd.read_csv(io.BytesIO(zf.read(n)))
          d.columns = [str(c).strip() for c in d.columns]
          if any("relative" in c.lower() for c in d.columns):
              best = (n, d); break
      if best is None:
          raise SystemExit("no CSV with a 'relative' column found; send me the list of files printed above")
  frames.append(best[1].assign(source_zip=z.name))
  print(f'using {best[0]} from {z.name}: {len(best[1])} rows')
d = pd.concat(frames, ignore_index=True)
d = d.drop_duplicates(subset=[c for c in d.columns if c != 'source_zip'])
name = ', '.join(z.name for z in zips)
print(f"\nusing {name}: {len(d)} rows\ncolumns: {list(d.columns)}")


def col(*pats, exclude=()):
    for c in d.columns:
        lc = c.lower().replace(" ", "").replace("_", "")
        if all(p in lc for p in pats) and not any(x in lc for x in exclude):
            return c
    return None


c_gene = col("gene") ; c_type = col("type"); c_start = col("start", exclude=("codon",)); c_codon = col("startcodon") or col("codon")
c_rel = col("relative", "log2", exclude=("padj", "pval", "pvalue", "lfcse"))
c_relp = col("relative", "padj")
c_fc = col("log2fc", exclude=("relative",)) or col("log2", exclude=("relative", "padj", "pval"))
c_p = col("padj", exclude=("relative",))
print(f"\nread as: gene={c_gene}, type={c_type}, relative log2FC={c_rel}, relative padj={c_relp}, log2FC={c_fc}, padj={c_p}")
if not (c_rel and c_relp):
    raise SystemExit("could not identify the relative log2FC / padj columns; send me the column list above")

links = [c for c in d.columns if d[c].astype(str).str.contains("eirnabioconnect.com", regex=False).any()]
d = d.drop(columns=links)  # links contain the project short code: never put them in a supplement
d.to_csv(RESULTS / "translon_comparison_all.csv", index=False)
isu = d[c_type].astype(str).str.contains("upstream|uorf", case=False, regex=True) if c_type else pd.Series(True, index=d.index)
sig_rel = d[c_relp] <= 0.05
u = d[isu & sig_rel].sort_values(c_rel)
u.to_csv(RESULTS / "translon_comparison_uORF_relative_sig.csv", index=False)
record(cmp_rows=int(len(d)), cmp_uorf_rows=int(isu.sum()),
       cmp_rel_sig=int(sig_rel.sum()), cmp_uorf_rel_sig=int(len(u)),
       cmp_uorf_rel_up=int((u[c_rel] > 0).sum()), cmp_uorf_rel_down=int((u[c_rel] < 0).sum()))
for g in ["JPH2", "ATP2A2", "BGN", "LOXL1", "ATF5", "SLC35A4", "HSPA5"]:
    r = d[d[c_gene].astype(str).str.upper() == g] if c_gene else pd.DataFrame()
    for _, x in r.iterrows():
        tag = f"{g}_{int(x[c_start]) if c_start and pd.notna(x[c_start]) else ''}"
        record(**{f"cmp_rel_{tag}": round(float(x[c_rel]), 2), f"cmp_relpadj_{tag}": float(x[c_relp])})
        print(f"  {tag:14s} type={x[c_type] if c_type else ''}  relative log2FC={x[c_rel]:.2f}  padj={x[c_relp]:.3g}")

print(f"\nORFs retained: {len(d)}; uORF-type: {int(isu.sum())}; significant relative change (padj<=0.05): {int(sig_rel.sum())}; "
      f"of which uORFs: {len(u)} ({int((u[c_rel] > 0).sum())} gain, {int((u[c_rel] < 0).sum())} lose ribosomes relative to CDS at day 5)")


# ---- all tested uORFs (not only those retained): per-replicate ORF / CDS read ratios from the counts table
allrows = []
for z in zips:
    with zipfile.ZipFile(z) as zf:
        cn = [n for n in zf.namelist() if n.endswith("_counts.csv") and "ormalised" not in n]
        if not cn:
            continue
        c = pd.read_csv(io.BytesIO(zf.read(cn[0])), index_col=0)
        for idx, r in c.iterrows():
            gene, rest = idx.split("___")
            tx, rng = rest.split(":")
            st, sp = map(int, rng.split("-"))
            row = dict(gene=gene, transcript=tx, start=st, stop=sp, source_zip=z.name)
            for col_ in c.columns:
                if col_.endswith("__TRANSLON"):
                    smp = col_.replace("__TRANSLON", "")
                    bg = r[smp + "__BACKGROUND"]
                    lab = ("D0" if "Day0" in smp else "D5") + "_" + ("1" if "rep1" in smp else "2")
                    row[f"orf_{lab}"] = int(r[col_]); row[f"cds_{lab}"] = int(bg)
                    row[f"pct_{lab}"] = round(100 * r[col_] / bg, 2) if bg else np.nan
            allrows.append(row)
if allrows:
    t = pd.DataFrame(allrows).drop_duplicates(["transcript", "start", "stop"])
    keyed = d.assign(_k=d[c_gene].astype(str) + ":" + d[c_start].astype(str))
    t["retained"] = (t.gene + ":" + t.start.astype(str)).isin(keyed._k)
    t["relative_log2FC"] = t.apply(lambda r: keyed.loc[keyed._k == f"{r.gene}:{r.start}", c_rel].squeeze() if r.retained else np.nan, axis=1)
    t["relative_padj"] = t.apply(lambda r: keyed.loc[keyed._k == f"{r.gene}:{r.start}", c_relp].squeeze() if r.retained else np.nan, axis=1)
    up_both = ((t[["pct_D5_1", "pct_D5_2"]].min(axis=1)) > (t[["pct_D0_1", "pct_D0_2"]].max(axis=1)))
    dn_both = ((t[["pct_D5_1", "pct_D5_2"]].max(axis=1)) < (t[["pct_D0_1", "pct_D0_2"]].min(axis=1)))
    t["direction_consistent"] = np.where(up_both, "up in both replicates", np.where(dn_both, "down in both replicates", "mixed"))
    t.to_csv(RESULTS / "translon_comparison_all_tested.csv", index=False)
    record(cmp_tested=int(len(t)), cmp_up_both=int(up_both.sum()), cmp_down_both=int(dn_both.sum()))
    for _, r in t.iterrows():
        tag = f"{r.gene}_{r.start}"
        record(**{f"cmp_pct_{tag}_{k}": float(r[f"pct_{k}"]) for k in ["D0_1", "D0_2", "D5_1", "D5_2"] if f"pct_{k}" in r})
    print(f"\nall tested: {len(t)}; ORF/CDS ratio higher at day 5 in both replicates: {int(up_both.sum())}; lower in both: {int(dn_both.sum())}")
    print(t[["gene", "start", "stop", "pct_D0_1", "pct_D0_2", "pct_D5_1", "pct_D5_2", "retained", "relative_log2FC", "relative_padj", "direction_consistent"]].to_string())
sig = u[[c_gene, c_start, c_rel, c_relp]] if len(u) else pd.DataFrame()
if len(sig):
    record(cmp_sig_genes=", ".join(f"{g.capitalize()}" for g in sig[c_gene]),
           cmp_sig_rel_range=f"{sig[c_rel].min():.2f} to {sig[c_rel].max():.2f}")

# ---- flag leader hot-spot genes (from 02_leader_reads.py) and draw S4 Fig
if allrows:
    hs_file = RESULTS / "leader_hotspot_genes.txt"
    hs = set(hs_file.read_text().split()) if hs_file.exists() else set()
    t["leader_hotspot_gene"] = t.gene.isin(hs)
    t.to_csv(RESULTS / "translon_comparison_all_tested.csv", index=False)
    sigk = set(f"{g}:{s_}" for g, s_ in zip(u[c_gene], u[c_start])) if len(u) else set()
    record(cmp_sig_hotspot=int(sum(1 for k in sigk if k.split(":")[0] in hs)) if hs else None)

    import matplotlib.pyplot as plt
    style(a.journal)
    fig = new_fig(a.journal, "single", 80)
    ax = fig.add_axes([0.2, 0.17, 0.75, 0.72])
    m0 = t[["pct_D0_1", "pct_D0_2"]].mean(axis=1); m5 = t[["pct_D5_1", "pct_D5_2"]].mean(axis=1)
    ok = (m0 > 0) & (m5 > 0) & m0.notna() & m5.notna()
    sig_mask = (t.gene + ":" + t.start.astype(str)).isin(sigk)
    for i in t.index[ok]:
        ax.plot([t.loc[i, "pct_D0_1"], t.loc[i, "pct_D0_2"]], [m5[i], m5[i]], color="#CCCCCC", lw=0.5, zorder=1)
        ax.plot([m0[i], m0[i]], [t.loc[i, "pct_D5_1"], t.loc[i, "pct_D5_2"]], color="#CCCCCC", lw=0.5, zorder=1)
    ax.scatter(m0[ok & ~sig_mask], m5[ok & ~sig_mask], s=12, color="#7A7A7A", zorder=2, label="not significant")
    ax.scatter(m0[ok & sig_mask], m5[ok & sig_mask], s=16, color=C_D5, zorder=3, label="relative padj ≤ 0.05")
    for i in t.index[ok]:
        if sig_mask[i] or t.loc[i, "gene"] in {"JPH2", "ATP2A2", "LOXL1", "BGN"}:
            off = {"MPRIP": (-2, -26, "center"), "CGGBP1": (-14, 16, "right"), "ATP2A2": (-10, 12, "right"),
                   "LOXL1": (10, -22, "left"), "EMILIN1": (8, -12, "left"), "JPH2": (-12, 10, "right"),
                   "BGN": (10, 6, "left")}.get(t.loc[i, "gene"], (6, 6, "left"))
            ax.annotate(f"{t.loc[i, 'gene'].capitalize()} {t.loc[i, 'start']}", (m0[i], m5[i]), xytext=off[:2], ha=off[2],
                        textcoords="offset points", fontsize=8, fontstyle="italic",
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="#555555", shrinkA=0, shrinkB=2))
    lim = [min(m0[ok].min(), m5[ok].min()) / 1.5, max(m0[ok].max(), m5[ok].max()) * 1.5]
    ax.plot(lim, lim, ls=":", color="#999999", lw=0.6)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("uORF reads per 100 CDS reads, day 0"); ax.set_ylabel("uORF reads per 100 CDS reads, day 5")
    ax.set_title(f"uORF occupancy relative to CDS ({int(ok.sum())} uORFs)"); ax.legend(loc="upper left", handletextpad=0.2)
    save(fig, "S4_Fig", a.journal)
