#!/usr/bin/env python3
"""Recompute the statistics reported in the manuscript from the analysis outputs.

Inputs (folder layout of results_scripts/):
  R_run2/tables/TableS1_all_genes_deltaTE_classes.csv
  R_run2/tables/TableS4_GSEA_GOBP_TE.csv
  R_run2/tables/TableS7a_leader_ribo_vs_rna_with_class.csv
  R_run2/tables/TableS7b_translons.csv
  python_summary_run2/subcodon_summary.csv
  python_summary_run2/subcodon_leader_cds_per_million.csv
  cluster_stats/<sample>_contam_breakdown.txt

Usage:
  python3 reproduce_manuscript_statistics.py --results results_scripts --out stats_out

Outputs:
  stats_out/manuscript_statistics.txt   all numbers quoted in the Results
  stats_out/S6_contaminants.csv         Ribo-seq contaminant breakdown (S6 Table)
  stats_out/S8b_offset_sensitivity.csv  per-gene retention across offsets (S8 Table, sheet b)
  stats_out/offset_retention_by_class.csv  curve plotted in Fig 3c

Requires: pandas, numpy, scipy, statsmodels
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

RAW_READS = {"Day0_rep1": 311662878, "Day0_rep2": 102186987,
             "Day5_rep1": 87442393, "Day5_rep2": 50715492}
TE_CLASSES = ["buffered_up", "buffered_down", "exclusive_up", "exclusive_down",
              "intensified_up", "intensified_down"]
OFFSETS = np.round(np.arange(0, 1.4701, 0.01), 2)   # 0 = median-of-ratios, 1.47 = total-read
TRANSGENES = ["MEF2C", "GATA4", "TBX5"]


def bh_retained(lfc, se, delta):
    """Calls kept after adding a uniform offset delta to log2 dTE (same sign, BH FDR < 0.05)."""
    z = (lfc + delta) / se
    q = multipletests(2 * stats.norm.sf(np.abs(z)), method="fdr_bh")[1]
    return (q < 0.05) & (np.sign(lfc + delta) == np.sign(lfc))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results_scripts")
    ap.add_argument("--out", default="stats_out")
    a = ap.parse_args()
    T = os.path.join(a.results, "R_run2", "tables")
    P = os.path.join(a.results, "python_summary_run2")
    os.makedirs(a.out, exist_ok=True)
    rep = []
    say = rep.append

    # ---------------- gene-level classes (Table 2) ----------------
    g = pd.read_csv(os.path.join(T, "TableS1_all_genes_deltaTE_classes.csv"))
    mito = g.gene.str.startswith("MT-")
    say("== Gene-level classes ==")
    say(f"Genes tested: {len(g)}; mitochondrially encoded: {mito.sum()}; nuclear-encoded: {(~mito).sum()}")
    nm = g[~mito]
    counts = nm["class"].value_counts()
    for c in ["forwarded_up", "forwarded_down"] + TE_CLASSES:
        say(f"  {c:18s} n = {counts.get(c, 0):5d}   median log2 dTE = {nm.loc[nm['class'] == c, 'lfc_te'].median():+.2f}")
    regulated = nm["class"] != "nonsig"
    te_changed = nm["class"].str.match("exclusive|intensified|buffered")
    say(f"Regulated: {regulated.sum()}; changed in TE: {te_changed.sum()} ({100 * te_changed.sum() / len(nm):.1f}%)")
    say("MGT transgenes: " + "; ".join(f"{r.gene} {r['class']} (dRNA {r.lfc_rna:+.2f}, dTE {r.lfc_te:+.2f})"
                                       for _, r in g[g.gene.isin(TRANSGENES)].iterrows()))

    # ---------------- mitochondrial genes (Fig 3a,b) ----------------
    say("\n== Mitochondrially encoded mRNAs ==")
    say(f"Share of normalised counts: RNA-seq {100 * g.loc[mito, 'basemean_rna'].sum() / g.basemean_rna.sum():.2f}%, "
        f"Ribo-seq {100 * g.loc[mito, 'basemean_ribo'].sum() / g.basemean_ribo.sum():.2f}%")
    say("Classes: " + ", ".join(f"{k} {v}" for k, v in g.loc[mito, "class"].value_counts().items()))

    # ---------------- normalisation offset sensitivity (Fig 3c,d; S8 Table) ----------------
    say("\n== Normalisation sensitivity (uniform offset on log2 dTE) ==")
    t = g[g.padj_te.notna()].copy()
    t["SE"] = t.lfc_te / t.stat_te
    keep = np.vstack([bh_retained(t.lfc_te.values, t.SE.values, d) for d in OFFSETS])
    sig0 = keep[0]
    lost = np.full(len(t), np.nan)
    for j in np.where(sig0)[0]:
        if not keep[:, j].all():
            lost[j] = OFFSETS[np.argmin(keep[:, j])]
    t["retained_at_1.47"] = keep[-1] & sig0
    t["offset_at_which_call_lost"] = lost
    curve = []
    nuc = ~t.gene.str.startswith("MT-")
    for c in TE_CLASSES:
        m = ((t["class"] == c) & nuc).values
        curve.append([c] + list(100 * keep[:, m].sum(axis=1) / m.sum()))
        say(f"  {c:18s} retained at total-read: {keep[-1, m].sum()} of {m.sum()} ({100 * keep[-1, m].sum() / m.sum():.0f}%)")
    pd.DataFrame(curve, columns=["class"] + [f"{d:.2f}" for d in OFFSETS]).to_csv(
        os.path.join(a.out, "offset_retention_by_class.csv"), index=False)
    t.loc[nuc, ["gene", "class", "lfc_te", "padj_te", "SE", "retained_at_1.47", "offset_at_which_call_lost"]].to_csv(
        os.path.join(a.out, "S8b_offset_sensitivity.csv"), index=False)
    for gene in ["SMARCD3", "HAND2", "JPH2", "LOXL1", "ATF5", "ACTC1", "ATP2A2"]:
        r = t[t.gene == gene].iloc[0]
        say(f"  {gene:8s} log2 dTE {r.lfc_te:+.2f} -> {r.lfc_te + 1.47:+.2f}; call lost at offset "
            f"{'not lost' if np.isnan(r.offset_at_which_call_lost) else r.offset_at_which_call_lost}")
    ed = t[(t["class"] == "exclusive_down") & t.gene.str.match(r"^H[1-4]")]
    say(f"  Histone genes in exclusive-down: {len(ed)}, retained {int(ed['retained_at_1.47'].sum())}")
    for label, genes in [("Adrenergic module", ["ADRA1D", "ADRA2A", "ADRA2C", "ADRB1", "GPR88", "NOS1", "PDE4D"]),
                         ("Peptide-hormone module", ["JUN", "KLF2", "SOCS3", "TIMP1", "INHBB", "PTEN", "CRY1", "PCK2", "TRIB3"])]:
        s = t[t.gene.isin(genes)]
        say(f"  {label}: retained {int(s['retained_at_1.47'].sum())} of {len(s)} "
            f"({', '.join(s.loc[s['retained_at_1.47'], 'gene'])})")

    # ---------------- GSEA leading edge ----------------
    gs = pd.read_csv(os.path.join(T, "TableS4_GSEA_GOBP_TE.csv"))
    say("\n== GSEA on dTE ==")
    for d in ["cytoplasmic translation", "oxidative phosphorylation"]:
        r = gs[gs.Description == d].iloc[0]
        core = r.core_enrichment.split("/")
        say(f"  {d}: NES {r.NES:.2f}, adj. P {r['p.adjust']:.2e}, leading edge {len(core)}, "
            f"mitochondrially encoded {sum(x.lower().startswith('mt-') for x in core)}")

    # ---------------- translated uORFs (Fig 5a,b) ----------------
    u = pd.read_csv(os.path.join(T, "TableS7b_translons.csv"))
    say("\n== Translated ORFs ==")
    for day in ["Day0", "Day5"]:
        d = u[u.day == day]
        say(f"  {day}: {len(d)} ORFs in {d.Gene.nunique()} genes; types {d.Type.value_counts().to_dict()}; "
            f"start codons {d['Start codon'].value_counts().to_dict()}; length {d.Length.min()}-{d.Length.max()} nt "
            f"(median {d.Length.median():.0f})")
    both = set(u[u.day == "Day0"].Transcript + u[u.day == "Day0"].Start.astype(str)) & \
        set(u[u.day == "Day5"].Transcript + u[u.day == "Day5"].Start.astype(str))
    say(f"  uORFs detected at both time points: {len(both)}")

    # ---------------- frame-resolved profiles (Fig 5c,e; Table 3) ----------------
    sc = pd.read_csv(os.path.join(P, "subcodon_summary.csv"))
    lc = pd.read_csv(os.path.join(P, "subcodon_leader_cds_per_million.csv"))
    say("\n== Frame-resolved profiles ==")
    for _, r in sc.iterrows():
        say(f"  {r.gene:8s} {r.window:20s} {r.day}: {r.pct_own_frame:5.1f}% in frame (n = {r.reads})")
    say("  uORF/CDS footprint ratios (within sample):")
    for gene in sc.gene.unique():
        for w in sc[(sc.gene == gene) & sc.window.str.startswith("uORF")].window.unique():
            vals = []
            for day in ["Day0", "Day5"]:
                uo = sc[(sc.gene == gene) & (sc.window == w) & (sc.day == day)].reads.iloc[0]
                cd = sc[(sc.gene == gene) & (sc.window == "CDS") & (sc.day == day)].reads.iloc[0]
                vals.append(uo / cd)
            say(f"    {gene} {w}: {vals[0]:.4f} -> {vals[1]:.4f}")
    say("  Leader share, leader/(leader + CDS):")
    for gene in lc.gene.unique():
        s = lc[lc.gene == gene].set_index("day")
        sh = 100 * s.leader_per_million / (s.leader_per_million + s.cds_per_million)
        say(f"    {gene:8s} {sh['Day0']:.1f}% -> {sh['Day5']:.1f}%")

    # ---------------- 5' leader / CDS redistribution (Fig 5d, Fig 6a) ----------------
    lead = pd.read_csv(os.path.join(T, "TableS7a_leader_ribo_vs_rna_with_class.csv"))
    sig_ribo = lead.Significant_ribo.astype(str) == "True"
    say("\n== 5' leader/CDS redistribution ==")
    say(f"  Transcripts measurable in both assays: {len(lead)}; significant in Ribo-seq: {sig_ribo.sum()}; "
        f"translational: {lead.translational.sum()}; same direction in both assays: {(sig_ribo & ~lead.translational).sum()}")
    say(f"  Median log2 FC of CDS/leader ratio: Ribo-seq {lead['Fold change (log2)_ribo'].median():.2f}, "
        f"RNA-seq {lead['Fold change (log2)_rna'].median():.2f}")
    m = lead.merge(g[["gene", "lfc_te"]], left_on="Gene", right_on="gene", how="left")
    tl = m[m.translational]
    to_leader = tl[tl.direction == "towards leader"].lfc_te.dropna()
    to_cds = tl[tl.direction == "towards CDS"].lfc_te.dropna()
    mw = stats.mannwhitneyu(to_leader, to_cds, alternative="two-sided")
    say(f"  Towards leader n = {len(to_leader)} (median log2 dTE {to_leader.median():.2f}); towards CDS n = {len(to_cds)} "
        f"(median {to_cds.median():.2f}); Mann-Whitney P = {mw.pvalue:.2e}")
    tec = tl[tl["class"].str.match("exclusive|intensified|buffered")]
    down = tec["class"].str.endswith("down")
    a1 = int((down & (tec.direction == "towards leader")).sum())
    b1 = int((~down & (tec.direction == "towards leader")).sum())
    c1 = int((down & (tec.direction == "towards CDS")).sum())
    d1 = int((~down & (tec.direction == "towards CDS")).sum())
    orr, p = stats.fisher_exact([[a1, b1], [c1, d1]])
    say(f"  TE-changing classes: leader-gaining {a1} of {a1 + b1} down; CDS-gaining {c1} of {c1 + d1} down; "
        f"odds ratio {orr:.1f}, Fisher P = {p:.3f}")

    # ---------------- contaminants (Table 1, S6 Table) ----------------
    rows = []
    for s, raw in RAW_READS.items():
        d = dict(l.split("\t") for l in open(os.path.join(a.results, "cluster_stats", f"{s}_contam_breakdown.txt")).read().split("\n") if l)
        rr, tr, sn = int(d["rRNA"]), int(d["tRNA"]), int(d["snRNA"])
        rows.append([s, raw, rr, tr, sn, round(100 * (rr + tr + sn) / raw, 2), round(100 * rr / (rr + tr + sn), 1)])
    c = pd.DataFrame(rows, columns=["Sample", "Raw reads", "rRNA", "tRNA", "snRNA", "Contaminant, % of raw", "rRNA, % of contaminant"])
    c.to_csv(os.path.join(a.out, "S6_contaminants.csv"), index=False)
    say("\n== Ribo-seq contaminants ==\n" + c.to_string(index=False))

    open(os.path.join(a.out, "manuscript_statistics.txt"), "w").write("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
