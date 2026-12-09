"""Figure 4 - Regulatory classes depend on how the RNA-seq side is counted and normalised.

Re-runs the deltaTE model (Chothani et al. 2019) locally with PyDESeq2 on the raw count
tables that the platform exported, under several counting / normalisation choices:

  S1  as exported (Ribo-seq CDS, RNA-seq whole transcript), global median-of-ratios
  S2  as S1, mitochondrially encoded genes (mt-*) excluded from size-factor estimation
  S3  as S1, size factors estimated within each assay (Ribo-seq and RNA-seq separately)
  S4  RNA-seq counted over the CDS (deltaTE_rnaCDS.zip), global size factors
  S5  RNA-seq CDS + mt- genes excluded + within-assay size factors
Also reads the platform's own class lists (deltaTE_main.zip, deltaTE_rnaCDS.zip).
If a FASTA of principal transcripts or CDS is present (eirnabio/*.fa or *.fasta, from
Transcriptome Info > Fetch sequences), GC content and length are tested as covariates.

Inputs: eirnabio/deltaTE_main.zip, eirnabio/deltaTE_rnaCDS.zip
Outputs: figures/<journal>/Fig4.*, results/deltaTE_scheme_classes.csv,
         results/deltaTE_scheme_summary.csv, results/robust_core_genes.csv
Requires: pip install pydeseq2  (tested with 0.7.0)
"""
import glob, json, warnings, numpy as np, pandas as pd
import matplotlib.pyplot as plt
from common import *
warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

a = args(__doc__.splitlines()[0])
style(a.journal)
ALPHA = 0.05
CLASSES = ["forwarded_up", "forwarded_down", "exclusive_up", "exclusive_down",
           "intensified_up", "intensified_down", "buffered_up", "buffered_down"]


def load_counts(z):
    ribo = read_zip_member(z, "_ribo_counts.csv").set_index("Gene")
    rna = read_zip_member(z, "_rna_counts.csv").set_index("Gene")
    ribo.columns = [c.strip() for c in ribo.columns]; rna.columns = [c.strip() for c in rna.columns]
    ribo = ribo.groupby(level=0).sum(); rna = rna.groupby(level=0).sum()
    genes = ribo.index.intersection(rna.index)
    return ribo.loc[genes, SAMPLES_RPF], rna.loc[genes, SAMPLES_RNA]


def meta(samples):
    return pd.DataFrame({"Condition": ["D0" if s.startswith("Day0") else "D5" for s in samples],
                         "SeqType": ["RIBO" if s.endswith("rpf") else "RNA" for s in samples]}, index=samples)


def run_dds(counts, md, design, control=None, assay_sf=False):
    counts = counts[counts.sum(axis=1) > 0]
    if control is not None:
        control = [g for g in control if g in set(counts.index)]
    dds = DeseqDataSet(counts=counts.T.astype(int), metadata=md, design=design,
                       control_genes=control, refit_cooks=True, quiet=True)
    if not assay_sf:
        dds.deseq2()
    else:
        dds.fit_size_factors(control_genes=control)
        sf = pd.Series(index=counts.columns, dtype=float)
        for st in md.SeqType.unique():
            sub = counts.loc[:, md.SeqType == st]
            if control is not None:
                sub_c = sub.loc[sub.index.intersection(control)]
            else:
                sub_c = sub
            keep = (sub_c > 0).all(axis=1)
            lg = np.log(sub_c[keep])
            sf[sub.columns] = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median())
        sf = sf / np.exp(np.log(sf).mean())
        dds.obs["size_factors"] = sf.loc[dds.obs_names].values
        dds.layers["normed_counts"] = dds.X / dds.obs["size_factors"].to_numpy()[:, None]
        for step in ("fit_genewise_dispersions", "fit_dispersion_trend", "fit_dispersion_prior",
                     "fit_MAP_dispersions", "fit_LFC", "calculate_cooks"):
            getattr(dds, step)()
        dds.refit()
    return dds


def results(dds, coef_contains):
    cols = list(dds.obsm["design_matrix"].columns)
    vec = np.array([1.0 if all(t in c for t in coef_contains) and (len(coef_contains) > 1 or ":" not in c)
                    else 0.0 for c in cols])
    st = DeseqStats(dds, contrast=vec, alpha=ALPHA, quiet=True)
    st.summary()
    r = st.results_df
    return r


def deltate(ribo, rna, control=None, assay_sf=False):
    counts = pd.concat([ribo, rna], axis=1)
    counts = counts[(counts.sum(axis=1) > 0)]
    md = meta(list(counts.columns))
    dds = run_dds(counts, md, "~Condition + SeqType + Condition:SeqType", control, assay_sf)
    te = results(dds, ["Condition", "SeqType"])            # interaction column
    rb = run_dds(ribo.loc[counts.index], meta(SAMPLES_RPF), "~Condition", control)
    rn = run_dds(rna.loc[counts.index], meta(SAMPLES_RNA), "~Condition", control)
    r_ribo = results(rb, ["Condition"]); r_rna = results(rn, ["Condition"])
    r_ribo = r_ribo.reindex(te.index); r_rna = r_rna.reindex(te.index)
    # interaction sign: PyDESeq2 names it e.g. 'Condition[T.D5]:SeqType[T.RNA]'; deltaTE wants Ribo vs RNA
    inter = [c for c in dds.obsm["design_matrix"].columns if ":" in c][0]
    sign = -1.0 if "RNA" in inter else 1.0
    te = te.assign(log2FoldChange=te.log2FoldChange * sign)
    return classify(te, r_ribo, r_rna)


def classify(te, ribo, rna):
    g = te.index.intersection(ribo.index).intersection(rna.index)
    pte, prb, prn = (x.loc[g, "padj"].fillna(1) for x in (te, ribo, rna))
    lte, lrn, lrb = te.loc[g, "log2FoldChange"], rna.loc[g, "log2FoldChange"], ribo.loc[g, "log2FoldChange"]
    cls = pd.Series("not significant", index=g)
    fwd = (pte >= ALPHA) & (prb < ALPHA) & (prn < ALPHA)
    exc = (pte < ALPHA) & (prb < ALPHA) & (prn >= ALPHA)
    both = (pte < ALPHA) & (prb < ALPHA) & (prn < ALPHA)
    ins = both & (lte * lrn > 0)
    buf = (both & (lte * lrn < 0)) | ((pte < ALPHA) & (prb >= ALPHA) & (prn < ALPHA))
    cls[fwd] = np.where(lrb[fwd] > 0, "forwarded_up", "forwarded_down")
    cls[exc] = np.where(lte[exc] > 0, "exclusive_up", "exclusive_down")
    cls[ins] = np.where(lte[ins] > 0, "intensified_up", "intensified_down")
    cls[buf] = np.where(lte[buf] > 0, "buffered_up", "buffered_down")
    out = pd.DataFrame({"class": cls, "dTE_log2FC": lte, "dTE_padj": pte, "dRNA_log2FC": lrn,
                        "dRNA_padj": prn, "dRibo_log2FC": lrb, "dRibo_padj": prb})
    return out


def platform_classes(z):
    s = {}
    for c in CLASSES:
        for g in gene_list(z, c):
            s[g] = c
    return pd.Series(s)


zmain = find(a.eb, "deltaTE_main.zip"); zcds = find(a.eb, "deltaTE_rnaCDS.zip", required=False)
ribo, rna = load_counts(zmain)
mito = [g for g in ribo.index if g.upper().startswith("MT-")]
control = [g for g in ribo.index if g not in set(mito)]
mt_share = (rna.loc[mito].sum() / rna.sum() * 100).round(2)
mt_share_r = (ribo.loc[mito].sum() / ribo.sum() * 100).round(2)
print("mt- genes:", len(mito)); print("RNA-seq % in mt- genes:", mt_share.to_dict()); print("Ribo-seq %:", mt_share_r.to_dict())
record(n_mt_genes=len(mito), mt_rna_pct_min=float(mt_share.min()), mt_rna_pct_max=float(mt_share.max()),
       mt_ribo_pct_min=float(mt_share_r.min()), mt_ribo_pct_max=float(mt_share_r.max()))

schemes = {}
schemes["Platform, RNA whole transcript"] = platform_classes(zmain)
if zcds is not None:
    schemes["Platform, RNA CDS"] = platform_classes(zcds)
res = {}
print("S1 ..."); res["S1"] = deltate(ribo, rna)
print("S2 ..."); res["S2"] = deltate(ribo, rna, control=control)
print("S3 ..."); res["S3"] = deltate(ribo, rna, assay_sf=True)
if zcds is not None:
    ribo_c, rna_c = load_counts(zcds)
    print("S4 ..."); res["S4"] = deltate(ribo_c, rna_c)
    ctrl_c = [g for g in ribo_c.index if not g.upper().startswith("MT-")]
    print("S5 ..."); res["S5"] = deltate(ribo_c, rna_c, control=ctrl_c, assay_sf=True)
names = {"S1": "S1 whole-transcript RNA", "S2": "S2 + mt- excluded", "S3": "S3 + per-assay size factors",
         "S4": "S4 CDS RNA", "S5": "S5 CDS RNA, mt- excl., per-assay"}
for k, r in res.items():
    r.to_csv(RESULTS / f"deltaTE_local_{k}.csv")
    schemes[names[k]] = r["class"]

allg = sorted(set().union(*[set(s.index) for s in schemes.values()]))
tab = pd.DataFrame({k: v.reindex(allg).fillna("not significant") for k, v in schemes.items()})
tab.to_csv(RESULTS / "deltaTE_scheme_classes.csv")
summ = pd.DataFrame({k: tab[k].value_counts() for k in tab.columns}).reindex(CLASSES + ["not significant"]).fillna(0).astype(int)
summ.to_csv(RESULTS / "deltaTE_scheme_summary.csv")
print(summ)

# concordance of the local reproduction with the platform output
pl = tab["Platform, RNA whole transcript"]; s1 = tab[names["S1"]]
reg = (pl != "not significant") | (s1 != "not significant")
conc = float((pl[reg] == s1[reg]).mean() * 100)
record(local_vs_platform_concordance_pct=round(conc, 1))

def nclass(col, fam):
    return int(tab[col].str.startswith(fam).sum())
for col, key in [("Platform, RNA whole transcript", "main"), ("Platform, RNA CDS", "rnacds")]:
    if col in tab:
        for fam in ["forwarded", "exclusive", "intensified", "buffered"]:
            record(**{f"n_{fam}_{key}": nclass(col, fam)})
        record(**{f"n_regulated_{key}": int((tab[col] != "not significant").sum())})
for k in res:
    col = names[k]
    for fam in ["forwarded", "exclusive", "intensified", "buffered"]:
        record(**{f"n_{fam}_{k}": nclass(col, fam)})

# robust core: same class (including direction) in every scheme run
regcols = list(tab.columns)
same = tab[regcols].nunique(axis=1).eq(1) & (tab[regcols[0]] != "not significant")
core = tab.loc[same, regcols[0]]
core.rename("class").to_csv(RESULTS / "robust_core_genes.csv")
record(n_core=int(len(core)), **{f"n_core_{fam}": int(core.str.startswith(fam).sum())
                                 for fam in ["forwarded", "exclusive", "intensified", "buffered"]})
bufany = tab[regcols].apply(lambda r: r.str.startswith("buffered")).any(axis=1)
record(n_buffered_any=int(bufany.sum()),
       n_buffered_all=int(tab[regcols].apply(lambda r: r.str.startswith("buffered")).all(axis=1).sum()))

# sentences for the manuscript, chosen from the numbers (no hand editing needed)
_nb = json.loads(NUMBERS.read_text()) if NUMBERS.exists() else {}
_b = {k: _nb.get(f"n_buffered_{k}") for k in ["S1", "S2", "S3", "S4", "S5"]}
if all(v is not None and v == v for v in _b.values()) and _b["S1"] > 0:
    norm_change = max(abs(_b["S2"] - _b["S1"]), abs(_b["S3"] - _b["S1"])) / _b["S1"]
    count_change = abs(_b["S4"] - _b["S1"]) / _b["S1"]
    if norm_change < 0.10 and count_change >= 0.25:
        sent = ("Normalisation choices therefore changed the number of buffered genes by less than 10%, whereas the RNA-seq "
                "counting region changed it by more than 25%.")
        disc = ("Excluding mitochondrial transcripts from normalisation, or normalising each sequencing type separately, "
                "changed the classes much less than the counting region did.")
    elif norm_change >= 0.10 and count_change >= 0.25:
        sent = ("Both normalisation and the counting region changed the number of buffered genes substantially, so the class "
                "cannot be interpreted without fixing both choices.")
        disc = ("Normalisation, including exclusion of mitochondrial transcripts, also changed the classes substantially.")
    else:
        sent = ("In the local reanalysis the buffered class changed by less than a quarter across schemes, so the large "
                "difference between the two platform runs is the clearest sign of sensitivity to counting.")
        disc = ("Our local schemes changed the classes less than the two platform runs differed.")
    record(buffered_sentence=sent, buffered_discussion=disc,
           buffered_norm_change_pct=round(100 * norm_change, 1), buffered_count_change_pct=round(100 * count_change, 1))

# transitions: platform whole-transcript -> platform CDS
if "Platform, RNA CDS" in tab:
    fam = lambda s: s.str.replace("_up", "").str.replace("_down", "")
    tr = pd.crosstab(fam(tab["Platform, RNA whole transcript"]), fam(tab["Platform, RNA CDS"]))
    tr.to_csv(RESULTS / "deltaTE_transitions_main_to_rnaCDS.csv")
    print(tr)

# GC content / length, if a FASTA was exported
fa = sorted(glob.glob(str(a.eb / "*.fa")) + glob.glob(str(a.eb / "*.fasta")))
if fa:
    seqs, name = {}, None
    for line in open(fa[0]):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line)
    rows = []
    for k, v in seqs.items():
        s = "".join(v).upper()
        gene = k.split("|")[1] if "|" in k else k
        rows.append((gene.upper(), (s.count("G") + s.count("C")) / max(len(s), 1), len(s)))
    gc = pd.DataFrame(rows, columns=["Gene", "GC", "length"]).groupby("Gene").first()
    r1 = res["S1"].join(gc, how="inner")
    from scipy.stats import spearmanr
    for v in ["dRNA_log2FC", "dTE_log2FC"]:
        for cov in ["GC", "length"]:
            rho, p = spearmanr(r1[v], r1[cov], nan_policy="omit")
            record(**{f"rho_{v}_{cov}": round(float(rho), 3), f"p_{v}_{cov}": float(p)})
    r1.to_csv(RESULTS / "deltaTE_S1_with_GC_length.csv")

# ---------------- figure
fig = new_fig(a.journal, "double", 150)
fams = ["forwarded", "exclusive", "intensified", "buffered"]
cols = list(tab.columns)
axA = fig.add_axes([0.36, 0.56, 0.42, 0.36])
M = np.array([[nclass(c, f) for f in fams] for c in cols])
for j, f in enumerate(fams):
    v = M[:, j]
    for i in range(len(cols)):
        frac = v[i] / max(v.max(), 1)
        axA.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color=CLASS_COL[f], alpha=0.15 + 0.75 * frac, lw=0))
        axA.text(j, i, f"{v[i]:,}", ha="center", va="center", fontsize=8)
axA.set_xlim(-0.5, len(fams) - 0.5); axA.set_ylim(len(cols) - 0.5, -0.5)
axA.set_xticks(range(len(fams)), ["Forwarded", "Exclusive", "Intensified", "Buffered"])
axA.xaxis.tick_top()
axA.set_yticks(range(len(cols)), cols)
for sp in axA.spines.values():
    sp.set_visible(False)
axA.tick_params(length=0)
axA.set_title("Genes per class under each counting and normalisation choice", pad=22)
panel(axA, "A", dx=-0.75, dy=1.12)
if "Platform, RNA CDS" in tab:
    ax = fig.add_axes([0.36, 0.08, 0.34, 0.36])
    order = ["not significant", "forwarded", "exclusive", "intensified", "buffered"]
    m = tr.reindex(index=order, columns=order).fillna(0)
    ax.imshow(np.log10(m.values + 1), cmap="Greys", vmin=0, vmax=np.log10(m.values.max() + 1) * 1.25)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = int(m.values[i, j])
            ax.text(j, i, f"{v:,}", ha="center", va="center", fontsize=8,
                    color="white" if np.log10(v + 1) > np.log10(m.values.max() + 1) * 0.75 else "black")
    short = ["n.s.", "Fwd", "Excl", "Int", "Buf"]
    ax.set_xticks(range(5), short); ax.set_yticks(range(5), short)
    ax.set_xlabel("RNA-seq counted over CDS"); ax.set_ylabel("RNA-seq counted\nover whole transcript")
    ax.set_title("Platform classes: genes moving between classes")
    for sp in ax.spines.values():
        sp.set_visible(False)
    panel(ax, "B", dx=-0.75)
save(fig, "Fig4", a.journal)
