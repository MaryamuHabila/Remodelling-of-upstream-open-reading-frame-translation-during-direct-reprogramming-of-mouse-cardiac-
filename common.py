"""Shared helpers for the GSE196124 reanalysis (version 4).

Every script reads the files exactly as they were exported from EIRNABio Connect
into two folders:

    <New>/1          Data Quality exports (read lengths, periodicity, origin, metagenes,
                     nucleotide composition, counts tables)
    <New>/eirnabio   everything else (Differential Expression zips, Diff CDS/Leader,
                     silhouette, Translon Explorer, sub-codon profiles, comparison
                     plots, pause detection, codon occupancy, readthrough)

Set the folder locations once in config.py (or with --qc / --eb on the command line).
Figures are written for one journal at a time: --journal nargab | plos.
Every number quoted in the manuscripts is written to results/numbers.json by the
script that computes it, so the manuscript builder never needs a typed-in value.
"""
from __future__ import annotations
import argparse, glob, io, json, os, re, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"
FIGDIR = ROOT / "figures"
RESULTS.mkdir(exist_ok=True)
FIGDIR.mkdir(exist_ok=True)

sys.path.insert(0, str(ROOT))
try:
    import config  # noqa
    QC_DEFAULT, EB_DEFAULT = config.QC_DIR, config.EB_DIR
except Exception:
    QC_DEFAULT = str(ROOT.parent / "1")
    EB_DEFAULT = str(ROOT.parent / "eirnabio")

SAMPLES_RPF = ["Day0_rep1_rpf", "Day0_rep2_rpf", "Day5_rep1_rpf", "Day5_rep2_rpf"]
SAMPLES_RNA = ["Day0_rep1_rna", "Day0_rep2_rna", "Day5_rep1_rna", "Day5_rep2_rna"]
COND = {s: ("Day 0" if s.startswith("Day0") else "Day 5") for s in SAMPLES_RPF + SAMPLES_RNA}
# one colour per condition, used in every figure (rule: a colour bound to an entity stays bound)
C_D0, C_D5 = "#7A7A7A", "#B2182B"          # grey = control fibroblasts, red = MGT day 5
C_RNA = "#2166AC"
FRAME_COLS = ["#D6604D", "#4DAC26", "#4393C3"]  # frame 1/2/3 as in the platform's sub-codon plots
CLASS_COL = {"forwarded": "#2166AC", "exclusive": "#D6604D", "intensified": "#762A83",
             "buffered": "#E08214", "nonsig": "#BBBBBB"}


def label(sample: str) -> str:
    m = re.match(r"Day(\d)_rep(\d)_(rpf|rna)", sample)
    return f"D{m.group(1)}-{m.group(2)}" if m else sample


def args(desc: str):
    p = argparse.ArgumentParser(description=desc)
    p.add_argument("--qc", default=QC_DEFAULT, help="folder with Data Quality exports ('1')")
    p.add_argument("--eb", default=EB_DEFAULT, help="folder with the other exports ('eirnabio')")
    p.add_argument("--journal", default="nargab", choices=["nargab", "plos"])
    a = p.parse_args()
    a.qc, a.eb = Path(a.qc), Path(a.eb)
    for d in (a.qc, a.eb):
        if not d.exists():
            sys.exit(f"Folder not found: {d}. Edit config.py or pass --qc / --eb.")
    return a

# ----------------------------------------------------------------------------------------
# reading files exactly as exported
# ----------------------------------------------------------------------------------------

def find(folder: Path, pattern: str, required=True):
    """Return the first file in folder matching a glob (case-insensitive, tolerant of
    stray spaces such as 'metagene_stop_rna.csv .csv')."""
    pat = re.compile(fnmatch_to_re(pattern), re.I)
    hits = sorted(p for p in folder.iterdir() if pat.fullmatch(p.name.strip()))
    if not hits:
        if required:
            sys.exit(f"Missing export in {folder}: {pattern}")
        return None
    return hits[0]


def fnmatch_to_re(p):
    return "".join(".*" if c == "*" else "." if c == "?" else re.escape(c) for c in p)


def read_csv(path, **kw) -> pd.DataFrame:
    with open(path, "rb") as fh:
        if fh.read(4) == b"\x89PNG":
            raise ValueError(f"{Path(path).name} is a PNG image saved with a .csv name; "
                             "re-download the CSV from the platform")
    df = pd.read_csv(path, **kw)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def read_zip_member(zpath, endswith: str, sep=",", header="infer") -> pd.DataFrame | None:
    with zipfile.ZipFile(zpath) as z:
        names = [n for n in z.namelist() if n.endswith(endswith) and "__MACOSX" not in n]
        if not names:
            return None
        with z.open(names[0]) as fh:
            df = pd.read_csv(fh, sep=sep, header=header)
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    return df


def zip_members(zpath):
    with zipfile.ZipFile(zpath) as z:
        return [n for n in z.namelist() if "__MACOSX" not in n]


def gene_list(zpath, cls: str) -> set:
    with zipfile.ZipFile(zpath) as z:
        names = [n for n in z.namelist() if n.endswith(f"gene_lists/{cls}.txt")]
        if not names:
            return set()
        txt = z.read(names[0]).decode()
    return {g.strip() for g in txt.splitlines() if g.strip()}


def counts_by_sample(zpath) -> dict:
    """counts_gene_raw_*.zip / counts_tx_raw_*.zip -> {sample: DataFrame}."""
    out = {}
    with zipfile.ZipFile(zpath) as z:
        for n in z.namelist():
            m = re.search(r"(Day\d_rep\d_(?:rpf|rna))", n)
            if m and n.endswith(".csv"):
                with z.open(n) as fh:
                    df = pd.read_csv(fh)
                df.columns = [c.strip() for c in df.columns]
                out[m.group(1)] = df
    return out


def utr3_breakdown(path) -> pd.DataFrame:
    """utr3_periodicity.csv has a summary block then 'Files breakdown:'."""
    txt = Path(path).read_text().splitlines()
    i = [k for k, l in enumerate(txt) if l.startswith("Files breakdown")][0]
    df = pd.read_csv(io.StringIO("\n".join(txt[i + 1:])))
    df.columns = [c.strip() for c in df.columns]
    df = df.rename(columns={c: "minus" for c in df.columns if "-1" in c})
    df = df.rename(columns={c: "inframe" for c in df.columns if "In-frame" in c})
    df = df.rename(columns={c: "plus" for c in df.columns if "+1" in c})
    return df


def translon_table(path) -> pd.DataFrame:
    df = read_csv(path)
    keep = ["Gene", "Transcript", "Start", "Stop", "Length", "Probability",
            "Avg. read density", "Start codon", "Type"]
    return df[[c for c in keep if c in df.columns]]

# ----------------------------------------------------------------------------------------
# numbers registry
# ----------------------------------------------------------------------------------------
NUMBERS = RESULTS / "numbers.json"


def record(**kv):
    """Store numbers for the manuscript. Values are rounded for print by the caller."""
    d = json.loads(NUMBERS.read_text()) if NUMBERS.exists() else {}
    for k, v in kv.items():
        if isinstance(v, (np.integer,)):
            v = int(v)
        if isinstance(v, (np.floating,)):
            v = float(v)
        if isinstance(v, float) and v != v:
            v = None  # NaN is not valid JSON
        d[k] = v
    NUMBERS.write_text(json.dumps(d, indent=1, sort_keys=True))


def fmt_int(n):
    return f"{int(round(n)):,}"


def fmt_p(p):
    if p < 1e-3:
        m, e = f"{p:.1e}".split("e")
        return f"{m} × 10^{int(e)}^"
    return f"{p:.3f}"

# ----------------------------------------------------------------------------------------
# figure style (journal rules; plain matplotlib so the scripts run anywhere)
# NARGAB: width <= 84 mm (single) or 178 mm (double), height <= 230 mm, text >= 5 pt,
#         300 dpi at final size, editable PDF preferred, <= 2 MB.
# PLOS:   TIFF (LZW) or EPS, 789-2250 px wide at 300 dpi (6.68-19.05 cm), height <= 2625 px,
#         Arial 8-12 pt, RGB, no alpha channel, file named Fig1.tif ...
# We draw at 8 pt minimum so one figure satisfies both journals.
# ----------------------------------------------------------------------------------------
MM = 1 / 25.4
WIDTH = {"nargab": {"single": 84 * MM, "double": 178 * MM},
         "plos": {"single": 132 * MM, "double": 190 * MM}}
MAXH = {"nargab": 230 * MM, "plos": 222 * MM}


def style(journal="nargab"):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
        "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.titleweight": "normal", "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.dpi": 300, "figure.dpi": 100, "lines.linewidth": 1.0,
    })


def new_fig(journal, width="double", height_mm=150, **kw):
    w = WIDTH[journal][width]
    h = min(height_mm * MM, MAXH[journal])
    return plt.figure(figsize=(w, h), **kw)


def panel(ax, letter, dx=-0.16, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="left")


def save(fig, name, journal):
    """NARGAB -> figures/nargab/<name>.pdf (+ PNG preview);
       PLOS   -> figures/plos/<FigN>.tif (300 dpi, LZW, RGB, no alpha) (+ PNG preview)."""
    out = FIGDIR / journal
    out.mkdir(parents=True, exist_ok=True)
    png = out / f"{name}.png"
    fig.savefig(png, dpi=300)
    if journal == "nargab":
        fig.savefig(out / f"{name}.pdf")
    else:
        from PIL import Image
        im = Image.open(png).convert("RGB")
        im.save(out / f"{name}.tif", compression="tiff_lzw", dpi=(300, 300))
        if im.size[0] > 2250 or im.size[1] > 2625:
            print(f"WARNING {name}: {im.size} px exceeds PLOS limits")
    plt.close(fig)
    print(f"saved {out / name}.*")
