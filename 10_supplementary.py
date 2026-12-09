"""10 - Assemble the supplementary files for submission from what scripts 01-07 wrote.

Outputs (in submission/<journal>/):
  Supplementary_Tables_S1-S6.xlsx   one sheet per table (NARGAB) / S1_Table.xlsx ... S6_Table.xlsx (PLOS)
  Supplementary_Figures_S1-S4.pdf   one page per supplementary figure with its title (NARGAB only;
                                    PLOS takes S1_Fig.tif ... as separate uploads from figures/plos)
  Main figures copied with journal-ready names: NARGAB Figure1.pdf ... ; PLOS Fig1.tif ...
Any column holding a platform link (project short code) is removed from every table.
"""
import shutil
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from common import *

a = args(__doc__.splitlines()[0])
out = ROOT / "submission" / a.journal
out.mkdir(parents=True, exist_ok=True)

TABLES = {
    "S1": ("Library metrics", ["fig1_periodicity_by_sample.csv", "fig1_read_origin.csv"]),
    "S2": ("Leader hot spots and leader-CDS tests", ["leader_hotspots.csv", "diffleader_summary.csv", "diffleader_filtered_candidates.csv"]),
    "S3": ("deltaTE classes by scheme and robust core", ["deltaTE_scheme_summary.csv", "robust_core_genes.csv", "deltaTE_scheme_classes.csv"]),
    "S4": ("Translated ORFs and uORF host genes", ["translons_all_types.csv", "uorf_host_genes.csv"]),
    "S5": ("In-frame uORF to CDS ratios", ["uorf_cds_ratios.csv"]),
    "S6": ("Comparison-mode results, all tested uORFs", ["translon_comparison_all_tested.csv", "translon_comparison_all.csv"]),
}


def clean(df):
    drop = [c for c in df.columns if df[c].astype(str).str.contains("eirnabioconnect", case=False, regex=False).any()
            or "link" in str(c).lower() or "genome browser" in str(c).lower() or "comparison plot" in str(c).lower()
            or "subcodon profile" in str(c).lower()]
    return df.drop(columns=drop)


def sheets(tid):
    title, files = TABLES[tid]
    got = []
    for f in files:
        p = RESULTS / f
        if p.exists():
            got.append((f.replace(".csv", "")[:31], clean(pd.read_csv(p))))
        else:
            print(f"  {tid}: {f} not found (run the script that makes it)")
    return title, got


if a.journal == "nargab":
    with pd.ExcelWriter(out / "Supplementary_Tables_S1-S6.xlsx") as xw:
        readme = []
        for tid in TABLES:
            title, got = sheets(tid)
            for name, df in got:
                sh = f"{tid}_{name}"[:31]
                df.to_excel(xw, sheet_name=sh, index=False)
                readme.append(dict(table=f"Supplementary Table {tid}", title=title, sheet=sh, rows=len(df)))
        pd.DataFrame(readme).to_excel(xw, sheet_name="README", index=False)
    print("wrote", out / "Supplementary_Tables_S1-S6.xlsx")
else:
    for tid in TABLES:
        title, got = sheets(tid)
        if got:
            with pd.ExcelWriter(out / f"{tid}_Table.xlsx") as xw:
                for name, df in got:
                    df.to_excel(xw, sheet_name=name[:31], index=False)
    print("wrote S1_Table.xlsx ... S6_Table.xlsx in", out)

FIGT = {"S1": "Regions of the 100 highest-scoring pause sites at day 0 and day 5.",
        "S2": "Sub-codon profiles of Atf5, Slc35a4 and Loxl1.",
        "S3": "A-site codon occupancy, termination metagene and readthrough calls.",
        "S4": "uORF occupancy relative to the CDS at day 0 and day 5 for all uORFs tested in comparison mode."}
figdir = ROOT / "figures" / a.journal
if a.journal == "nargab":
    pages = []
    for s, t in FIGT.items():
        png = figdir / f"{s}_Fig.png"
        if not png.exists():
            print("  missing", png.name); continue
        im = Image.open(png).convert("RGB")
        head = 120
        page = Image.new("RGB", (im.width, im.height + head), "white")
        page.paste(im, (0, head))
        d = ImageDraw.Draw(page)
        try:
            font = ImageFont.truetype("Arial.ttf", 40)
        except Exception:
            font = ImageFont.load_default()
        d.text((40, 35), f"Supplementary Figure {s}. {t}", fill="black", font=font)
        pages.append(page)
    if pages:
        pages[0].save(out / "Supplementary_Figures_S1-S4.pdf", save_all=True, append_images=pages[1:], resolution=300)
        print("wrote", out / "Supplementary_Figures_S1-S4.pdf")
    for i in range(1, 7):
        for ext in ["pdf", "png"]:
            f = figdir / f"Fig{i}.{ext}"
            if f.exists():
                shutil.copy(f, out / f"Figure{i}.{ext}")
else:
    for f in sorted(figdir.glob("*.tif")):
        shutil.copy(f, out / f.name)
print("submission files in", out)
