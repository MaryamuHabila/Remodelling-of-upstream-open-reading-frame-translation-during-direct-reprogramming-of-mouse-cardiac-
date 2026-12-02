#!/usr/bin/env python3
"""Convert figure PNGs to PLOS-compliant TIFFs: RGB, no alpha, LZW compression, 300 dpi,
width at most 2,250 px and height at most 2,625 px (aspect ratio kept).
Usage: python3 prepare_plos_figures.py Fig1.png Fig2.png ... --out plos_figures
Requires: Pillow"""
import argparse
import os

from PIL import Image

ap = argparse.ArgumentParser()
ap.add_argument("figures", nargs="+")
ap.add_argument("--out", default="plos_figures")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
for path in a.figures:
    im = Image.open(path).convert("RGB")
    w, h = im.size
    scale = min(1.0, 2250 / w, 2625 / h)
    if scale < 1:
        im = im.resize((round(w * scale), round(h * scale)), Image.LANCZOS)
    name = os.path.splitext(os.path.basename(path))[0] + ".tif"
    im.save(os.path.join(a.out, name), dpi=(300, 300), compression="tiff_lzw")
    print(name, im.size)
