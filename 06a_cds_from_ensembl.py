"""06a - fill config/cds_coordinates.tsv automatically.

For every sub-codon export in eirnabio (GENE_ENSMUST..._code_subcodon*.csv) this script:
  1. rebuilds the platform's own transcript sequence from the 'Sequence' column;
  2. downloads the annotated CDS sequence of the same transcript from Ensembl (REST API);
  3. finds the CDS inside the platform sequence, so the coordinates are in the platform's numbering.
It writes config/cds_coordinates.tsv (1-based, inclusive; cds_stop includes the stop codon) and
prints a check line per gene. Needs internet. Run once, before 06_uorf_profiles.py.

    python 06a_cds_from_ensembl.py            (paths from config.py)
    python 06a_cds_from_ensembl.py --eb /path/to/eirnabio
"""
import json, re, sys, time, urllib.request
import pandas as pd
from common import *

a = args(__doc__.splitlines()[0])
out = ROOT / "config" / "cds_coordinates.tsv"
old = pd.read_csv(out, sep="\t", dtype=str) if out.exists() else pd.DataFrame(columns=["gene", "transcript", "cds_start", "cds_stop"])


def ensembl_get(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except Exception:
            time.sleep(1)
    return None


def gene_cds_candidates(gene):
    """All CDS sequences of the gene's current Ensembl transcripts (used when the platform's
    transcript ID is no longer in Ensembl)."""
    g = ensembl_get(f"https://rest.ensembl.org/lookup/symbol/mus_musculus/{gene}?expand=1;content-type=application/json")
    out = []
    for t in (g or {}).get("Transcript", []):
        if t.get("Translation"):
            j = ensembl_get(f"https://rest.ensembl.org/sequence/id/{t['id']}?type=cds;content-type=application/json")
            if j:
                out.append((t["id"], j["seq"].upper()))
    return out


def ensembl_cds(tx):
    url = f"https://rest.ensembl.org/sequence/id/{tx}?type=cds;content-type=application/json"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)["seq"].upper()
        except Exception as e:
            err = e; time.sleep(2)
    print(f"  Ensembl request failed for {tx}: {err}")
    return None


rows, seen = [], set()
for p in sorted(a.eb.iterdir()):
    m = re.match(r"([A-Za-z0-9\-]+)_(ENSMUST\d+)_.*subcodon.*\.csv$", p.name, re.I)
    if not m or m.group(2) in seen:
        continue
    gene, tx = m.group(1).upper(), m.group(2)
    seen.add(tx)
    d = read_csv(p)
    if "Sequence" not in d:
        print(f"{gene}: no Sequence column in {p.name}; skipped"); continue
    seq = "".join(d.sort_values("Position").Sequence.astype(str)).upper().replace("U", "T")
    cds = ensembl_cds(tx)
    note = "exact match"
    if cds is None:  # retired transcript ID: try the gene's current transcripts
        hits = [(t, c) for t, c in gene_cds_candidates(gene.capitalize()) if c in seq]
        if not hits:
            print(f"{gene} {tx}: no current Ensembl CDS found inside the platform sequence - fill this row by hand"); continue
        t, cds = max(hits, key=lambda h: len(h[1]))
        note = f"exact match via current transcript {t}"
    i = seq.find(cds)
    if i < 0:  # Ensembl version may differ slightly: anchor on the first 60 nt of the CDS
        i = seq.find(cds[:60]); note = "matched on first 60 nt only - CHECK"
    if i < 0:
        print(f"{gene} {tx}: Ensembl CDS not found in the platform sequence - fill this row by hand"); continue
    start, stop = i + 1, i + len(cds)
    ok = seq[i:i + 3] == "ATG" and seq[stop - 3:stop] in {"TAA", "TAG", "TGA"}
    print(f"{gene:8s} {tx}  CDS {start}-{stop}  start codon {seq[i:i+3]}  stop codon {seq[stop-3:stop]}  "
          f"({note}{'' if ok else '; start/stop codon unexpected - CHECK'})")
    rows.append(dict(gene=gene, transcript=tx, cds_start=start, cds_stop=stop))

new = pd.DataFrame(rows, columns=["gene", "transcript", "cds_start", "cds_stop"])
keep = old[~old.transcript.isin(new.transcript)] if len(old) else old
res = pd.concat([keep, new.astype(str)], ignore_index=True)
res.to_csv(out, sep="\t", index=False)
print(f"\nwrote {out} ({len(res)} transcripts). Rows kept from before without a new value: {len(keep)}")
