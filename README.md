# Reanalysis of ribosome profiling during direct cardiac reprogramming

Code and processed results for: Usman, M.H. "Reanalysis of ribosome profiling during direct cardiac reprogramming
identifies translated upstream open reading frames in Jph2 and Atp2a2".

Data: GEO GSE196124 (Xie et al., 2023, Nat. Cardiovasc. Res.). Processing and the exported tables used here were
produced on EIRNA Bio Connect; the exported tables are not redistributed.

- `scripts/01-07, 05b, 06a, 10` (Python): figures 1-6, supplementary figures S1-S4, supplementary tables
- `scripts/08, 09` (R): DESeq2 cross-check and GO enrichment; `scripts/11`: summary of the R cross-check
- `results/`: processed tables and `numbers.json` (every number quoted in the manuscript)
- `figures/nargab/`: Figures 1-6 and Supplementary Figures S1-S4 as produced by the scripts

Run: `pip install -r requirements.txt`, set the export folders in `config.py`, then `bash run_all.sh`.
Python 3.12, PyDESeq2 0.7.0.

## Licence

Released under the MIT licence (see LICENSE).
