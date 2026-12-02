# Scripts for: Remodelling of upstream open reading frame translation during direct reprogramming of mouse cardiac fibroblasts into cardiomyocytes

These scripts regenerate the statistics, supporting tables and figure elements reported in the manuscript from the analysis outputs in `results_scripts/` (deltaTE results, enrichment tables, 5′ leader/CDS results, translated ORF calls, frame-resolved summaries and contaminant counts).

## Python

| Script | Produces |
|---|---|
| `python/reproduce_manuscript_statistics.py` | Every number quoted in the Results: class counts (Table 2), mitochondrial read shares (Fig 3a,b), normalisation offset sensitivity (Fig 3c,d; S8 Table), uORF counts and lengths (Fig 5a,b), uORF/CDS ratios and leader shares (Fig 5c,e; Table 3), leader-shift statistics (Fig 6a), contaminant breakdown (Table 1; S6 Table) |
| `python/make_fig7_model.py` | Fig 7 schematic |
| `python/prepare_plos_figures.py` | PLOS-compliant TIFF versions of the figures |

Requirements: Python 3.10 or later with pandas, numpy, scipy, statsmodels, matplotlib and Pillow.

```
python3 python/reproduce_manuscript_statistics.py --results results_scripts --out stats_out
python3 python/make_fig7_model.py Fig7
python3 python/prepare_plos_figures.py Fig*.png --out plos_figures
```

## R

| Script | Produces |
|---|---|
| `R/offset_and_leader_tests.R` | Normalisation offset sensitivity (Fig 3c and S8 Table) and the Mann–Whitney and Fisher tests linking leader shifts to translational efficiency (Fig 6a), in base R |
| `R/normalisation_refit_DESeq2.R` | Exact refit of the TE interaction model with median-of-ratios and total-read size factors (S8 Table, sheet a); requires the raw Ribo-seq and RNA-seq count matrices and DESeq2 |

```
Rscript R/offset_and_leader_tests.R results_scripts stats_out_R
Rscript R/normalisation_refit_DESeq2.R ribo_counts.csv rna_counts.csv refit.csv
```

Raw sequencing data: GEO GSE196124.
