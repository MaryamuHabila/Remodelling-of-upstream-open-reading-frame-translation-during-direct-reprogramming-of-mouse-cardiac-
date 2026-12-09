#!/usr/bin/env bash
# Runs every figure script for both journals. Usage:
#   bash run_all.sh /path/to/New/1 /path/to/New/eirnabio
# With no arguments the paths in config.py are used.

cd "$(dirname "$0")/scripts"
QC=${1:+--qc "$1"}; EB=${2:+--eb "$2"}
# CDS coordinates: run 06a_cds_from_ensembl.py yourself once (needs internet), then check config/cds_coordinates.tsv
for J in nargab plos; do
  for S in 01_library_features 02_leader_reads 03_rna_coverage 04_deltaTE_sensitivity 05_translons 05b_translon_comparison 06_uorf_profiles 07_elongation_supp 10_supplementary; do
    echo "== $S ($J)"
    python3 "$S.py" $QC $EB --journal $J || echo "!! $S stopped - read the message above, fix, and re-run this script alone"
  done
done
EBDIR=${2:-$(python3 -c "import sys; sys.path.insert(0, '..'); import config; print(config.EB_DIR)")}
if command -v Rscript >/dev/null; then
  Rscript 08_deltaTE_DESeq2_check.R "$EBDIR/deltaTE_main.zip" ../results || echo "R check failed (see message above)"
  Rscript 09_enrichment.R ../results || echo "R enrichment failed (see message above)"
  python3 11_r_check_summary.py || echo "R check summary skipped"
fi
echo "Done. Figures in figures/, numbers in results/numbers.json, supplementary files in submission/."
