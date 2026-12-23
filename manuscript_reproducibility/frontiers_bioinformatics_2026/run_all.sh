#!/usr/bin/env bash
# Reproduces all results and figures. Run from this folder:  bash run_all.sh
# The IBD inputs (data/IBD_*.csv) are already included; to rebuild them from the public
# resource, see scripts/04a_IBD_prepare_inputs.R.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results figures
Rscript -e 'stopifnot(packageVersion("OmicNetR") == "0.2.0")'  # version described in the article
for s in 00_verify_omic_scca 01_nutrimouse 02_MC903_input_qc 03_MC903_omicnetr 04_IBD_omicnetr 06_reviewer_checks 05_figures; do
  echo "== $s"; Rscript "scripts/$s.R"
done
Rscript -e 'suppressPackageStartupMessages({library(OmicNetR); library(mixOmics); library(igraph); library(ggplot2)}); writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")'
echo "Done. Compare results/*.txt with the values reported in the manuscript."
