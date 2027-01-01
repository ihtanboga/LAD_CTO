#!/bin/sh
# Runs the analysis in order. Roughly 20 minutes on 10 cores.
set -e
cd "$(dirname "$0")"
for s in 00_clean 01_data 02_samplesize 03_final_model 04_validate 05_bootstrap 06_sensitivity 07_report 08_anova; do
  echo "== $s"; Rscript "$s.R"
done
