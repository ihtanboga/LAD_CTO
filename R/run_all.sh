#!/bin/sh
# Runs the Nov15 analysis in order. Roughly 15 minutes on 10 cores.
set -e
cd "$(dirname "$0")"
for s in 01_data 02_samplesize 03_final_model 04_validate 05_bootstrap 06_sensitivity 07_report 08_docx; do
  echo "== $s"; Rscript "$s.R"
done
