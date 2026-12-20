#!/usr/bin/env bash
# Reproduce every table, figure and number of the comment and its online appendix into output/, then check the result
# against the reference ledger and checksums (output/reproduction_report.json). Run from anywhere:  ./run_all.sh
# Inputs as in README.md (data/). Needs python3.13 with requirements.txt, pdftotext (Poppler) and LaTeX (for the figures).
# About 20 minutes on one core of a 2026 Apple laptop; logs in work/.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3.13}
for tool in "$PY" pdftotext latex; do command -v "$tool" > /dev/null || { echo "$tool not found (README.md, Requirements)"; exit 1; }; done
mkdir -p work output/results
T0=$(date +%s)
step() {   # step <label> <script>
  local t=$(date +%s)
  printf '%s  %-50s' "$(date '+%H:%M:%S')" "$1"
  "$PY" -I "code/$2" > "work/${2%.py}.log" 2>&1 || { echo "FAILED (work/${2%.py}.log)"; tail -20 "work/${2%.py}.log"; exit 1; }
  echo "$(( $(date +%s) - t )) s"
}
printf '%s  %-50s' "$(date '+%H:%M:%S')" "0. inputs against data/inputs.sha256"; "$PY" -I code/verify.py --inputs
step "1. reading the data, first check of the dating" swlib.py
step "2. core exhibits of the paper, both datings" core.py
step "3. Figures 3 and 6-14 of the paper, both datings" sw_figures.py
step "4. mechanism, robustness and diagnostics" mechanism.py
step "5. pre-COVID sample from 1960" start1960.py
step "6. April 2020 and the loadings" april2020.py
step "7. counts, settings and derived numbers" facts.py
step "8. every ledger entry recomputed" ledger.py
step "9. tables and figures of the comment" exhibits.py
step "10. the 32 industrial production series, correctly dated" series.py
echo "$(date '+%H:%M:%S')  11. check against the reference"
"$PY" -I code/verify.py
echo "total $(( $(date +%s) - T0 )) s"
