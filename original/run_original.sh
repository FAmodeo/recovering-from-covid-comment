#!/usr/bin/env bash
# Optional check: run Stock and Watson's own MATLAB and Stata code as they ship it (as read), with the two-line fix
# (corrected), and with the fix and two factors (corrected_2F), and match every object the comment uses with the Python
# results in output/results/. Writes output/results/original_code_match.json (the package ships the reference run's copy, from
# which the Bai-Ng values of the comment are read), then refreshes the ledger, the exhibits and the check; scratch in work/original/.
#
# Needs: MATLAB (R2026a used) and Stata (StataNow 19.5 SE used); the Python results of ./run_all.sh; and, for 15 helper
# functions the package calls but does not ship, the Maroz-Stock-Watson (2021) package unzipped in data/msw2021/ and the
# Stock-Watson (2016) Handbook package unzipped in data/sw2016/ (see README.md). Run from anywhere:
#     MATLAB=/Applications/MATLAB_R2026a.app/bin/matlab STATA=stata-se ./original/run_original.sh
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT=$(pwd)
W="$ROOT/work/original"
PKG="$ROOT/data/ReplicationFiles James Stock"
MATLAB=${MATLAB:-matlab}
STATA=${STATA:-stata-se}
PY=${PYTHON:-python3.13}
OLD='/Users/mwatson/Dropbox/BPEA_2025/ReplicationFiles_Final/'
log() { printf '%s  %s\n' "$(date '+%H:%M:%S')" "$*"; }
for tool in "$MATLAB" "$STATA" "$PY" patch; do command -v "$tool" > /dev/null || { echo "$tool not found (set MATLAB, STATA, PYTHON)"; exit 1; }; done
for f in core sw_figures; do [ -f "output/results/$f.json" ] || { echo "output/results/$f.json missing: run ./run_all.sh first"; exit 1; }; done

rm -rf "$W"
mkdir -p "$W/helpers" "$W/drivers" "$W/export" "$W/stata" "$W/py_work"

log "1. helper functions: 15 from Watson's packages (checked against their SHA-256), 5 written for this check"
while IFS=$'\t' read -r name src rel sum; do
  f="$ROOT/data/$src/$rel"
  [ -f "$f" ] || { echo "missing $f: unzip the package into data/$src/ (README.md)"; exit 1; }
  [ "$("$PY" -I -c 'import hashlib,sys; print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$f")" = "$sum" ] || { echo "checksum differs: $f"; exit 1; }
  cp "$f" "$W/helpers/$name"
done < "$ROOT/original/helpers_from_watson.tsv"
cp "$ROOT"/original/helpers/*.m "$W/helpers/"
cp "$ROOT/original/run_package.m" "$W/drivers/"

log "2. three copies of the package: the authors' root folder replaced by the copy's own path; the fix; two factors"
for run in ReplicationFiles ReplicationFiles_corrected ReplicationFiles_corrected_2F; do
  D="$W/$run"
  cp -R "$PKG" "$D"
  for f in Matlab/Create_Data_Set/CreateDataSet_Raw.m Matlab/Create_Data_Set/Covid_Death_Data_Monthly.m \
           Matlab/Create_Data_Set/Data_Appendix_1.m STATA/VAR_F1F2_Stability.do STATA/VAR_F1F2_Stability_2.do; do
    sed -i.orig "s|$OLD|$D/|g" "$D/$f" && rm "$D/$f.orig"
  done
  mkdir -p "$D/Matlab/mat" "$D/Matlab/out" "$D/Matlab/fig"          # output folders the scripts expect
done
patch -s -p1 -d "$W/ReplicationFiles_corrected" < "$ROOT/original/fix_first_obs.patch"
patch -s -p1 -d "$W/ReplicationFiles_corrected_2F" < "$ROOT/original/fix_first_obs.patch"
patch -s -p1 -d "$W/ReplicationFiles_corrected_2F" < "$ROOT/original/two_factors.patch"

log "3. scan of every .m and .do file for system calls, file deletion and network access (stops on any unexpected hit)"
"$PY" -I "$ROOT/original/scan.py" "$W/ReplicationFiles" "$W/ReplicationFiles_corrected" "$W/ReplicationFiles_corrected_2F" "$W/helpers" | tee "$W/scan.txt"

log "4. MATLAB: one process per copy (as read, corrected, corrected with two factors)"
"$MATLAB" -batch "cd('$W/drivers'); run_package('$W/ReplicationFiles', '$W/export/as_read')"
"$MATLAB" -batch "cd('$W/drivers'); run_package('$W/ReplicationFiles_corrected', '$W/export/corrected')"
"$MATLAB" -batch "cd('$W/drivers'); run_package('$W/ReplicationFiles_corrected_2F', '$W/export/corrected_2F', {'data','monthly','quarterly','counterfactual','fig14','andrews'})"
for c in as_read corrected corrected_2F; do
  if grep -q FAILED "$W/export/$c/run_log.txt"; then echo "MATLAB step failed:"; cat "$W/export/$c/run_log.txt"; exit 1; fi
done

log "5. Stata: the two VAR do-files of Figure 14, each in its own empty folder (both write irf1.irf), as read and corrected"
for cell in as_read corrected; do
  run=ReplicationFiles; [ "$cell" = corrected ] && run=ReplicationFiles_corrected
  for pair in "var_1985:VAR_F1F2_Stability.do" "var_2021:VAR_F1F2_Stability_2.do"; do
    sub=${pair%%:*}; do=${pair#*:}; S="$W/stata/$cell/$sub"
    mkdir -p "$S" && cp "$W/$run/STATA/$do" "$S/"
    (cd "$S" && printf 'do "%s"\n' "$do" | "$STATA" -q > stata_console.txt)
  done
done

log "6. comparison with the Python results"
(cd "$W/py_work" && "$PY" -I "$ROOT/original/check_data.py" "$ROOT" > check_data.txt && "$PY" -I "$ROOT/original/compare.py" "$ROOT" | tee compare.txt)
log "7. the ledger, the exhibits and the check again, with the new run's results"
"$PY" -I code/ledger.py > work/ledger.log && "$PY" -I code/exhibits.py > work/exhibits.log && "$PY" -I code/verify.py
