"""Scan MATLAB and Stata code for system calls, file deletion and network access before anything is run.

Run by original/run_original.sh:  python3.13 -I original/scan.py <folder> [<folder> ...]   ->  prints every hit, writes nothing
Comments are removed first (MATLAB: from an unquoted %; Stata: lines starting with * and text after //). Exit code 0 when
the only hits are the two known 'erase' lines of STATA/covid_setup_v1_replication.do, a file the check does not run
(it builds Table 1 and Figures 1, 4 and 5, which the dating slip does not affect).
"""
import sys, re
from pathlib import Path

CALL = re.compile(r"(?<![A-Za-z0-9_])(system|unix|dos|shell|delete|rmdir|erase|movefile|copyfile|websave|webread|webwrite|urlread|urlwrite|"
                  r"ftp|sftp|java|javaObject|py|eval|evalin|evalc|feval)(?![A-Za-z0-9_])|^\s*!|net\s+install|ssc\s+install")
KNOWN = {("covid_setup_v1_replication.do", "erase tmp1.dta"), ("covid_setup_v1_replication.do", "erase tmp2.dta")}


def code_part(line, stata):
    if stata:
        return "" if line.lstrip().startswith("*") else line.split("//")[0]
    out, q = [], False
    for i, ch in enumerate(line):
        if ch == "'" and (q or i == 0 or not (line[i - 1].isalnum() or line[i - 1] in ")]}_.'")):
            q = not q
        if ch == "%" and not q:
            break
        out.append(ch)
    return "".join(out)


hits, n = [], 0
for root in map(Path, sys.argv[1:]):
    for f in sorted(list(root.rglob("*.m")) + list(root.rglob("*.do"))):
        n += 1
        for k, line in enumerate(f.read_text(errors="replace").splitlines(), 1):
            if CALL.search(code_part(line, f.suffix == ".do")):
                hits.append((f.relative_to(root.parent), k, line.strip()))
unexpected = [h for h in hits if (h[0].name, h[2]) not in KNOWN]
print(f"scanned {n} files; hits: " + ("; ".join(f"{f}:{k}: {s}" for f, k, s in hits) or "none"))
if unexpected:
    print("unexpected hits, nothing will run:")
    for f, k, s in unexpected:
        print(f"  {f}:{k}: {s}")
sys.exit(1 if unexpected else 0)
