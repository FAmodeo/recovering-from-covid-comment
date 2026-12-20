"""Recompute every entry of the ledger from the package's outputs.

Run from the package root:  python3.13 -I code/ledger.py   ->  output/ledger_reproduced.json
output/ledger.json is the reference and is never modified. For each entry, the value (or the printed strings, or the pass
statement) is read again from the results file and path that the entry's source names, as the code has just written them.
Published values, read in Stock and Watson's paper, keep the reference value; code/verify.py checks them on the cited page.
Entries marked from_original_code come from the run of Stock and Watson's own MATLAB code (output/results/original_code_match.json,
shipped with the package and rewritten by original/run_original.sh): the number-of-factors statistics the comment prints, which
are those of their routine.
The exhibits (code/exhibits.py) are built from output/ledger_reproduced.json.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REF = json.loads((ROOT / "output/ledger.json").read_text())
cache = {}


def get(f, path):
    if f not in cache:
        cache[f] = json.loads((ROOT / f).read_text())
    d = cache[f]
    for k in path:
        d = d[k]
    return d


out, n = [], {}
for e in REF["entries"]:
    q, s = dict(e), e["source"]
    if s["file"] is None:
        q["reproduced"] = "not recomputed: " + s["note"]
    elif s["file"].endswith(".pdf"):
        q["reproduced"] = "published value: checked on the cited page of the paper by code/verify.py"
    else:
        try:
            x = get(s["file"], s["path"])
        except (KeyError, FileNotFoundError):   # an optional input or run that is missing
            assert s["file"].endswith(("facts.json", "original_code_match.json")), e["id"]
            q["reproduced"] = ("not recomputed: needs output/results/original_code_match.json (original/run_original.sh)" if e.get("from_original_code")
                               else "not recomputed: the optional input data/msw2021/ was not provided")
        else:
            field = s["path"][-1] if s["file"].endswith("facts.json") else "value"
            q[field] = x
            q["reproduced"] = "recomputed"
    n[q["reproduced"].split(":")[0]] = n.get(q["reproduced"].split(":")[0], 0) + 1
    out.append(q)
meta = dict(REF["meta"], reproduced_from="output/ledger.json, with every recomputed field read again from the results files the code wrote", counts=n)
(ROOT / "output/ledger_reproduced.json").write_text(json.dumps(dict(meta=meta, entries=out), indent=1, ensure_ascii=False) + "\n")
print(f"output/ledger_reproduced.json: {len(out)} entries, {n}")
