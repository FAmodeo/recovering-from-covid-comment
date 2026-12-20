"""Check a reproduction against the reference: every ledger entry, every exhibit file, every results file.

Run from the package root:
    python3.13 -I code/verify.py            after code/ledger.py and code/exhibits.py  ->  output/reproduction_report.json
    python3.13 -I code/verify.py --inputs   before anything else: the input files against data/inputs.sha256 (required)
                                            and data/inputs_optional.sha256 (reported only)

Ledger. Each entry of output/ledger_reproduced.json is compared with the same entry of output/ledger.json (the reference):
  - counts and other integers exactly; strings (dates, labels, printed forms) and pass statements exactly;
  - other numbers within 1e-9 relative (1e-9 absolute below 1);
  - entries read from the published figures' vector paths (marked pdf_reading in the reference) within 1e-5 absolute or
    relative, because the reference values were measured on a re-saved copy of the paper whose path coordinates differ
    from the Brookings file in the last digits of single precision (largest effect 1.1e-6 in the units of Figure 3);
  - published values: at least one printed form of the number appears on the cited page(s) of the paper (pdftotext);
  - one entry, measured by a second and independent reading of the PDF during the work, is listed as not recomputed;
  - entries marked from_original_code are read from output/results/original_code_match.json, the run of Stock and Watson's own
    MATLAB code: the shipped reference run, or the user's own after original/run_original.sh.
Exhibits and results. SHA-256 of output/tables/*.tex, output/figures/*.pdf and output/results/*.json against
output/CHECKSUMS.sha256, written from the reference run (macOS 27.3, Apple silicon; the versions in requirements.txt and
README.md). Tables are text built from the ledger and must be identical; figure PDFs and results files can differ in bytes on
another platform (fonts, linear-algebra library) while the ledger comparison passes.
Exit code 0 when every ledger entry passes and every table is identical.
"""
import sys, json, re, hashlib, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

if sys.argv[1:] == ["--inputs"]:
    res = {}
    for kind in ("inputs", "inputs_optional"):
        bad, n = [], 0
        for line in (ROOT / f"data/{kind}.sha256").read_text().splitlines():
            h, f = line.split("  ", 1); p = ROOT / "data" / f; n += 1
            if not p.exists(): bad.append(f"missing: data/{f}")
            elif sha(p) != h: bad.append(f"differs: data/{f}")
        res[kind] = (n, bad)
    (n, bad), (no, bado) = res["inputs"], res["inputs_optional"]
    print(f"required inputs: {n - len(bad)} of {n} files as expected; optional (data/msw2021, data/sw2016): {no - len(bado)} of {no}"
          + ("" if not bad else "\n  " + "\n  ".join(bad[:20])))
    sys.exit(1 if bad else 0)

REF = {e["id"]: e for e in json.loads((ROOT / "output/ledger.json").read_text())["entries"]}
REP = {e["id"]: e for e in json.loads((ROOT / "output/ledger_reproduced.json").read_text())["entries"]}
PDF = ROOT / "data/BPEA-SP25_WEB_Stock_Watson.pdf"
pages = {}


def page_text(p):
    if p not in pages:
        t = subprocess.run(["pdftotext", "-f", str(p), "-l", str(p), "-layout", str(PDF), "-"], capture_output=True, text=True, check=True).stdout
        pages[p] = t.replace("−", "-").replace("–", "-").replace("­", "").replace(" ", " ")
    return pages[p]


def on_page(tok, txt):
    if re.fullmatch(r"[A-Za-z]+", tok):
        return re.search(r"\b" + tok + r"\b", txt, re.I) is not None
    return re.search(r"(?<![\d.])" + re.escape(tok) + r"(?!\d)", txt) is not None


def num(x): return isinstance(x, (int, float)) and not isinstance(x, bool)


rows, cnt = [], {}
for i, r in REF.items():
    q = REP.get(i)
    s, how, ok, gap = r["source"], "", False, None
    if q is None:
        how = "missing from ledger_reproduced.json"
    elif s["file"] is None or q.get("reproduced", "").startswith("not recomputed"):
        how, ok = q["reproduced"], None
    elif s["file"].endswith(".pdf"):
        txt = " ".join(page_text(p) for p in s["pdf_pages"])
        hit = [t for t in r["display"] if on_page(t, txt)]
        how, ok = f"published: {hit[0]!r} on PDF p. {', '.join(map(str, s['pdf_pages']))}" if hit else "published: not found on the cited page", bool(hit)
    else:
        field = s["path"][-1] if s["file"].endswith("facts.json") else "value"
        a, b = r.get(field), q.get(field)
        if field == "value" and num(a) and num(b):
            gap = abs(a - b)
            if isinstance(a, int) and isinstance(b, int):
                how, ok = "exact", a == b
            elif r.get("pdf_reading"):
                how, ok = "within 1e-5 (reading of the published figure)", gap <= 1e-5 * max(1.0, abs(a))
            else:
                how, ok = "within 1e-9", gap <= 1e-9 * max(1.0, abs(a))
        else:
            how, ok = "exact", a == b
    key = "pass" if ok else ("not recomputed" if ok is None else "FAIL")
    cnt[key] = cnt.get(key, 0) + 1
    rows.append(dict(id=i, result=key, check=how, gap=gap, reference=r.get("value") if r.get("value") is not None else r.get("display"),
                     reproduced=None if q is None else (q.get("value") if q.get("value") is not None else q.get("display"))))

ref_sums, CK = {}, ROOT / "output/CHECKSUMS.sha256"
for line in (CK.read_text().splitlines() if CK.exists() else []):
    h, f = line.split("  ", 1); ref_sums[f] = h
files = {}
for pat in ("output/tables/*.tex", "output/figures/*.pdf", "output/results/*.json", "output/series/*.csv", "output/exhibits_ids.json"):
    for f in sorted(set(str(p.relative_to(ROOT)) for p in ROOT.glob(pat)) | {f for f in ref_sums if Path(f).match(pat)}):
        p = ROOT / f
        files[f] = "missing" if not p.exists() else ("not in the reference" if f not in ref_sums else ("identical" if sha(p) == ref_sums[f] else "differs"))
group = lambda pre: {k: v for k, v in files.items() if k.startswith(pre)}
summ = {g: {s: sum(1 for v in group(g).values() if v == s) for s in sorted(set(group(g).values()))} for g in ("output/tables", "output/figures", "output/results", "output/series")}

tables_ok = (all(v == "identical" for v in {**group("output/tables"), **group("output/series")}.values()) and len(group("output/tables")) > 0 and len(group("output/series")) > 0) or not ref_sums
if not ref_sums:
    print("output/CHECKSUMS.sha256 not found: files not compared")
ledger_ok = cnt.get("FAIL", 0) == 0
report = dict(ledger=dict(n=len(REF), counts=cnt, entries=rows), files=files, summary=summ,
              verdict="PASS" if ledger_ok and tables_ok else "FAIL")
(ROOT / "output/reproduction_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n")

pdf_moves = [x for x in rows if REF[x["id"]].get("pdf_reading") and x["gap"]]
print(f"ledger: {len(REF)} entries: {cnt}")
print(f"  from the run of their MATLAB code (output/results/original_code_match.json): {sum(1 for r in REF.values() if r.get('from_original_code'))}")
if pdf_moves:
    print(f"  readings of the published figures that moved (within 1e-5): {len(pdf_moves)}, largest {max(x['gap'] for x in pdf_moves):.2e}")
for x in rows:
    if x["result"] == "FAIL": print(f"  FAIL {x['id']}: reference {x['reference']!r}, reproduced {x['reproduced']!r} ({x['check']})")
for g, s in summ.items(): print(f"{g}: {s}")
for f, v in files.items():
    if v != "identical" and not f.startswith("output/results"): print(f"  {v}: {f}")
print("verdict:", report["verdict"])
sys.exit(0 if report["verdict"] == "PASS" else 1)
