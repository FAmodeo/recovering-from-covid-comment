"""Match every number printed in the paper's LaTeX to the ledger (output/ledger.json).

Run from the package root:
    python3.13 -I code/audit_numbers.py paper.tex [online_appendix.tex tables/*.tex ...]
with the LaTeX sources of the comment as arguments. Writes work/audit_report.json and prints unmatched numbers with
file:line and context.
Exit code 0 when every audited number matches a ledger entry (or the whitelist), 1 otherwise.

Ledger format (output/ledger.json):
  {"meta": {...}, "entries": [{"id": str, "description": str, "value": float|int|null,
    "display": [str, ...], "kind": "published|as_coded|corrected|variant|fact|diagnostic|theory",
    "exhibit": str, "sw_page": int|null, "source": {"file": str, "key": str},
    "status": "three_checks|two_checks|one_check|published_value"}]}
Whitelist (optional, code/audit_whitelist.json): {"tokens": [{"text": "6", "context": "VAR(6)", "reason": "..."}]}; an entry
with "where": "file.tex:line:column" (column in the cleaned line) whitelists that one occurrence only. The whitelist holds
labels and settings, never results; code/audit_whitelist_build.py writes it from rules and prints it for review.
Skipped without audit: years 1900-2099 standing alone, journal page references (p.~N, pp.~N--M, and lists of
three-digit pages such as pp.~314, 318 or pp.~299, 330--332), dates such as
2020m4, 2020Q2 or 2020:Q3, LaTeX dimensions, and numbers glued to letters (G.17, Q2, WP33857).
"""
import sys, re, json
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

ROOT = Path(__file__).resolve().parents[1]
FILES = [Path(f) for f in sys.argv[1:]]

DROP_CMDS = r"cite|citet|citep|citealp|textcite|parencite|autocite|ref|eqref|autoref|label|input|include|url|vspace|hspace|addbibresource|captionsetup|definecolor|usepackage|cline|rule|raisebox|addlinespace|color|bibliography|nocite|enlargethispage|setcounter|addtocounter"
DIM = r"(?:(?:pt|mm|cm|in|em|ex|bp)(?![A-Za-z])|\s*\\(?:textwidth|linewidth|textheight|columnwidth|baselineskip))"


def clean(line):
    """Remove comments and non-prose arguments, keeping line count intact."""
    line = re.sub(r"(?<!\\)%.*", "", line)
    line = re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", " ", line)
    line = re.sub(r"\\(?:%s)\*?(\[[^\]]*\])*(\{[^}]*\})?" % DROP_CMDS, " ", line)
    line = re.sub(r"\\setlength\{[^}]*\}\{[^}]*\}", " ", line)
    line = re.sub(r"\\cmidrule(\([^)]*\))?\{[^}]*\}", " ", line)
    line = re.sub(r"\\multicolumn\{[^}]*\}\{[^}]*\}", " ", line)
    line = re.sub(r"\\(?:textcolor|href)\{[^}]*\}", " ", line)
    line = re.sub(r"\\begin\{[^}]*\}(\[[^\]]*\])?(\{[^}]*\})?", " ", line)
    line = re.sub(r"\\end\{[^}]*\}", " ", line)
    line = re.sub(r"\\\\\[[^\]]*\]", " ", line)
    line = re.sub(r"-?\d*\.?\d+" + DIM, " ", line)
    return line


NUM = re.compile(r"(?<![\w.\\])(?P<sign>(?:\$-\$|\$-|−|-|\\text\{--\}|--)\s?\$?)?(?P<num>\d{1,3}(?:(?:,|\{,\})\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?)(?P<pct>\s?\\?%)?(?![\w])")
PAGE = re.compile(r"(?:pp?\.\s?~?|pages?\s|p\.~)$")
RANGE3 = r"\d{3}(?:\s?(?:--|–|-)\s?\d{3})?"
PAGEREF = re.compile(r"\b(?:pp?\.|pages?)\s?~?\s?\d+(?:\s?(?:--|–|-)\s?\d+)?(?:,\s?~?" + RANGE3 + r")*")   # page lists: pp.~314, 318


def tokens(path):
    out, in_doc = [], False
    text = path.read_text().splitlines()
    has_doc = any(r"\begin{document}" in l for l in text)
    for i, raw in enumerate(text, 1):
        if has_doc and not in_doc:
            in_doc = r"\begin{document}" in raw
            continue
        line, npg = PAGEREF.subn(" ", clean(raw))
        out.extend(dict(cat="page") for _ in range(npg))
        for m in NUM.finditer(line):
            num = m.group("num").replace("{,}", "").replace(",", "")
            before = line[max(0, m.start() - 6):m.start()]
            after = line[m.end():m.end() + 3]
            cat = "audit"
            if PAGE.search(before):
                cat = "page"
            elif re.fullmatch(r"(19|20)\d\d", num) and not m.group("pct"):
                cat = "year"
            elif re.match(r"(?:--|–)\d", line[m.end():m.end() + 3]) and PAGE.search(before):
                cat = "page"
            if re.match(r"[mMqQ:]", after) and re.fullmatch(r"(19|20)\d\d", num):
                cat = "date"
            out.append(dict(file=str(path), line=i, col=m.start(), text=m.group(0).strip(), num=num, signed=bool(m.group("sign")),
                            pct=bool(m.group("pct")), cat=cat,
                            context=raw.strip()[max(0, m.start() - 50):m.end() + 50]))
    return out


def q(x, d):
    return Decimal(str(abs(x))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)


def matches(tok, entries):
    hits = []
    d = len(tok["num"].split(".")[1]) if "." in tok["num"] else 0
    tv = Decimal(tok["num"])
    for e in entries:
        disp = e.get("display") or []
        disp = [disp] if isinstance(disp, str) else disp
        if tok["text"] in disp or tok["num"] in [s.replace(",", "").lstrip("-−") for s in disp]:
            hits.append(e["id"]); continue
        v = e.get("value")
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            continue
        cands = [v] + ([v * 100] if tok["pct"] else [])
        for c in cands:
            if d == 0:      # integers match only integer-valued entries exactly
                if float(c).is_integer() and abs(int(c)) == int(tv):
                    hits.append(e["id"]); break
            elif q(c, d) == tv:
                hits.append(e["id"]); break
    return hits


def main():
    ledger = json.loads((ROOT / "output/ledger.json").read_text())
    entries = ledger["entries"] if isinstance(ledger, dict) else ledger
    wl_path = ROOT / "code/audit_whitelist.json"
    wl = json.loads(wl_path.read_text())["tokens"] if wl_path.exists() else []
    report = dict(files=[str(f) for f in FILES], matched=[], whitelisted=[], unmatched=[], skipped={})
    for f in FILES:
        for t in tokens(f):
            if t["cat"] != "audit":
                report["skipped"][t["cat"]] = report["skipped"].get(t["cat"], 0) + 1
                continue
            here = f"{Path(t['file']).name}:{t['line']}:{t['col']}"
            if any(w["text"] == t["num"] and w.get("context", "") in t["context"] and w.get("where", here) == here for w in wl):
                report["whitelisted"].append(t); continue
            hits = matches(t, entries)
            (report["matched"] if hits else report["unmatched"]).append({**t, "ledger_ids": hits[:8], "n_hits": len(hits)})
    out = ROOT / "work/audit_report.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(report, indent=1, ensure_ascii=False))
    print(f"audited {len(report['matched']) + len(report['unmatched'])} numbers: {len(report['matched'])} matched, "
          f"{len(report['unmatched'])} unmatched, {len(report['whitelisted'])} whitelisted; skipped {report['skipped']}")
    for t in report["unmatched"]:
        print(f"UNMATCHED {Path(t['file']).name}:{t['line']}  {t['text']!r}  ...{t['context']}...")
    amb = [t for t in report["matched"] if t["n_hits"] > 3]
    if amb:
        print(f"{len(amb)} matches are ambiguous (more than 3 ledger entries); check them in context.")
    sys.exit(1 if report["unmatched"] else 0)


if __name__ == "__main__":
    main()
