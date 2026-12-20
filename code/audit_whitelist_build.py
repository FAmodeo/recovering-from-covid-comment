"""Build code/audit_whitelist.json: the numbers in the LaTeX sources that are labels and settings. Results never enter it.

Run from the package root:
    python3.13 -I code/audit_whitelist_build.py paper.tex [online_appendix.tex tables/*.tex ...]
A token enters the whitelist only when its neighbourhood matches one of the rules below (exhibit, section and column
labels; code line numbers; the 45-degree line; significance levels; the 5 percent unemployment threshold of SW's
statement; the arithmetic of the toy example; the tolerance of the figure comparison; statements SW make in words that a table prints as numerals; horizon and
lag labels; the month and day of a quoted date). Each entry stores the context string that code/audit_numbers.py computes for the token and its position
(file:line:column of the cleaned line), so an entry whitelists one occurrence. Rebuild after any edit of the text.
No result is whitelisted: review the printed list.
"""
import sys, re, json, importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("audit_numbers", ROOT / "code/audit_numbers.py")
am = importlib.util.module_from_spec(spec); spec.loader.exec_module(am)

SEQ = r"(?:\d+[A-Z]?(?:\s?--\s?|,[~\s]| and[~\s]))*"
PCT = r"(?:\s+percent|\\%)"   # "5 percent" or "5\%": the text prints the sign from the revision of 19 Dec 2026 on
RULES = [  # (reason, test(before, after, num, raw))
    ("exhibit or section label", lambda b, a, n, r: re.search(r"(?:Figures?|Tables?|Panels?|Appendix|Sections?|[Ee]quations?)[~\s]+" + SEQ + r"$", b)),
    ("code line number", lambda b, a, n, r: n.isdigit() and (re.search(r"\blines?[~\s]+" + SEQ + r"$", b) or re.search(r"\.m\}?:$", b))),
    ("column label", lambda b, a, n, r: n in "1234" and len(n) == 1 and b.endswith("(") and a.startswith(")") and (re.search(r"(?:Columns?[~\s]+|and\s|^\s*)\($", b)
        or (re.search(r"&\s\($", b) and re.fullmatch(r"(?:\s*&\s*(?:\(\d\))?)+\s*\\\\", r.strip())))),   # in a table, header rows only
    ("45-degree line", lambda b, a, n, r: n == "45" and a.startswith("-degree")),
    ("significance level", lambda b, a, n, r: re.match(r"(?:\\%)?(?:\s+and\s+\d+)?" + PCT + r" levels", a) or (re.search(r"\d+(?:\\%)?\s+and\s+$", b) and re.match(PCT + r" levels", a))
        or (re.search(r"by chance at $", b) and re.match(PCT, a)) or re.search(r"[Rr]ejections at (?:\d+(?:\\%)?(?:; | and ))?$", b)),
    ("unemployment threshold in SW's statement (p. 337)", lambda b, a, n, r: n == "5" and re.match(PCT, a) and re.search(r"(?:unemployment to|Months gained,) $", b)),
    ("toy example arithmetic", lambda b, a, n, r: ("Consider four series that share one factor" in r and n in ("0.5", "2.5", "1.5"))
        or ("Consider six series that share one factor" in r and n in ("0.5", "3.5", "2.5", "1.5"))),
    ("tolerance of the comparison with the published figures (one percent of the axis range)", lambda b, a, n, r: n == "1" and re.match(r"\\% of the axis range", a)),
    ("SW's statement in words, printed as numerals (p. 318: two and three factors; p. 332: slope less than one)",
        lambda b, a, n, r: re.search(r"criterion\s*&(?:\s*&)?\s*(?:2 or )?$", b) or b.endswith("$<$")),   # with or without a source column
    ("horizon, lag or shift label", lambda b, a, n, r: (n in ("12", "24") and re.match(r"\s+(?:and\s+24\s+)?months", a) and re.search(r"(?:after|over|through \$F\$,|through the conventional factors,|12 and) $", b))
        or (n == "2" and re.search(r"VAR\($", b) and a.startswith(")")) or (n == "240" and b.endswith("+") and re.match(r"\s+months", a))),
    ("month or day of a date quoted from a workbook's README", lambda b, a, n, r: re.search(r"(?:19|20)\d\d-(?:\d\d-)?$", b)),
]


def audit_tokens(path):
    """The tokens code/audit_numbers.py audits, with the cleaned text on both sides of each number."""
    text = path.read_text().splitlines()
    has_doc = any(r"\begin{document}" in l for l in text)
    in_doc = False
    for i, raw in enumerate(text, 1):
        if has_doc and not in_doc:
            in_doc = r"\begin{document}" in raw
            continue
        line = am.PAGEREF.sub(" ", am.clean(raw))
        for m in am.NUM.finditer(line):
            num = m.group("num").replace("{,}", "").replace(",", "")
            before6 = line[max(0, m.start() - 6):m.start()]
            after3 = line[m.end():m.end() + 3]
            if am.PAGE.search(before6) or (re.fullmatch(r"(19|20)\d\d", num) and not m.group("pct")):
                continue
            if re.match(r"[mMqQ:]", after3) and re.fullmatch(r"(19|20)\d\d", num):
                continue
            ctx = raw.strip()[max(0, m.start() - 50):m.end() + 50]
            yield dict(file=path.name, line=i, col=m.start(), num=num, context=ctx, before=line[:m.start("num")], after=line[m.end("num"):], raw=raw)


def main():
    out = []
    for f in map(Path, sys.argv[1:]):
        for t in audit_tokens(f):
            for reason, test in RULES:
                if test(t["before"], t["after"], t["num"], t["raw"]):
                    out.append(dict(text=t["num"], context=t["context"], reason=reason, where=f"{t['file']}:{t['line']}:{t['col']}"))
                    break
    (ROOT / "code/audit_whitelist.json").write_text(json.dumps(dict(tokens=out), indent=1, ensure_ascii=False) + "\n")
    by = {}
    for w in out:
        by.setdefault(w["reason"], []).append(w)
    for reason, ws in by.items():
        print(f"== {reason}: {len(ws)}")
        for w in ws:
            print(f"   {w['where']:32s} {w['text']:>5s}  ...{w['context'][25:80]}...")
    print(f"{len(out)} whitelist entries written")


if __name__ == "__main__":
    main()
