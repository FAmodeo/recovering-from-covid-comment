"""Every table and figure of the comment and of its online appendix, built from output/ledger_reproduced.json (numbers, as
recomputed by code/ledger.py) and the plot-ready arrays of output/results/*.json. No model is re-estimated and no number is
typed by hand.

Run from the package root:  python3.13 -I code/exhibits.py   ->  output/tables/*.tex, output/figures/*.pdf, and the ledger
ids each exhibit prints, with their status, in output/exhibits_ids.json.

Evidence rule: main exhibits print ledger numbers with status three_checks or published_value only;
appendix exhibits print two-check numbers inside \\pend{} and one-check numbers only in blocks whose heading or notes
say so. Numbers are rounded half up from the ledger value (the rule of code/audit_numbers.py), or taken
from the ledger's display field where the entry has no value. The driver reads the G.17 workbooks of the replication
package as data (openpyxl) for one identity check of Figure I; no package code is run.
"""
import sys, json, re
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt                              # noqa: E402
from matplotlib.lines import Line2D                          # noqa: E402
from matplotlib.patches import Patch                         # noqa: E402
from matplotlib.backends.backend_pdf import PdfFile          # noqa: E402
import hashlib, string                                       # noqa: E402


def _subset_prefix(charset):
    """Font-subset tag from a fingerprint of the glyph set; matplotlib's own uses hash(), which -I leaves unseeded."""
    h = int(hashlib.sha256("|".join(sorted(map(str, charset))).encode()).hexdigest(), 16)
    return "".join(string.ascii_uppercase[(h >> (5 * i)) % 26] for i in range(6)) + "+"


PdfFile._get_subset_prefix = staticmethod(_subset_prefix)    # identical PDFs run after run

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
TAB, FIG = OUT / "tables", OUT / "figures"
TAB.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)

LED = {e["id"]: e for e in json.loads((ROOT / "output/ledger_reproduced.json").read_text())["entries"]}
TAG = {"three_checks": "L3", "two_checks": "L2", "one_check": "L1", "published_value": "LP"}
RES = {k: json.loads((ROOT / f"output/results/{k}.json").read_text()) for k in ("core", "sw_figures", "mechanism")}
CORE, FIGS, PB = (RES[k] for k in ("core", "sw_figures", "mechanism"))
MAIN, APPX, SC = {"L3", "LP"}, {"L3", "LP", "L2"}, {"L3", "LP", "L2", "L1"}
USED = {}
HEAD = "% Built by code/exhibits.py from output/ledger_reproduced.json; every edit goes through the driver.\n"
PD = "Published dating"                                      # the data as the package's readers place them (formerly "as read")


# =============================================================== numbers from the ledger
def fmt(x, nd):
    q = Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)
    s = f"{abs(q) if q == 0 else q:f}"
    return "$-$" + s[1:] if s.startswith("-") else s


def N(i, nd, ex, allow, absval=False, disp=None):
    """Ledger entry i rounded to nd decimals; two-check numbers come wrapped in \\pend{}."""
    e = LED[i]
    st = TAG[e["status"]]
    if st not in allow:
        raise SystemExit(f"{ex}: {i} has status {st}, outside {sorted(allow)}")
    USED.setdefault(ex, [])
    if i not in USED[ex]:
        USED[ex].append(i)
    if disp is not None:
        s = e["display"][disp]
        s = "$-$" + s[1:] if s.startswith("-") else s
    else:
        v = e["value"]
        s = fmt(abs(v) if absval else v, nd)
    return rf"\pend{{{s}}}" if st == "L2" else s


def page(i):
    p = LED[i]["sw_page"]
    assert isinstance(p, int), i
    return p


def close(a, b, tol, what):
    if not abs(float(a) - float(b)) <= tol:
        raise SystemExit(f"assertion failed: {what}: {a} vs {b}")


def get(d, path):
    for k in path.split("/"):
        d = d[k]
    return d


def row(*cells):
    return " & ".join(cells) + r" \\"


def panel_head(text, ncol, first=False):
    return ("" if first else r"\addlinespace[3pt]" + "\n") + rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\textit{{{text}}}}} \\"


def mc(n, s, align="c"):
    return rf"\multicolumn{{{n}}}{{{align}}}{{{s}}}"


def R(s):
    """Plain in the package (the paper's own copy of this script marks revised entries for review)."""
    return s


SHOW_CUTS = False  # the package prints the accepted version: rows cut in the draft are absent


def D(s):
    """Gray and struck: text cut since my last read of the draft; it goes once I accept the red."""
    return rf"\deleted{{{s}}}"


def CUT(s):
    """A row or panel head cut since my last read: gray and struck in the draft (\\cutrow), absent once I accept the red."""
    return rf"\cutrow{{{s}}}"


def write_tab(name, lines):
    (TAB / name).write_text(HEAD + "\n".join(lines) + "\n")


DASH = "--"


# =============================================================== Table I: the main results, published and corrected
STACK3, STACK2 = r"\shortstack{Three\\factors}", r"\shortstack{Two\\factors}"   # heads of the two corrected columns, Tables I and II


def table_I():
    """Nine results of their paper in the order of the text: what changes (A), then what holds (B). Columns: the page, the
    published value, and the corrected values with three and with two factors in separate columns; an entry centred across
    both does not depend on the number of factors. A thin rule and a little space set the two panels apart. Table C.III of
    the appendix carries these rows with the rebuild under the published dating, and the rows the earlier Table I also had
    (the third factor's R2, the Figure 15C slope, the unemployment decline)."""
    ex = "Table I"
    n = lambda i, nd, **k: N(i, nd, ex, MAIN, **k)
    pp = lambda i: rf"p.~{page(i)}"
    both = lambda base, nd: [n(f"{base}.corrected_3F", nd), n(f"{base}.corrected_2F", nd)]
    src = dict(nf="nf.published_trace_r2_k1", cf="cfx.published_pce_5p3", gd="t2A.Qpcegoods.published", sw="sw.published_13p5",
               mf="t3.IPMANSICS.2019Q4.published", md="f3.published_covid_q50", mo="cfx.published_months_2", an="and.published_rej5")
    assert [page(i) for i in src.values()] == [318, 338, 322, 323, 333, 307, 337, 330]
    C = r"@{\extracolsep{\fill}}lcccc@{}"
    head = lambda t: rf"\multicolumn{{5}}{{@{{}}l}}{{\textit{{{t}}}}} \\" + "\n" + r"\addlinespace[2pt]"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule",
         row("", "", "", mc(2, "Correctly dated")), r"\cmidrule(l){4-5}",
         row("", "Source", "Published", STACK3, STACK2), r"\midrule",
         head("A. Results that change")]
    L.append(row("Factors chosen by the Bai--Ng criterion", pp(src["nf"]), "2 or 3", mc(2, n("nf.argmin.corrected", 0))))
    L.append(row(r"Stimulus effect on consumption, Dec.\ 2022 (\%)", pp(src["cf"]), n(src["cf"], 1), *both("cfx.pce_gap_2022m12", 1)))
    L.append(row("Loading of goods consumption on the COVID factor", pp(src["gd"]), n(src["gd"], 1), *both("t2A.Qpcegoods", 1)))
    L.append(row("Services weight in the goods--services spread", pp(src["sw"]), n(src["sw"], 1), *both("sw.weight_growth", 1)))
    mf = lambda c: n(f"t3.IPMANSICS.2019Q4.{c}", 2) + "; " + n(f"t3.IPMANSICS.2024Q3.{c}", 2)
    L.append(row(r"Manufacturing growth, 2019:Q4; 2024:Q3 (\% a year)", pp(src["mf"]), mf("published"), mc(2, mf("corrected"))))
    L += [r"\addlinespace[2pt]", r"\cmidrule{1-5}", r"\addlinespace[2pt]", head("B. Conclusions that hold")]
    L.append(row("COVID factor, correlation across the two datings", DASH, DASH,
                 n("cfac.corr_C_monthly.3F", 4), n("cfac.corr_C_monthly.2F_vs_asread2F", 4)))
    L.append(row(r"Median of the 128 series at the COVID low (SD)", pp(src["md"]), n(src["md"], 1), mc(2, n("f3.apr2020_q50.corrected", 1))))
    L.append(row(r"Months gained, 5\% unemployment", pp(src["mo"]), n(src["mo"], 0), *both("cfx.months_sooner", 0)))
    L.append(row(r"Stability rejections at 5\%; 10\%", pp(src["an"]), n("and.published_rej5", 0) + "; " + n("and.published_rej10", 0),
                 n("and.rej5.corrected_3F", 0) + "; " + n("and.rej10.corrected_3F", 0), "n.a."))
    assert LED["fact.n_monthly_series"]["value"] == 128; USED[ex].append("fact.n_monthly_series")
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tab1_claims.tex", L)


# =============================================================== Table C.III: the full list of published and corrected results
def table_C3():
    ex = "Table C.III"
    n = lambda i, nd, **k: N(i, nd, ex, MAIN, **k)
    C = r"@{}>{\raggedright\arraybackslash}p{5.9cm}*{4}{>{\centering\arraybackslash}p{1.5cm}}@{}"
    L = [rf"\begin{{tabular}}{{{C}}}", r"\toprule",
         row("", "(1)", "(2)", "(3)", "(4)"),
         row("", "Published", R("Rebuild"), mc(2, "Correctly dated")), r"\cmidrule(l){4-5}",     # notes: column (2) is the rebuild under the published dating
         row("", "", "", "Three factors", "Two factors"), r"\midrule"]
    L.append(panel_head(R(rf"A. COVID factor and the collapse of April 2020 (p.~{page('f3.published_covid_q50')})"), 5, first=True))
    L.append(row(R("Correlation across datings, monthly"), DASH, DASH,
                 n("cfac.corr_C_monthly.3F", 4), R(n("cfac.corr_C_monthly.2F_vs_asread2F", 4))))
    L.append(row(R("Correlation with published, quarterly"), DASH, DASH, n("cfac.corr_C_quarterly.3F", 4), n("cfac.corr_C_quarterly.2F_vs_published", 5)))
    L.append(row(R("Median of the 128 series, COVID low"), R(n("f3.published_covid_q50", 1)), R(n("f3.apr2020_q50.as_read", 1)),
                 mc(2, R(n("f3.apr2020_q50.corrected", 1)))))
    assert LED["fact.n_monthly_series"]["value"] == 128; USED[ex].append("fact.n_monthly_series")
    p = page("nf.published_trace_r2_k1")
    L.append(panel_head(rf"B. Conventional factors (pp.~{p}, {page('and.published_rej5')}--{page('sd.shock1.1985m1-2020m2.published')})", 5))
    L.append(row(r"Number selected, Bai--Ng criterion", "2 or 3", n("nf.argmin.as_read", 0), mc(2, n("nf.argmin.corrected", 0))))
    L.append(row("Criterion, second lowest minus lowest", DASH, n("nf.gap_k3_minus_k2.as_read", 4), mc(2, n("nf.gap_k2_minus_k1.corrected", 4))))
    L.append(row(r"Average $R^2$, one; three factors",
                 n("nf.published_trace_r2_k1", 2) + "; " + n("nf.published_trace_r2_k3", 2),
                 n("nf.trace_r2_k1.as_read", 2) + "; " + n("nf.trace_r2_k3.as_read", 2),
                 mc(2, n("nf.trace_r2_k1.corrected", 2) + "; " + n("nf.trace_r2_k3.corrected", 2))))
    L.append(row(r"$R^2$ of the third factor on the 19 series", DASH, n("tf.r2_F3_on19.as_read", 3), n("tf.r2_F3_on19.corrected", 3), "n.a."))
    for s_, lab in (("shock1", "First"), ("shock2", "Second")):
        for smp, slab in (("1985m1-2020m2", "before COVID"), ("2020m3-2024m9", "COVID sample"), ("2021m7-2024m9", "after June 2021")):
            L.append(row(rf"SD, {lab.lower()} shock, {slab}", n(f"sd.{s_}.{smp}.published", 2), n(f"sd.{s_}.{smp}.as_read", 2),
                         n(f"sd.{s_}.{smp}.corrected_3F", 2), n(f"sd.{s_}.{smp}.corrected_2F", 2)))
    L.append(row(r"Stability rejections at 5\%; 10\%",
                 n("and.published_rej5", 0) + "; " + n("and.published_rej10", 0),
                 n("and.rej5.as_read", 0) + "; " + n("and.rej10.as_read", 0),
                 n("and.rej5.corrected_3F", 0) + "; " + n("and.rej10.corrected_3F", 0), "n.a.$^{" + R("a") + "}$" + (r"\deleted{$^{b}$}" if SHOW_CUTS else "")))
    L.append(panel_head(rf"C. Stimulus counterfactual (their Figure 16; pp.~{page('cfx.published_ur_cf_0p37')}--{page('cfx.published_pce_5p3')})", 5))
    cf = lambda base, nd: [n(f"{base}.as_read", nd), n(f"{base}.corrected_3F", nd), n(f"{base}.corrected_2F", nd)]
    L.append(row("Effect on consumption, December 2022", n("cfx.published_pce_5p3", 1), *cf("cfx.pce_gap_2022m12", 2)))
    L.append(row("Effect on consumption, December 2021", DASH, *cf("cfx.pce_gap_2021m12", 2)))
    L.append(row("Effect on goods, December 2022", DASH, *cf("cfx.goods_gap_2022m12", 2)))
    L.append(row("Effect on services, December 2022", DASH, *cf("cfx.services_gap_2022m12", 2)))
    L.append(row("Counterfactual decline of unemployment", n("cfx.published_ur_cf_0p37", 2), *cf("cfx.ur_decline_cf", 2)))
    L.append(row(r"Months gained, 5\% unemployment", n("cfx.published_months_2", 0), *cf("cfx.months_sooner", 0)))
    L.append(row("Unemployment gap, December 2022", DASH, *cf("cfx.ur_gap_2022m12", 2)))
    L.append(panel_head(rf"D. Goods--services spread (p.~{page('sw.published_13p5')}; Gertler, pp.~{page('sw.published_gertler_3p8')}--352)", 5))
    L.append(row(r"Weight on services growth", n("sw.published_13p5", 1),
                 n("sw.weight_growth.as_read", 1), n("sw.weight_growth.corrected_3F", 1), n("sw.weight_growth.corrected_2F", 1)))
    L.append(row(r"Ratio of services to goods loadings",
                 n("sw.published_gertler_3p8", 1), n("sw.ratio_sd.as_read", 1, absval=True),
                 n("sw.ratio_sd.corrected_3F", 1, absval=True), n("sw.ratio_sd.corrected_2F", 1, absval=True)))
    L.append(panel_head(rf"E. Industrial production, growth in 2019:Q4; 2024:Q3 (their Table 3, p.~{page('t3.INDPRO.2019Q4.published')})", 5))
    for k, lab in (("IPMANSICS", "Manufacturing"), ("IPCONGD", "Consumer goods"), ("IPMAT", "Materials"), ("INDPRO", "Total industrial production")):
        two = lambda c: n(f"t3.{k}.2019Q4.{c}", 2) + "; " + n(f"t3.{k}.2024Q3.{c}", 2)
        if k == "IPMANSICS":                                          # Table I of the comment shows this row
            L.append(row(lab, two("published"), two("as_read"), mc(2, two("corrected"))))
        elif SHOW_CUTS:                                               # the other three repeat Table C.I
            L.append(CUT(row(D(lab), D(two("published")), D(two("as_read")), mc(2, D(two("corrected"))))))
    L.append(row(rf"Slope, their Figure 15C (p.~{page('t15.fig15C_slope.as_read')})",
                 "$<$1", n("t15.fig15C_slope.as_read", 2), mc(2, n("t15.fig15C_slope.corrected", 2))))
    L += [r"\bottomrule", r"\end{tabular}"]
    write_tab("tabC3_full.tex", L)


# =============================================================== Table II: loadings on the COVID factor
T2A = [("Qpceall", "Total", 0), ("Qpcegoods", "Goods", 1), ("Qpcegdsdur", "Durable goods", 2),
       ("Qpcegdsdurmotorveh", "Motor vehicles and parts", 3), ("Qpcegdsdurfurn", "Furnishings and durable household equipment", 3),
       ("Qpcegdsdurrecgoods", "Recreational goods and vehicles", 3), ("Qpcegdsdurother", "Other durable goods", 3),
       ("Qpcegdsnd", "Nondurable goods", 2), ("Qpcegdsndfood", "Food and beverages (home consumption)", 3),
       ("Qpcegdsndclothes", "Clothing and footwear", 3), ("Qpcegdsndenergy", "Gasoline and other energy goods", 3),
       ("Qpcegdsndother", "Other nondurable goods", 3), ("Qpceservices", "Services", 1), ("Qpceserhealth", "Health care", 2),
       ("Qpcesertrans", "Transportation services", 2), ("Qpceserrec", "Recreation services", 2),
       ("Qpceserfoodacc", "Food services and accommodations", 2), ("Qpceserfin", "Financial services and insurance", 2),
       ("Qpceserhousxenergy", "Housing and utilities (excl. energy)", 2), ("Qpceserhousenergy", "Housing and utilities (energy)", 2),
       ("Qpceserother", "Other services", 2), ("Qpcenpish", "Final consumption expenditures of nonprofits (NPISHs)", 1)]
T2B = [("GDP", "GDP"), ("Employment", "Employment"), ("Labor_productivity", "Labor productivity"),
       ("Unemployment_rate", "Unemployment rate"), ("LFPR", "Labor force participation rate")]


def table_II():
    """All 27 loadings of their Table 2. Labels on one line; the aggregates set apart by a small space; entries right-aligned
    inside centred columns so that the decimal points line up; three and two factors in separate columns, without parentheses."""
    ex = "Table II"
    n = lambda i: N(i, 1, ex, MAIN)
    box = lambda x, w="2.6em": rf"\makebox[{w}][r]{{{x}}}"
    par = box                                                          # the two-factor column (accepted under #44)
    assert [k for k, _, _ in T2A] == get(CORE, "A5_model_m/values/table2A_rows")
    C = r"@{\extracolsep{\fill}}lccc@{}"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule",
         row("", "Published", mc(2, "Correctly dated")), r"\cmidrule{3-4}",
         row("", rf"(p.~{page('t2A.Qpceall.published')})", STACK3, STACK2), r"\midrule",
         panel_head("A. Monthly model: personal consumption expenditures (PCE) and components", 4, first=True)]
    for k, lab, lev in T2A:
        if k in ("Qpcegoods", "Qpceservices", "Qpcenpish"):
            L.append(r"\addlinespace[2.5pt]")
        L.append(row(rf"\hspace*{{{lev}em}}{lab}", box(n(f"t2A.{k}.published")), box(n(f"t2A.{k}.corrected_3F")), par(n(f"t2A.{k}.corrected_2F"))))
    L.append(panel_head("B. Quarterly model: output, employment, and productivity", 4))
    for k, lab in T2B:
        L.append(row(lab, box(n(f"t2B.{k}.published")), box(n(f"t2B.{k}.corrected_3F")), par(n(f"t2B.{k}.corrected_2F"))))
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tab2_loadings.tex", L)


# =============================================================== figures: house style
BLUE, RED, DRED, NAVY, GREY = "#3498DB", "#E74C3C", "#8B1A10", "#2C3E50", "#9E9E9E"
DASHED = (0, (4.0, 1.6))
ST = {"as_read": dict(color=BLUE, lw=1.15, ls="-"), "corrected_3F": dict(color=RED, lw=1.15, ls="-"),
      "corrected_2F": dict(color=DRED, lw=1.15, ls=DASHED), "corrected": dict(color=RED, lw=1.15, ls="-"),
      "data": dict(color=NAVY, lw=0.9, ls="-")}
LAB = {"as_read": PD, "corrected_3F": "Correctly dated, three factors", "corrected_2F": "Correctly dated, two factors",
       "corrected": "Correctly dated", "data": "Data"}
V3 = ("as_read", "corrected_3F", "corrected_2F")
CM = 1 / 2.54
TEXTWIDTH_IN = 387.92532 / 72.27                             # \textwidth of the 1.45in-margin a4 layout, measured
plt.rcParams.update({
    "text.usetex": True, "font.family": "serif", "font.serif": ["Computer Modern Roman"],
    "text.latex.preamble": r"\usepackage{amsmath}", "font.size": 8.0, "axes.titlesize": 8.5, "axes.labelsize": 8.5,
    "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 8.0, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#E0E0E0", "grid.linewidth": 0.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "axes.titlepad": 4.0, "axes.labelpad": 2.5, "figure.facecolor": "white",
    "axes.facecolor": "white", "lines.solid_capstyle": "butt", "axes.unicode_minus": True})
MIN_PT = 8.0                                                  # smallest text in any figure, at \textwidth


def yr(s):
    y, m = s.split("-")
    return int(y) + (int(m) - 1) / 12


def arr(v):
    return np.array([np.nan if x is None else x for x in v], dtype=float)


def new_fig(h_cm, nrow, ncol, left=1.25, right=0.25, top=0.55, bottom=1.35, wsp=1.1, hsp=1.15):
    """Figure of \\textwidth by h_cm with an nrow x ncol grid; margins and gaps in cm."""
    W, H = TEXTWIDTH_IN, h_cm * CM
    fig = plt.figure(figsize=(W, H))
    axw = (W / CM - left - right - (ncol - 1) * wsp) / ncol
    axh = (h_cm - top - bottom - (nrow - 1) * hsp) / nrow
    axes = []
    for r in range(nrow):
        rowx = []
        for c in range(ncol):
            x0 = (left + c * (axw + wsp)) / (W / CM)
            y0 = (bottom + (nrow - 1 - r) * (axh + hsp)) / h_cm
            rowx.append(fig.add_axes([x0, y0, axw / (W / CM), axh / h_cm]))
        axes.append(rowx)
    return fig, axes


def legend_below(fig, axes, handles, labels, y_cm=0.12, h_cm=None, ncol=None, centre=None):
    """Legend under the axes; ncol below len(handles) sets it in rows (the caller leaves room in the bottom margin);
    centre (figure fraction) overrides the middle of the axes when a one-row legend is wider than they are."""
    x0 = min(a.get_position().x0 for a in axes); x1 = max(a.get_position().x1 for a in axes)
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=((x0 + x1) / 2 if centre is None else centre, y_cm * CM / fig.get_figheight()),
               ncol=ncol or len(handles), frameon=False, handlelength=1.9, handletextpad=0.5, columnspacing=1.1, borderaxespad=0.0,
               labelspacing=0.3)


def h(key, **kw):
    s = dict(ST[key]); s.update(kw)
    return Line2D([], [], **s)


def year_ticks(ax, a, b, step=1, fmt_=None):
    ticks = [t for t in range(int(np.ceil(a)), int(b) + 1, step)]
    ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks] if fmt_ is None else [fmt_(t) for t in ticks])
    ax.set_xlim(a, b)


def month_ticks(ax, labels):
    """labels: list of 'YYYY-MM' to tick, printed as 'Jan 2021'."""
    mon = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    ax.set_xticks([yr(s) for s in labels])
    ax.set_xticklabels([f"{mon[int(s[5:]) - 1]} {s[:4]}" for s in labels])


def check_text_size(fig):
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text().strip() and t.get_visible():
            if t.get_fontsize() < MIN_PT - 1e-9:
                raise SystemExit(f"text below {MIN_PT} pt: {t.get_text()!r} {t.get_fontsize()}")


def check_layout(fig, name):
    """Every text inside the canvas, and no two texts of different roles overlapping."""
    fig.draw_without_rendering()
    r = fig._get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    texts = [t for lg in fig.legends for t in lg.get_texts()]
    for ax in fig.axes:
        texts += [ax.title, ax._left_title, ax._right_title, ax.xaxis.label, ax.yaxis.label, *ax.texts]
        texts += [tk.label1 for tk in ax.xaxis._update_ticks() + ax.yaxis._update_ticks() if tk.label1.get_visible()]
    boxes = []
    for t in texts:
        if not (t.get_visible() and t.get_text().strip()):
            continue
        b = t.get_window_extent(r)
        if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > W + 0.5 or b.y1 > H + 0.5:
            raise SystemExit(f"{name}: text outside the canvas: {t.get_text()!r} {b}")
        boxes.append((t, b))
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            (t1, b1), (t2, b2) = boxes[i], boxes[j]
            if min(b1.x1, b2.x1) - max(b1.x0, b2.x0) > -2.0 and min(b1.y1, b2.y1) - max(b1.y0, b2.y0) > 1.0:
                raise SystemExit(f"{name}: texts overlap: {t1.get_text()!r} and {t2.get_text()!r}")


def save(fig, name):
    check_text_size(fig)
    check_layout(fig, name)
    fig.savefig(FIG / name, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def lines(ax, x, d, keys, **kw):
    for k in keys:
        s = dict(ST[k]); s.update(kw)
        ax.plot(x, arr(d[k]), **s)


# =============================================================== Figure I: industrial production as read and dated
def workbook_column(path, sheet, name):
    import openpyxl, warnings
    warnings.filterwarnings("ignore", message="Workbook contains no default style")
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = wb[sheet].iter_rows(values_only=True)
    head = list(next(rows))
    j = head.index(name)
    out = {}
    for r in rows:
        if r[0] is None:
            continue
        d = r[0]
        key = f"{d.year:04d}-{d.month:02d}" if hasattr(d, "year") else str(d)[:7]
        out[key] = r[j]
    wb.close()
    return out


def shift_month(s, k):
    y, m = map(int, s.split("-"))
    t = y * 12 + m - 1 + k
    return f"{t // 12:04d}-{t % 12 + 1:02d}"


def figure_I():
    ex = "Figure I"
    toy = get(CORE, "A17_toy/values")
    k = int(LED["fact.shift_months"]["value"]); USED.setdefault(ex, []).extend(["fact.shift_months", "fact.misdated_cells", "fact.misdated_cells_not_240"])
    assert TAG[LED["fact.misdated_cells_not_240"]["status"]] == "L3" and LED["fact.misdated_cells_not_240"]["value"] == 0
    wbp = ROOT / "data/ReplicationFiles James Stock/Data/IndustrialProduction/G17_Industries.xlsx"
    col = workbook_column(wbp, "Monthly", "IPMAN")
    for dte, a, b in zip(toy["dates"], toy["as_read"], toy["as_dated"]):
        close(a, col[shift_month(dte, -k)], 1e-9, f"IPMAN as read {dte} = sheet {shift_month(dte, -k)}")
        close(b, col[dte], 1e-9, f"IPMAN as dated {dte} = sheet {dte}")
    f15 = get(CORE, "A16_table3_fig15/values/fig15/C")
    for c in ("as_read", "corrected"):
        x, y = np.array(f15[c]["x_2019Q4"]), np.array(f15[c]["y_2024Q3"])
        close(np.polyfit(x, y, 1)[0], f15[c]["slope"], 1e-9, f"Fig 15C slope {c} from points")
        close(f15[c]["slope"], LED[f"t15.fig15C_slope.{c}"]["value"], 1e-9, f"Fig 15C slope {c} vs ledger")
        assert TAG[LED[f"t15.fig15C_slope.{c}"]["status"]] == "L3"
        USED[ex].append(f"t15.fig15C_slope.{c}")
    assert len(f15["as_read"]["x_2019Q4"]) == LED["fact.fig15C_n_sectors"]["value"]; USED[ex].append("fact.fig15C_n_sectors")

    fig, ((a, b),) = new_fig(6.3, 1, 2, left=1.2, right=0.3, top=0.55, bottom=1.65, wsp=1.55)   # 1 mm more between axes and legend than in round 1
    x = [yr(s) for s in toy["dates"]]
    BG = dict(color=GREY, lw=2.2, ls="-", alpha=0.45, zorder=1)                                  # total industrial production: background reference
    a.plot(x, toy["indpro"], **BG)
    a.plot(x, toy["as_dated"], zorder=3, **ST["corrected"])
    a.plot(x, toy["as_read"], zorder=3, **ST["as_read"])
    a.set_title(r"Panel A: Manufacturing, 2019--2021")
    a.set_ylabel(r"Index, 2017 = 100")
    year_ticks(a, 2019, 2022)                                                                    # ticks at 2019, ..., 2022
    for c, mk in (("as_read", dict(mfc="white", mec=BLUE)), ("corrected", dict(mfc=RED, mec=RED))):
        xs, ys = np.array(f15[c]["x_2019Q4"]), np.array(f15[c]["y_2024Q3"])
        b.plot(xs, ys, ls="none", marker="o", ms=3.6, mew=0.8, **mk, zorder=3)
        lo, hi = xs.min(), xs.max()
        b.plot([lo, hi], [f15[c]["intercept"] + f15[c]["slope"] * lo, f15[c]["intercept"] + f15[c]["slope"] * hi],
               color=mk["mec"], lw=0.9, ls="-" if c == "corrected" else DASHED, zorder=2)
    allv = np.concatenate([np.array(f15[c][q]) for c in ("as_read", "corrected") for q in ("x_2019Q4", "y_2024Q3")])
    lo, hi = np.floor(allv.min() / 5) * 5, np.ceil(allv.max() / 5) * 5
    b.plot([lo, hi], [lo, hi], color=GREY, lw=0.8, ls=(0, (1, 1.5)), zorder=1)
    b.set_xlim(lo, hi); b.set_ylim(lo, hi)
    b.set_title(r"Panel B: Stock and Watson's Figure 15C")
    b.set_xlabel(r"Growth in 2019:Q4 (\%)"); b.set_ylabel(r"Growth in 2024:Q3 (\%)")
    b.grid(True, axis="both")
    # each panel keyed as drawn: the lines of panel A below the figure, the points and fitted lines of panel B inside it
    hb = [Line2D([], [], color=BLUE, lw=0.9, ls=DASHED, marker="o", ms=3.6, mfc="white", mec=BLUE, mew=0.8),
          Line2D([], [], color=RED, lw=0.9, ls="-", marker="o", ms=3.6, mfc=RED, mec=RED, mew=0.8),
          Line2D([], [], color=GREY, lw=0.8, ls=(0, (1, 1.5)))]
    b.legend(hb, [PD, "Correctly dated", "45-degree line"], loc="upper left", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0,
             handlelength=2.4, handletextpad=0.5, borderpad=0.3, borderaxespad=0.2, labelspacing=0.3)
    legend_below(fig, [a, b], [Line2D([], [], **ST["as_read"]), Line2D([], [], **ST["corrected"]), Line2D([], [], **BG)],
                 [PD, "Correctly dated", "Total industrial production"])
    save(fig, "fig1_ip.pdf")


# =============================================================== Figure II: the stimulus counterfactual
def figure_II():
    ex = "Figure II"
    pl = get(CORE, "A13_fig16/values/plot_lines")
    g, ud, uc = pl["pce_gap_pct"], pl["ur_data"], pl["ur_cf"]
    dts = g["dates"]
    for v in V3:
        for m, i in (("2021-12", "cfx.pce_gap_2021m12"), ("2022-12", "cfx.pce_gap_2022m12")):
            close(g[v][dts.index(m)], LED[f"{i}.{v}"]["value"], 1e-9, f"Fig II A {m} {v}")
            assert TAG[LED[f"{i}.{v}"]["status"]] == "L3"; USED.setdefault(ex, []).append(f"{i}.{v}")
        close(uc[v][-1] - ud[v][-1], LED[f"cfx.ur_gap_2022m12.{v}"]["value"], 1e-9, f"Fig II B gap {v}")
        assert TAG[LED[f"cfx.ur_gap_2022m12.{v}"]["status"]] == "L3"; USED[ex].append(f"cfx.ur_gap_2022m12.{v}")
    close(g["published_pdf"][-1], LED["val.fig16_pub_pce_gap"]["value"], 1e-9, "published point Dec 2022"); USED[ex].append("val.fig16_pub_pce_gap")
    assert max(abs(a - b) for a, b in zip(ud["as_read"], ud["corrected_3F"])) == 0
    fig, ((a, b),) = new_fig(6.2, 1, 2, left=1.2, right=0.3, top=0.55, bottom=1.95, wsp=1.25)   # 1 mm more between axes and legend
    x = [yr(s) for s in dts]
    a.axhline(0, color=GREY, lw=0.6)
    lines(a, x, g, ("corrected_2F", "corrected_3F", "as_read"))
    a.plot(x, g["published_pdf"], ls="none", marker="o", ms=3.0, mfc="none", mec=NAVY, mew=0.7, zorder=4)
    a.set_title(r"Panel A: Effect on consumption"); a.set_ylabel(r"Effect (\%)")
    b.plot(x, ud["as_read"], **ST["data"])
    lines(b, x, uc, ("corrected_2F", "corrected_3F", "as_read"))
    b.set_title(r"Panel B: Unemployment rate, detrended"); b.set_ylabel(r"Rate (\%)")
    j = dts.index("2022-04")
    b.annotate("Data", xy=(x[j], ud["as_read"][j]), xytext=(0, 4), textcoords="offset points", ha="center", va="bottom", color=NAVY, fontsize=8)
    for ax in (a, b):
        month_ticks(ax, ["2021-01", "2021-07", "2022-01", "2022-07"]); ax.set_xlim(x[0] - 0.02, x[-1] + 0.03)
    hs = [h("as_read"), Line2D([], [], ls="none", marker="o", ms=3.0, mfc="none", mec=NAVY, mew=0.7), h("corrected_3F"), h("corrected_2F")]
    legend_below(fig, [a, b], hs, [PD, "Their Figure 16", LAB["corrected_3F"], LAB["corrected_2F"]], ncol=2)
    save(fig, "fig2_stimulus.pdf")


# =============================================================== online appendix, A: data and code
def table_A1():
    ex = "Table A.I"
    v = get(CORE, "A1_readers/values")
    s = v["series"]
    assert len(s) == LED["fact.n_series_misdated"]["value"]
    assert sum(x["factor_series"] for x in s) == LED["fact.n_factor_misdated"]["value"]
    assert sum(x["workbook"] == "Markets" for x in s) == LED["fact.n_markets"]["value"]
    mism = {m["name"]: m for m in get(CORE, "A2_appendix1/values/corrected/mismatches")}
    assert len(mism) == LED["fact.appendix1_differ_corrected"]["value"]
    assert get(CORE, "A2_appendix1/values/as_read/n_mismatch") == 0
    USED[ex] = ["fact.n_series_misdated", "fact.n_factor_misdated", "fact.n_markets", "fact.n_industries",
                "fact.appendix1_ip_eq_asread", "fact.appendix1_differ_corrected"]
    d = lambda t: t[:4] + ":M" + str(int(t[5:]))
    C = r"@{\extracolsep{\fill}}llccc@{}"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule",
         row("", "", mc(3, R("First observation"))), r"\cmidrule(l){3-5}",
         row("Mnemonic", "Description", r"\shortstack{Published\\dating}", r"\shortstack{Correctly\\dated}", R("Workbook")), r"\midrule"]
    for j, wb in enumerate(("Markets", "Industries")):
        L.append(panel_head(f"{chr(65 + j)}. {wb} workbook", 5, first=(j == 0)))
        for x in [y for y in s if y["workbook"] == wb]:
            desc = re.sub(r"^IP:(Mk|Ind):\s*", "", x["desc"]).replace("&", r"\&")
            if x["name"] in mism:
                assert mism[x["name"]]["printed"][0] == d(x["first_in_panel_as_read"]) and mism[x["name"]]["stored"][0] == d(x["first_in_panel_corrected"])
            L.append(row(rf"\texttt{{{x['name']}}}" + (r"$^{*}$" if x["factor_series"] else ""), desc,
                         d(x["first_in_panel_as_read"]), d(x["first_in_panel_corrected"]), d(x["sheet_first"])))
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tabA1_series.tex", L)


def table_A2():
    ex = "Table A.II"
    r = get(CORE, "A1_readers/values/readers")
    assert len(r) == LED["fact.n_reader_scripts"]["value"]
    assert sum(x["offset_months"] != 0 for x in r) == LED["fact.n_misdated_readers"]["value"]
    USED[ex] = ["fact.n_reader_scripts", "fact.n_misdated_readers", "fact.shift_months", "fact.first_obs_markets",
                "fact.first_obs_industries", "fact.first_obs_summary", "fact.workbook_first_date"]
    k = int(LED["fact.shift_months"]["value"])
    C = r"@{}l*{3}{>{\centering\arraybackslash}p{2.2cm}}@{}"
    L = [rf"\begin{{tabular}}{{{C}}}", r"\toprule",
         row("Reader script and line", r"\texttt{First\_Obs} in the script", "First date of the sheet", "Months late"), r"\midrule"]
    for x in r:
        scr = x["reader"].split("/")[-1].replace("_", r"\_")
        fo = re.search(r"\[(\d+)\s+(\d+)\]", x["First_Obs_in_reader"]).groups()
        sd = x["sheet_first_date"]
        sdt = sd[:4] + ":Q" + sd[-1] if "Q" in sd else sd[:4] + ":M" + str(int(sd[5:]))
        late = -x["offset_months"]
        assert late in (0, k)
        L.append(row(rf"\texttt{{{scr}}}", rf"\texttt{{[{fo[0]} {fo[1]}]}}", sdt, str(late)))
    L += [r"\bottomrule", r"\end{tabular}"]
    write_tab("tabA2_readers.tex", L)


# =============================================================== B: validation of the rebuild
def table_B1():
    """Validation exhibit by exhibit. Exhibit labels and results on one line; the statistic wraps where it must. The average R2
    of the factor-number script comes from their own routine (factor_estimation_ls, run in MATLAB), on a row of its own."""
    ex = "Table B.I"
    n3 = lambda i, nd, **k: N(i, nd, ex, MAIN, **k)
    n1 = lambda i, nd, **k: N(i, nd, ex, SC, **k)
    C = r"@{\extracolsep{\fill}}l>{\raggedright\arraybackslash}p{7.0cm}l@{}"   # with the appendix's tabcolsep of 5 pt
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule", row("Exhibit (page)", "Statistic", "Result"), r"\midrule",
         panel_head("A. Three checks", 3, first=True),
         row(R("Factor file of the package"), "Largest gap, three conventional factors and the COVID factor", n3("val.factors_vs_saved_file", 0, disp=1)),
         row(rf"Figure 3, panel A (p.~{page('val.fig3A_max_gap')})", "Largest gap to the published quantile bands, SD units", n3("val.fig3A_max_gap", 0, disp=1)),
         row(rf"Figure 3, panel B (p.~{page('val.fig3B_max_gap')})", "Same", n3("val.fig3B_max_gap", 0, disp=1)),
         row(rf"Figure 16 (p.~{page('val.fig16_pub_pce_gap')})", "Effect on consumption, December 2022: published figure; rebuild",
             n3("val.fig16_pub_pce_gap", 2) + "; " + n3("cfx.pce_gap_2022m12.as_read", 2)),
         row(rf"Figure 15C (p.~{page('val.fig15C_pub_marker_slope')})", "Slope through the 19 points: published markers; rebuild",
             n3("val.fig15C_pub_marker_slope", 3) + "; " + n3("t15.fig15C_slope.as_read", 3)),
         row(rf"Table 2 (p.~{page('val.table2_two_step')})", "Entries matched: rounding to one decimal; rounding to two and then one decimal",
             n3("val.table2_single_rounding", 0) + "; " + n3("val.table2_two_step", 0) + " of 27"),
         row(R(rf"Table 3 (p.~{page('val.table3_ip_cells')})"), R("Industrial production cells matched at two decimals"), n3("val.table3_ip_cells", 0) + " of 16"),
         row("", R("Same, all cells"), R(n3("val.table3_all_cells", 0) + " of 92")),
         row(rf"Stability test (p.~{page('and.published_rej5')})", r"Rejections at 5\% and 10\%: published; rebuild",
             n3("and.published_rej5", 0) + ", " + n3("and.published_rej10", 0) + "; " + n3("and.rej5.as_read", 0) + ", " + n3("and.rej10.as_read", 0)),
         row(R(rf"Figure 14 (p.~{page('val.fig14_sd_match')})"), R("Shock SDs matched at two decimals"), n3("val.fig14_sd_match", 0) + " of 6"),
         row(rf"Number of factors (p.~{page('nf.published_trace_r2_k1')})", R("Average $R^2$, one and three factors: published"),
             n3("nf.published_trace_r2_k1", 2) + ", " + n3("nf.published_trace_r2_k3", 2)),
         row("", R("Same, their own routine"), n3("nf.trace_r2_k1.as_read", 3) + ", " + n3("nf.trace_r2_k3.as_read", 3)),
         row(R("Their data appendix"), R("Industrial production rows: printed start dates equal to the data set"),
             n3("fact.appendix1_ip_eq_asread", 0) + " of 32"),
         panel_head("B. " + (D("One or two computations") if SHOW_CUTS else "") + R("Single computation"), 3),
         row(R("Their data appendix"), "Rows equal to the data set", n1("val.appendix1", 0) + " of " + n1("fact.appendix1_rows", 0)),
         *([CUT(row(D(rf"Table 3 (p.~{page('val.table3_all_cells')})"), D("All cells matched at two decimals"),
                    D(n1("val.table3_all_cells", 0) + " of 92")))] if SHOW_CUTS else []),
         row(R("Figures 6--11, 13, 14"), r"Every line within 1\% of the axis range (pp.~319--331)", "pass"),
         row("Figure 12 (pp.~327--328)", "Same, once a vertical stretch of the published line art in three rows is undone", "pass")]
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tabB1_validation.tex", L)


# =============================================================== C: the other exhibits, corrected
def table_C1():
    ex = "Table C.I"
    n = lambda i: N(i, 2, ex, MAIN)
    cols = ["1960-1989", "1990-2019", "2019Q4", "2024Q3"]
    assert get(CORE, "A16_table3_fig15/values/columns")[3].startswith("2024:Q3")
    C = r"@{}lcccc@{}"
    L = [rf"\begin{{tabular}}{{{C}}}", r"\toprule", row("", "1960--1989", "1990--2019", "2019:Q4", "2024:Q3"), r"\midrule"]
    for j, (c, lab) in enumerate((("published", "A. Published (their Table 3, p.~%d)" % page("t3.INDPRO.2019Q4.published")), ("corrected", "B. Correctly dated"))):
        L.append(panel_head(lab, 5, first=(j == 0)))
        for k, nm in (("IPMANSICS", "Manufacturing"), ("IPCONGD", "Consumer goods"), ("IPMAT", "Materials"), ("INDPRO", R("Total industrial production"))):
            L.append(row(nm, *[n(f"t3.{k}.{p}.{c}") for p in cols]))
    L += [r"\bottomrule", r"\end{tabular}"]
    write_tab("tabC1_table3.tex", L)


def table_C2():
    ex = "Table C.II"
    n = lambda i, nd: N(i, nd, ex, MAIN)
    C = r"@{}lccc@{}"
    L = [rf"\begin{{tabular}}{{{C}}}", r"\toprule", row("", "Published", R("Rebuild"), R("Correctly dated")),   # the heading of Table C.III; notes say what it is
         row("", "", "", R("Three factors")), r"\midrule",
         row(r"Rejections at 5\%", n("and.published_rej5", 0), n("and.rej5.as_read", 0), n("and.rej5.corrected_3F", 0)),
         row(r"Rejections at 10\%", n("and.published_rej10", 0), n("and.rej10.as_read", 0), n("and.rej10.corrected_3F", 0)),
         r"\addlinespace[3pt]"]
    for q in ("5th", "25th", "50th", "75th", "95th"):
        L.append(row(f"{q} percentile of the $p$-values", n(f"and.published_pct{q}", 2), n(f"and.pct{q}.as_read", 2), n(f"and.pct{q}.corrected_3F", 2)))
    L += [r"\bottomrule", r"\end{tabular}"]
    write_tab("tabC2_andrews.tex", L)


def bands(ax, x, d, pre, ver, fill=True, color=BLUE, **kw):
    q = {k: arr(d[f"{pre}_{k}"][ver]) for k in ("q05", "q25", "q50", "q75", "q95")}
    if fill:
        ax.fill_between(x, q["q05"], q["q95"], color=color, alpha=0.16, lw=0)
        ax.fill_between(x, q["q25"], q["q75"], color=color, alpha=0.36, lw=0)
    else:
        for k in ("q05", "q25", "q75", "q95"):
            ax.plot(x, q[k], color=color, lw=0.55, **kw)
    return q


def figure_C1():
    ex = "Figure C.I"
    L = get(FIGS, "A3_fig3/values/lines")
    i = L["panel_B_q50"]["dates"].index("2020-04")
    for q in ("q05", "q25", "q50"):
        for c in ("as_read", "corrected"):
            close(L[f"panel_B_{q}"][c][i], LED[f"f3.apr2020_{q}.{c}"]["value"], 1e-9, f"Fig 3 April 2020 {q} {c}")
            USED.setdefault(ex, []).append(f"f3.apr2020_{q}.{c}")
    fig, axes = new_fig(11.5, 2, 2, left=1.25, right=0.3, top=0.55, bottom=1.45, wsp=0.95, hsp=1.2)
    for r, (p, (a, b), per) in enumerate((("panel_A", (1970, 2020), "1970--2019"), ("panel_B", (2019, 2024 + 9 / 12), "2019--2024"))):
        x = [yr(s) for s in L[f"{p}_q50"]["dates"]]
        lo = min(np.nanmin(arr(L[f"{p}_q05"][v])) for v in ("as_read", "corrected"))
        hi = max(np.nanmax(arr(L[f"{p}_q95"][v])) for v in ("as_read", "corrected"))
        for c, (v, col, lab) in enumerate((("as_read", BLUE, "published dating"), ("corrected", RED, "correctly dated"))):
            ax = axes[r][c]
            bands(ax, x, L, p, v, color=col)
            ax.plot(x, arr(L[f"{p}_q50"][v]), color=col, lw=0.8)
            ax.set_ylim(lo - 0.04 * (hi - lo), hi + 0.04 * (hi - lo))
            ax.set_title(rf"Panel {'AB'[r]}{c + 1}: {per}, {lab}")
            year_ticks(ax, a, b, step=10 if p == "panel_A" else 1)
            if c == 0:
                ax.set_ylabel("Standard deviations")
            else:
                ax.set_yticklabels([])
    hs = [Patch(color=GREY, alpha=0.36, lw=0), Patch(color=GREY, alpha=0.16, lw=0), Line2D([], [], color=GREY, lw=0.8)]
    legend_below(fig, [axes[1][0], axes[1][1]], hs, [r"25th--75th percentile", r"5th--95th percentile", "Median"])
    save(fig, "figC1_fig3.pdf")


def figure_C2():
    ex = "Figure C.II"
    L = get(FIGS, "A6_fig6/values/lines")
    for v in V3:
        close(L["marginal_C"][v][1], LED[f"f6.marginal_2020-04.{v}"]["value"], 1e-9, "Fig 6 marginal April 2020")
        mc_ = arr(L["F_and_C"][v]) - arr(L["F"][v])
        close(np.nanmax(np.abs(mc_ - arr(L["marginal_C"][v]))), 0, 1e-12, "marginal = F and C minus F")
        USED.setdefault(ex, []).append(f"f6.marginal_2020-04.{v}")
    fig, ((a, b, c),) = new_fig(6.6, 1, 3, left=1.15, right=0.3, top=0.95, bottom=1.45, wsp=0.75)
    x = [yr(s) for s in L["F"]["dates"]]
    for ax, k, t in ((a, "F", "Panel A:\nConventional factors"), (b, "F_and_C", "Panel B: Conventional\nand COVID factors"), (c, "marginal_C", "Panel C: Marginal $R^2$\nof the COVID factor")):
        lines(ax, x, L[k], ("corrected_2F", "corrected_3F", "as_read"))
        ax.set_title(t, linespacing=1.15); year_ticks(ax, 2020, 2024 + 8 / 12, fmt_=lambda t: f"{t}")
        ax.set_ylim(min(0.0, min(np.nanmin(arr(L[k][v])) for v in V3)) - 0.02, 1.0)
    a.set_ylabel(r"Cross-sectional $R^2$")
    for ax in (b, c):
        ax.set_yticklabels([])
    legend_below(fig, [a, b, c], [h(k) for k in V3], [LAB[k] for k in V3])
    save(fig, "figC2_fig6.pdf")


def figure_C3():
    ex = "Figure C.III"
    L = get(FIGS, "A7_fig7/values/lines")
    i = L["panel_B_q05"]["dates"].index("2020-04")
    for q in ("q05", "q75", "q95"):
        close(L[f"panel_B_{q}"]["corrected_3F"][i], LED[f"f7.apr2020_B_{q}.corrected_3F"]["value"], 1e-9, f"Fig 7 B {q}")
        USED.setdefault(ex, []).append(f"f7.apr2020_B_{q}.corrected_3F")
    fig, axes = new_fig(17.2, 3, 2, left=1.25, right=0.3, top=0.95, bottom=1.45, wsp=0.95, hsp=1.6)
    spec = (("panel_A", (1970, 2020), "Conventional factors\n1970--2019", 10), ("panel_B", (2019, 2024 + 9 / 12), "Conventional factors\n2019--2024", 1),
            ("panel_C", (2019, 2024 + 9 / 12), "Conventional and COVID\n2019--2024", 1))
    for r, (p, (a, b), t, st) in enumerate(spec):
        x = [yr(s) for s in L[f"{p}_q05"]["dates"]]
        lo = min(np.nanmin(arr(L[f"{p}_q05"][v])) for v in ("as_read", "corrected_3F"))
        hi = max(np.nanmax(arr(L[f"{p}_q95"][v])) for v in ("as_read", "corrected_3F"))
        for c, (v, col, lab) in enumerate((("as_read", BLUE, "published dating"), ("corrected_3F", RED, "correctly dated"))):
            ax = axes[r][c]
            bands(ax, x, L, p, v, color=col)
            ax.set_ylim(lo - 0.04 * (hi - lo), hi + 0.04 * (hi - lo))
            ax.set_title(rf"Panel {'ABC'[r]}{c + 1}: {t}, {lab}", linespacing=1.15)
            year_ticks(ax, a, b, step=st)
            if c == 0:
                ax.set_ylabel("Standard deviations")
            else:
                ax.set_yticklabels([])
    hs = [Patch(color=GREY, alpha=0.36, lw=0), Patch(color=GREY, alpha=0.16, lw=0)]
    legend_below(fig, [axes[2][0], axes[2][1]], hs, [r"25th--75th percentile", r"5th--95th percentile"])
    save(fig, "figC3_fig7.pdf")


def figure_C4():
    ex = "Figure C.IV"
    L = get(FIGS, "A8_fig8/values/lines")
    titles = {"A": "Employment", "B": "Consumer spending (PCE)", "C": "PCE-goods", "D": "PCE-services",
              "E": "PCE-furniture and equipment", "F": "PCE-food services", "G": "Government transfer payments", "H": "Personal income"}
    for p in "ABCDEFGH":
        v = np.max(np.abs(arr(L[f"panel_{p}_F_fit"]["as_read"]) - arr(L[f"panel_{p}_F_fit"]["corrected_3F"])))
        close(v, LED[f"f8.maxmove_{p}_F_fit.corrected_3F"]["value"], 1e-9, f"Fig 8 {p} F fit move")
        USED.setdefault(ex, []).append(f"f8.maxmove_{p}_F_fit.corrected_3F")
    fig, axes = new_fig(17.0, 4, 2, left=1.15, right=0.35, top=0.55, bottom=1.45, wsp=0.95, hsp=1.0)
    for j, p in enumerate("ABCDEFGH"):
        ax = axes[j // 2][j % 2]
        x = [yr(s) for s in L[f"panel_{p}_data"]["dates"]]
        ax.plot(x, arr(L[f"panel_{p}_data"]["as_read"]), color=NAVY, lw=0.8, marker="o", ms=1.6)
        for v, c in (("as_read", BLUE), ("corrected_3F", RED)):
            ax.plot(x, arr(L[f"panel_{p}_F_fit"][v]), color=c, lw=0.9, ls=(0, (1, 1.2)))
            ax.plot(x, arr(L[f"panel_{p}_F_and_C_fit"][v]), color=c, lw=1.0)
        ax.set_title(rf"Panel {p}: {titles[p]}")
        ax.set_xticks([2020, 2021, 2022]); ax.set_xlim(x[0], x[-1])
        if j % 2 == 0:
            ax.set_ylabel("Standard deviations")
    hs = [Line2D([], [], color=NAVY, lw=0.8, marker="o", ms=1.6), Line2D([], [], color=BLUE, lw=1.0), Line2D([], [], color=RED, lw=1.0)]
    legend_below(fig, [axes[3][0], axes[3][1]], hs, ["Data", PD, LAB["corrected_3F"]])
    save(fig, "figC4_fig8.pdf")


def figure_C5():
    ex = "Figure C.V"
    L9, L10 = get(FIGS, "A9_fig9/values/lines"), get(FIGS, "A11_shocks/values/lines")
    for v in ("corrected_3F", "corrected_2F"):
        a, b = arr(L10["panel_A_shock"]["as_read"]), arr(L10["panel_A_shock"][v])
        dts = L10["panel_A_shock"]["dates"]; m = [i for i, s in enumerate(dts) if "2020-03" <= s <= "2023-02"]
        close(np.corrcoef(a[m], b[m])[0, 1], LED[f"cfac.corr_epsC.{v[-2:]}"]["value"], 1e-9, f"eps^C correlation {v}")
        USED.setdefault(ex, []).append(f"cfac.corr_epsC.{v[-2:]}")
    fig, ((a, b),) = new_fig(7.0, 1, 2, left=1.45, right=0.3, top=0.55, bottom=1.85, wsp=1.6)
    x = [yr(s) for s in L9["panel_B_C"]["dates"]]
    a.plot(x, arr(L9["panel_B_C"]["as_read"]), color=NAVY, lw=1.6, alpha=0.35)
    lines(a, x, L9["panel_B_gapp_scaled"], ("corrected_2F", "corrected_3F", "as_read"), lw=0.9)
    a.set_title(r"Panel A: COVID factor and the spread"); a.set_ylabel(r"Units of the COVID factor")
    x = [yr(s) for s in L10["panel_A_shock"]["dates"]]
    lines(b, x, L10["panel_A_shock"], ("corrected_2F", "corrected_3F", "as_read"), lw=0.9)
    b.set_title(r"Panel B: The COVID shock"); b.set_ylabel(r"Units of the COVID factor")
    for ax in (a, b):
        year_ticks(ax, 2020, 2024 + 9 / 12)
    hs = [Line2D([], [], color=NAVY, lw=1.6, alpha=0.35), h("as_read"), h("corrected_3F"), h("corrected_2F")]
    legend_below(fig, [a, b], hs, ["COVID factor", PD, LAB["corrected_3F"], LAB["corrected_2F"]], ncol=2)
    save(fig, "figC5_fig9_10.pdf")


def figure_C6():
    ex = "Figure C.VI"
    L = get(FIGS, "A12_fig11_13/values/fig11")
    i = L["panel_C_F2_factor"]["dates"].index("2021-03")
    for v in V3:
        close(L["panel_C_F2_factor"][v][i], LED[f"f11.F2.mar_2021.{v}"]["value"], 1e-9, f"F2 March 2021 {v}")
        USED.setdefault(ex, []).append(f"f11.F2.mar_2021.{v}")
    fig, axes = new_fig(11.5, 2, 2, left=1.15, right=0.35, top=0.55, bottom=1.45, wsp=0.95, hsp=1.15)
    spec = (("panel_A_C", "Panel A: COVID factor"), ("panel_B_F1", "Panel B: Employment factor"),
            ("panel_C_F2", "Panel C: Consumption factor"), ("panel_D_F3", "Panel D: Third factor"))
    for j, (p, t) in enumerate(spec):
        ax = axes[j // 2][j % 2]
        x = [yr(s) for s in L[f"{p}_factor"]["dates"]]
        for v in ("corrected_2F", "corrected_3F", "as_read"):
            if all(z is None for z in L[f"{p}_factor"][v]):
                continue
            ax.plot(x, arr(L[f"{p}_factor"][v]), **ST[v])
            s = dict(ST[v]); s.update(ls=(0, (1, 1.2)), lw=0.95)
            ax.plot(x, arr(L[f"{p}_C_shock_component"][v]), **s)
        ax.set_title(t); year_ticks(ax, 2020, 2022 + 11 / 12)
    legend_below(fig, [axes[1][0], axes[1][1]], [h(k) for k in V3], [LAB[k] for k in V3])
    save(fig, "figC6_fig11.pdf")


def figure_C7():
    ex = "Figure C.VII"
    A12 = get(FIGS, "A12_fig11_13/values")
    S, codep, labp = A12["fig12"]["series"], A12["fig12"]["code_panels"], A12["fig12"]["label_panels"]
    key = {"PCE": "PCE", "services": "services", "durables": "durable_goods", "nondurables": "nondurable_goods",
           "food services and accommodations": "food_services_accommodations", "transportation services": "transportation_services"}
    for j, p in enumerate("ABCDEF"):
        assert key[LED[f"f12.panel_{p}"]["display"][0]] == codep[j] and TAG[LED[f"f12.panel_{p}"]["status"]] == "L3", (p, codep[j])
        USED.setdefault(ex, []).append(f"f12.panel_{p}")
    nice = {"PCE": "Consumer spending (PCE)", "services": "Services", "goods": "Goods", "durable_goods": "Durable goods",
            "nondurable_goods": "Nondurable goods", "food_services_accommodations": "Food services and accommodations",
            "transportation_services": "Transportation services"}
    short = {"goods": "goods", "durable_goods": "durable goods", "nondurable_goods": "nondurable goods",
             "food_services_accommodations": "food services"}
    fig, axes = new_fig(18.9, 4, 2, left=1.4, right=0.35, top=0.95, bottom=1.85, wsp=1.0, hsp=1.5)
    for j, p in enumerate("ABCDEF"):
        ax = axes[j // 2][j % 2]
        k = codep[j]
        x = [yr(s) for s in S[f"{k}_data"]["dates"]]
        ax.plot(x, arr(S[f"{k}_data"]["as_read"]), color=NAVY, lw=0.7, alpha=0.55)
        lines(ax, x, S[f"{k}_C_shock"], ("corrected_2F", "corrected_3F", "as_read"), lw=0.95)
        t = rf"12{p}: {nice[k]}"
        if k != labp[j]:
            t += "\n" + rf"(their label: {short[labp[j]]})"
        ax.set_title(t, linespacing=1.15); year_ticks(ax, 2020, 2022 + 11 / 12)
        if j % 2 == 0:
            ax.set_ylabel("Standard deviations")
    F13 = A12["fig13"]
    for j, (p, t) in enumerate((("panel_A_employment", "13A: Employment (log)"), ("panel_B_unemployment_rate", "13B: Unemployment rate (points)"))):
        ax = axes[3][j]
        x = [yr(s) for s in F13[f"{p}_data"]["dates"]]
        ax.plot(x, arr(F13[f"{p}_data"]["as_read"]), color=NAVY, lw=0.7, alpha=0.55)
        lines(ax, x, F13[f"{p}_C_shock"], ("corrected_2F", "corrected_3F", "as_read"), lw=0.95)
        ax.set_title(t); year_ticks(ax, 2020, 2024 + 9 / 12)
        if j == 0:
            ax.set_ylabel("Change since 2020:M1")
    hs = [Line2D([], [], color=NAVY, lw=0.7, alpha=0.55), h("as_read"), h("corrected_3F"), h("corrected_2F")]
    legend_below(fig, [axes[3][0], axes[3][1]], hs, ["Data", PD, LAB["corrected_3F"], LAB["corrected_2F"]], ncol=2)
    save(fig, "figC7_fig12_13.pdf")


def figure_C8():
    ex = "Figure C.VIII"
    L = get(FIGS, "A14_fig14/values/lines")
    for v in V3:
        close(L["F1_to_shock1_1985m1-2020m2"][v][0], LED[f"sd.shock1.1985m1-2020m2.{v}"]["value"], 1e-9, f"Fig 14 impact {v}")
        USED.setdefault(ex, []).append(f"sd.shock1.1985m1-2020m2.{v}")
    smp = (("1985m1-2020m2", "1985:M1--2020:M2"), ("2020m3-2024m9", "2020:M3--2024:M9"), ("2021m7-2024m9", "2021:M7--2024:M9"))
    rows_ = (("F1", "shock1", "Employment factor,\nfirst shock"), ("F1", "shock2", "Employment factor,\nsecond shock"),
             ("F2", "shock1", "Consumption factor,\nfirst shock"), ("F2", "shock2", "Consumption factor,\nsecond shock"))
    fig, axes = new_fig(17.4, 4, 3, left=1.75, right=0.3, top=0.6, bottom=1.85, wsp=0.55, hsp=0.7)   # one-row legend, well clear of the axis labels
    for r, (f, s, rl) in enumerate(rows_):
        ys = []
        for c, (sk, sl) in enumerate(smp):
            ax = axes[r][c]
            d = L[f"{f}_to_{s}_{sk}"]
            lines(ax, d["horizons"], d, ("corrected_2F", "corrected_3F", "as_read"), lw=1.0)
            ys += [y for v in V3 for y in d[v]]
            ax.axhline(0, color=GREY, lw=0.5)
            ax.set_xticks(range(0, 7, 2)); ax.set_xlim(0, 6)
            if r == 0:
                ax.set_title(sl)
            if r < 3:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Months")
            if c == 0:
                ax.set_ylabel(rl, linespacing=1.15)
        lo, hi = min(ys), max(ys); pad = 0.08 * (hi - lo)
        for c in range(3):
            axes[r][c].set_ylim(min(lo - pad, -pad), hi + pad)
            if c > 0:
                axes[r][c].set_yticklabels([])
    legend_below(fig, [axes[3][0], axes[3][2]], [h(k) for k in V3], [LAB[k] for k in V3], centre=0.5)
    save(fig, "figC8_fig14.pdf")


# =============================================================== D: the counterfactual in detail
def table_D1():
    ex = "Table D.I"
    n = lambda i, nd: N(i, nd, ex, APPX)
    n1 = lambda i, nd: N(i, nd, ex, SC)
    C = r"@{\extracolsep{\fill}}lcccc@{}"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule",
         row("", mc(2, PD), mc(2, "Correctly dated")), r"\cmidrule(lr){2-3}\cmidrule(l){4-5}",
         row("", STACK3, STACK2, STACK3, STACK2), r"\midrule"]
    g = "b2.pce_gap_2022m12_pct"
    L.append(panel_head(r"A. Effect on consumption in December 2022 (\%)", 5, first=True))
    L.append(row(r"Their sample (factors from 1970)", n("cfx.pce_gap_2022m12.as_read", 2), n("cfx.pce_gap_2022m12.as_read_2F", 2),
                 n("cfx.pce_gap_2022m12.corrected_3F", 2), n("cfx.pce_gap_2022m12.corrected_2F", 2)))
    for suf, lab in (("1960", "From 1960"), ("1984", "From 1984"), ("1984est", "From 1984, estimation only")):
        L.append(row(lab, *[n(f"{g}.{c}_{suf}", 2) for c in ("as_read_3F", "as_read_2F", "corrected_3F", "corrected_2F")]))
    L.append(row("Their sample, full convergence",
                 *[n(f"b2.pce_gap.fullconv.{c}", 2) for c in ("as_read_3F", "as_read_2F", "corrected_3F", "corrected_2F")]))
    for key, t, base in (("gam_pce", "B. Loading of total consumption on the COVID factor", "Qpceall"),
                         ("gam_goods", "C. Loading of goods consumption on the COVID factor", "Qpcegoods")):
        L.append(panel_head(t, 5))
        L.append(row(r"Their sample (factors from 1970)", n(f"t2A.{base}.as_read", 1), DASH, n(f"t2A.{base}.corrected_3F", 1), n(f"t2A.{base}.corrected_2F", 1)))
        for suf, lab in (("1960", "From 1960"), ("1984", "From 1984"), ("1984est", "From 1984, estimation only")):
            L.append(row(lab, *[n(f"b2.{key}.{c}_{suf}", 1) for c in ("as_read_3F", "as_read_2F", "corrected_3F", "corrected_2F")]))
    L.append(panel_head("D. The 19 misdated series out of factor estimation (both datings)", 5))
    L.append(row("", mc(2, "Three factors"), mc(2, "Two factors")))
    L.append(row(r"Effect on consumption (\%)", mc(2, n("b2.pce_gap.drop19_3F", 2)), mc(2, n("b2.pce_gap.drop19_2F", 2))))
    L.append(row(R("Counterfactual decline of unemployment"), mc(2, n("b2.ur_decline_cf.drop19_3F", 2)), mc(2, n("b2.ur_decline_cf.drop19_2F", 2))))
    if SHOW_CUTS:                                                     # panel E, single computation and cited nowhere, goes
        L.append(CUT(panel_head(D("E. Single computation"), 5)))
        L.append(CUT(row("", mc(2, D(PD)), mc(2, D("Correctly dated")))))
        L.append(CUT(row(D("Effect on consumption, four factors"), mc(2, D(n1("b2.pce_gap.4F.as_read", 2))), mc(2, D(n1("b2.pce_gap.4F.corrected", 2))))))
        for key, lab in (("gam_pce", "total"), ("gam_goods", "goods")):
            L.append(CUT(row(D(f"Loading of {lab} consumption, full convergence"), D(n1(f"t2.fullconv.{key}.as_read", 1)), D(DASH),
                             D(n1(f"t2.fullconv.{key}.corrected_3F", 1)), D(n1(f"t2.fullconv.{key}.corrected_2F", 1)))))
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tabD1_grid.tex", L)


def table_D2():
    ex = "Table D.II"
    n = lambda i, nd: N(i, nd, ex, APPX)
    n1 = lambda i, nd: N(i, nd, ex, SC)
    C = r"@{\extracolsep{\fill}}lccc@{}"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule",
         row("", "", mc(2, "Correctly dated")), r"\cmidrule(l){3-4}",
         row("", r"\shortstack{Published\\dating}", STACK3, STACK2), r"\midrule",
         panel_head("A. The shocks removed and their propagation", 4, first=True)]
    for m, lab in (("2021m1", "January"), ("2021m2", "February"), ("2021m3", "March")):
        L.append(row(f"Consumption-factor shock, {lab} 2021", *[n(f"b1.u2_{m}.{c}", 2) for c in V3]))
    for hz in ("12", "24"):
        L.append(row(R(f"Response of consumption over {hz} months"), *[n(f"b1.cumresp_F_{hz}m.{c}", 2) for c in V3]))
    if SHOW_CUTS:                                                     # the largest root is discussed nowhere
        L.append(CUT(row(D("Largest root of the factor VAR"), *[D(n(f"b1.largest_root.{c}", 3)) for c in V3])))
    L.append(panel_head("B. Shares of the change from the effect under the published dating", 4))
    sh2 = "b1.shapley_inv_theirs_3F_asread_to_2F_corrected_invariant"
    for k, lab in (("u2_2021m1_m3", "Shocks of January--March 2021"), ("propagation_F", "Propagation through the conventional factors"),
                   ("propagation_CF", "Terms through the COVID factor")):
        L.append(row(lab, "", n1(f"b1.shapley_inv.{k}", 2), n1(f"{sh2}.{k}", 2)))
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tabD2_accounting.tex", L)


# =============================================================== E: a misdated block as a factor
def table_E1():
    ex = "Table E.I"
    n = lambda i, nd: N(i, nd, ex, MAIN)
    C = r"@{\extracolsep{\fill}}lcc@{}"
    L = [rf"\begin{{tabular*}}{{\textwidth}}{{{C}}}", r"\toprule", row("", r"\shortstack{Published\\dating}", r"\shortstack{Correctly\\dated}"), r"\midrule"]
    for k in range(1, 7):
        L.append(row(f"Eigenvalue {k}", n(f"dg.eig{k}.as_read", 2), n(f"dg.eig{k}.corrected", 2)))
    L.append(r"\addlinespace[3pt]")
    L.append(row("Largest gap to the union of the blocks' eigenvalues", n("dg.union_gap.as_read", 2), n("dg.union_gap.corrected", 2)))
    L.append(row("Mean absolute correlation between the 19 and the other series", n("dg.crossblock_corr.as_read", 3), n("dg.crossblock_corr.corrected", 3)))
    L += [r"\bottomrule", r"\end{tabular*}"]
    write_tab("tabE1_eigen.tex", L)


def table_E2():
    ex = "Table E.II"
    n1 = lambda i, nd: N(i, nd, ex, SC)
    C = r"@{}lccc@{}"
    L = [rf"\begin{{tabular}}{{{C}}}", r"\toprule",
         row("The 19 series placed late by", "Factors selected", mc(2, r"Effect on consumption (\%)")), r"\cmidrule(l){3-4}",
         row("", "", "Three factors", "Two factors"), r"\midrule"]
    close(LED["b8.pce_gap_3F.k240"]["value"], LED["cfx.pce_gap_2022m12.as_read"]["value"], 1e-9, "placebo at 240 = as read, 3F")
    close(LED["b8.pce_gap_2F.k240"]["value"], LED["cfx.pce_gap_2022m12.as_read_2F"]["value"], 1e-9, "placebo at 240 = as read, 2F")
    close(LED["b8.pce_gap_3F.k0"]["value"], LED["cfx.pce_gap_2022m12.corrected_3F"]["value"], 1e-9, "placebo at 0 = corrected, 3F")
    close(LED["b8.pce_gap_2F.k0"]["value"], LED["cfx.pce_gap_2022m12.corrected_2F"]["value"], 1e-9, "placebo at 0 = corrected, 2F")
    for k, lab in (("k0", "nothing (correctly dated)"), ("k12", "one year"), ("k60", "five years"), ("k120", "ten years"), ("k240", "twenty years (published dating)")):
        L.append(row(lab, n1(f"b8.bai_ng_argmin.{k}", 0), n1(f"b8.pce_gap_3F.{k}", 2), n1(f"b8.pce_gap_2F.{k}", 2)))
    L += [r"\bottomrule", r"\end{tabular}"]
    write_tab("tabE2_placebo.tex", L)


def figure_E1():
    ex = "Figure E.I"
    p = get(PB, "B4_scan/values/plot")
    x = np.array(p["shift_months"])
    for wb, tag in (("IP Markets", "IPMKT"), ("IP Industries", "IPIND")):
        a = arr(p[wb]["asread"]); c = arr(p[wb]["corrected"])
        assert x[np.nanargmax(a)] == LED[f"dg.scan_{tag}_kstar.as_read"]["value"] and x[np.nanargmax(c)] == LED[f"dg.scan_{tag}_kstar.corrected"]["value"]
        close(np.nanmax(a), LED[f"dg.scan_{tag}_r2_kstar.as_read"]["value"], 1e-9, f"scan {wb} R2 at k*")
        USED.setdefault(ex, []).extend([f"dg.scan_{tag}_kstar.as_read", f"dg.scan_{tag}_kstar.corrected", f"dg.scan_{tag}_r2_kstar.as_read"])
    fig, ((a, b),) = new_fig(6.5, 1, 2, left=1.05, right=0.4, top=0.55, bottom=1.75, wsp=0.6)   # legend 3 mm further below the axis labels
    for ax, wb, t in ((a, "IP Markets", "Panel A: Markets workbook"), (b, "IP Industries", "Panel B: Industries workbook")):
        ax.plot(x, arr(p[wb]["corrected"]), **ST["corrected"])
        ax.plot(x, arr(p[wb]["asread"]), **ST["as_read"])
        ax.set_title(t); ax.set_xticks(range(-240, 241, 120)); ax.set_xlim(x[0], x[-1]); ax.set_ylim(0, 1)
        ax.set_xlabel("Shift of the workbook index (months)")
    a.set_ylabel(r"$R^2$"); b.set_yticklabels([])
    legend_below(fig, [a, b], [h("as_read"), h("corrected")], [PD, "Correctly dated"])
    save(fig, "figE1_scan.pdf")


# =============================================================== Table D.III: April 2020 and the loadings on the COVID factor
def table_D3():
    ex = "Table D.III"
    base = dict(goods="t2A.Qpcegoods", total_pce="t2A.Qpceall", services="t2A.Qpceservices", gdp="t2B.GDP", unemployment="t2B.Unemployment_rate", employment="t2B.Employment")
    order = ["goods", "total_pce", "services", "gdp", "unemployment", "employment"]
    cells = {"as_read_3F": ("as_read", "A. Published dating"), "corrected_3F": ("corrected_3F", "B. Correctly dated, three factors"),
             "corrected_2F": ("corrected_2F", "C. Correctly dated, two factors")}
    rows = [HEAD.rstrip("\n"),
            "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{4.0cm}*{6}{c}@{}}", "\\toprule",
            " & \\multicolumn{3}{c}{Monthly model} & \\multicolumn{3}{c}{Quarterly model} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
            " & Goods & Total & Services & GDP & Unempl. & Empl. \\\\", "\\midrule"]
    for k, (c, (lc, head)) in enumerate(cells.items()):
        if k: rows.append("\\addlinespace[3pt]")
        rows.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\textit{{{head}}}}} \\\\")
        rows.append("All months, as in Table II & " + " & ".join(N(f"{base[s]}.{lc}", 2, ex, APPX) for s in order) + " \\\\")
        rows.append("April 2020 down-weighted & " + " & ".join(N(f"apr.gamma.{s}.quarter_weight.{lc}", 2, ex, APPX) for s in order) + " \\\\")
        rows.append("April 2020 removed & " + " & ".join(N(f"apr.gamma.{s}.drop_april.{lc}", 2, ex, APPX) for s in order) + " \\\\")
    rows += ["\\bottomrule", "\\end{tabular}"]
    (TAB / "tabD3_april.tex").write_text("\n".join(rows) + "\n")


# =============================================================== run
if __name__ == "__main__":
    for f in (table_I, table_C3, table_II, figure_I, figure_II, table_A1, table_A2, table_B1, table_C1, table_C2, figure_C1, figure_C2,
              figure_C3, figure_C4, figure_C5, figure_C6, figure_C7, figure_C8, table_D1, table_D2, table_D3, table_E1, table_E2, figure_E1):
        f()
    status = {ex: {i: TAG[LED[i]["status"]] for i in ids} for ex, ids in USED.items()}
    ids_file = OUT / "exhibits_ids.json"
    ids_file.write_text(json.dumps(status, indent=1) + "\n")
    print(f"wrote {len(list(TAB.glob('*.tex')))} tables and {len(list(FIG.glob('*.pdf')))} figures to {OUT}")
