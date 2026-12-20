"""The core exhibits of Stock and Watson (2025), "Recovering from COVID" (BPEA, Spring 2025), rebuilt with the IP workbooks
as their code reads them ('code', 240 months late) and correctly dated ('fixed').

Run from the package root:  python3.13 -I code/core.py   ->  output/results/core.json  (scratch files in work/core/)
Stock and Watson's package is read as text and data only; code/swlib.py is imported unchanged. Keys: A0_rerun, A1_readers,
A2_appendix1, A4_nfac, A5_model_m, A10_table2B, A13_fig16, A15_andrews, A16_table3_fig15, A17_toy.
"""
import sys, json, re, time, subprocess
from pathlib import Path

T0 = time.time()
ROOT = Path(__file__).resolve().parents[1]
WORK, RES = ROOT / "work/core", ROOT / "output/results/core.json"
WORK.mkdir(parents=True, exist_ok=True)
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "code"))
import warnings
warnings.filterwarnings("ignore", message="Workbook contains no default style")
import numpy as np, pandas as pd, pymupdf
import swlib as sw

P, CAL_M, CAL_Q = sw.P, sw.CAL_M, sw.CAL_Q
PKG = sw.PKG
TXT = WORK / "sw2025_layout.txt"                                          # the paper's text, page by page (pdftotext -layout)
subprocess.run(["pdftotext", "-layout", str(sw.PDF), str(TXT)], check=True)
MSET = (P("1970-01"), P("2020-02")), (P("2020-03"), P("2024-09")), P("2020-04")
QSET = (P("1970Q1"), P("2019Q4")), (P("2020Q1"), P("2024Q3")), P("2020Q2")
DATING = {"code": "as_read", "fixed": "corrected"}
CELLS = [(d, k, s) for d in ("code", "fixed") for k in (3, 2) for s in ("theirs", "full")]
PUB, PRI, SEC = ("code", 3, "theirs"), ("fixed", 3, "theirs"), ("fixed", 2, "theirs")
THREE = {"published (as_read, 3F, theirs)": PUB, "primary corrected (corrected, 3F, theirs)": PRI,
         "second corrected (corrected, 2F, theirs)": SEC}
cname = lambda c: f"{DATING[c[0]]}_{c[1]}F_{c[2]}"
ds = lambda cal: [str(x) for x in cal]                                     # 'YYYY-MM' / 'YYYYQn'


def clean(o):
    """JSON-safe copy at full precision: numpy scalars to Python, NaN to None, tuples to lists."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def key(spec, values, validation, notes):
    return dict(spec=spec, values=values, validation=validation, notes=notes)


def compare(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = ~np.isnan(a) & ~np.isnan(b)
    return dict(corr=float(np.corrcoef(a[m], b[m])[0, 1]) if m.sum() > 2 else None,
                max_abs_gap=float(np.abs(a[m] - b[m]).max()), n=int(m.sum()))


def r1(x, nd):
    """Rounded string as a C printf would print it (both MATLAB fprintf and the published tables)."""
    s = f"{x:.{nd}f}"
    return "0." + "0" * nd if s in ("-0." + "0" * nd,) else s


def r21(x):
    """Two-step rounding: %5.2f as written to Gamma_Rslts_*.csv (Factor_Rslts_to_Spreadsheet.m:97), then one decimal, ties away from zero."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(f"{x:.2f}").quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)).replace("-0.0", "0.0")


def idx(cal, d):
    return int(np.flatnonzero(cal == P(d))[0])


R, TIMES = {}, {}
# ===================================================================================================== A0: rerun
t = time.time()
R0 = sw.main(WORK / "dating_check_rerun.json")                            # code/swlib.py main(), run again
rerun = json.load(open(WORK / "dating_check_rerun.json"))
ref = json.load(open(ROOT / "output/results/dating_check.json"))
diff = dict(n_numeric=0, max_abs=0.0, max_rel=0.0, where_max_abs=None, mismatched_other=[], missing=[])


def walk(a, b, path):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                diff["missing"].append(path + "/" + k)
            else:
                walk(a[k], b[k], path + "/" + k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diff["mismatched_other"].append(path + f" (length {len(a)} vs {len(b)})")
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        diff["n_numeric"] += 1
        d = abs(a - b)
        if d > diff["max_abs"]:
            diff["max_abs"], diff["where_max_abs"] = d, path
        diff["max_rel"] = max(diff["max_rel"], d / max(abs(b), 1e-300) if d else 0.0)
    elif a != b:
        diff["mismatched_other"].append(path)


walk(rerun, ref, "")
TIMES["A0_rerun"] = time.time() - t
ok0 = diff["max_abs"] <= 1e-9 and not diff["mismatched_other"] and not diff["missing"]
R["A0_rerun"] = key("code/swlib.py main() run again (unchanged library) against output/results/dating_check.json; "
                    "recursive comparison of every leaf",
                    dict(diff, rerun_file="work/core/dating_check_rerun.json"),
                    dict(tolerance="every numeric leaf within 1e-9 absolute; every other leaf identical", largest_gap=diff["max_abs"],
                         passed=bool(ok0)),
                    "The rerun reproduces output/results/dating_check.json leaf by leaf." if ok0 else "The rerun differs from output/results/dating_check.json; see values.")

# ===================================================================================================== panels and models
pan, panq, data_m, meta_m = {}, {}, {}, {}
for d in ("code", "fixed"):
    meta_m[d], data_m[d] = sw.monthly_dataset(d)
    pan[d] = sw.transform(meta_m[d], data_m[d], CAL_M, MSET[0], MSET[1], 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
    panq[d] = sw.quarterly_panel(d, meta_m[d], data_m[d])
meta, metaq = pan["code"]["meta"], panq["code"]["meta"]
assert meta["name"].tolist() == pan["fixed"]["meta"]["name"].tolist()
fm = {c: sw.factor_model(pan[c[0]], c[1], *MSET, tight=c[2] == "full") for c in CELLS}
fq = {c: sw.factor_model(panq[c[0]], c[1], *QSET, monthly=False, tight=c[2] == "full") for c in CELLS}


def als(X, k, rule, max_it=5000):
    """Replica of swlib.ls_factors (fac_est_ols.m) that also returns the iteration count. rule: absolute tolerance
    scale (stop when |dSSR| <= rule*nt*ns) or 'full' (|dSSR| <= 1e-12*SSR)."""
    nt, ns = X.shape
    M = ~np.isnan(X); X0 = np.where(M, X, 0.0)
    bal = X[:, M.all(0)]
    Z = bal - bal.mean(0)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    f = (Z @ Vt.T)[:, :k]
    lam = np.zeros((ns, k)); ssr = 0.0
    for it in range(1, max_it + 1):
        for i in range(ns):
            lam[i] = sw.ols(X[M[:, i], i], f[M[:, i]])
        for tt in range(nt):
            f[tt] = sw.ols(X[tt, M[tt]], lam[M[tt]])
        ssr_old, ssr = ssr, float(((X0 - f @ lam.T) ** 2 * M).sum())
        dd = abs(ssr_old - ssr)
        if (dd <= 1e-12 * ssr) if rule == "full" else (dd <= rule * nt * ns):
            return f, lam, ssr, float((X0 ** 2).sum()), int(M.sum()), nt, it, True
    return f, lam, ssr, float((X0 ** 2).sum()), int(M.sum()), nt, max_it, False


def als_fast(X, k, max_it=200000):
    """Same iteration as als() solved by batched normal equations; used for the 1e-12*SSR rule, which needs up to ~1.5e5
    iterations at k = 10."""
    nt, ns = X.shape; M = ~np.isnan(X); X0 = np.where(M, X, 0.0); Mf = M.astype(float)
    bal = X[:, M.all(0)]; Z = bal - bal.mean(0)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False); f = (Z @ Vt.T)[:, :k]
    ssr = 0.0
    for it in range(1, max_it + 1):
        G = (Mf.T @ (f[:, :, None] * f[:, None, :]).reshape(nt, k * k)).reshape(ns, k, k)
        lam = np.linalg.solve(G, (X0.T @ f)[..., None])[..., 0]
        H = (Mf @ (lam[:, :, None] * lam[:, None, :]).reshape(ns, k * k)).reshape(nt, k, k)
        f = np.linalg.solve(H, (X0 @ lam)[..., None])[..., 0]
        ssr_old, ssr = ssr, float(((X0 - f @ lam.T) ** 2 * Mf).sum())
        if abs(ssr_old - ssr) <= 1e-12 * ssr:
            return ssr, float((X0 ** 2).sum()), int(M.sum()), nt, it, True
    return ssr, float((X0 ** 2).sum()), int(M.sum()), nt, max_it, False


def est_panel(p, est):
    rows = np.asarray((p["cal"] >= est[0]) & (p["cal"] <= est[1]))
    return p["std"][rows][:, p["meta"]["Code_3"].to_numpy() == 1]


iters = {}
for c in CELLS:
    for lab, p, est in (("monthly", pan[c[0]], MSET[0]), ("quarterly", panq[c[0]], QSET[0])):
        X = est_panel(p, est)
        f_r, *_, it, conv = als(X, c[1], 1e-6 if c[2] == "theirs" else "full")
        f_s = sw.ls_factors(X, c[1], tight=c[2] == "full")[0]
        iters[f"{lab}_{cname(c)}"] = dict(iterations=it, converged_before_cap=conv, identical_to_sw_check=bool(np.array_equal(f_r, f_s)))

# ===================================================================================================== A1: readers
t = time.time()
readers = [("EarningsProductivity/EarningsProductivity_q.m", "EarningsProductivity/EarningsProductivity.xlsx"),
           ("Employment/CES.m", "Employment/CES.xlsx"), ("Employment/CPS.m", "Employment/CPS.xlsx"),
           ("FRED_MD/Fred_MD.m", "FRED_MD/Fred_MD.xlsx"), ("Housing/HousingPermitsAndStarts.m", "Housing/HousingPermitsAndStarts.xlsx"),
           ("IndustrialProduction/IP_Summary_Data.m", "IndustrialProduction/G17_Summary.xlsx"),
           ("IndustrialProduction/IP_Markets_Data.m", "IndustrialProduction/G17_Markets.xlsx"),
           ("IndustrialProduction/IP_Industries_Data.m", "IndustrialProduction/G17_Industries.xlsx"),
           ("Jolts/Jolts.m", "Jolts/Jolts.xlsx"), ("NIPA/nipa_table_1_1_3_Data.m", "NIPA/nipa_table_1_1_3.xlsx"),
           ("PCE/PCE_Data_RealQuantity_m.m", "PCE/NIPA_2_8_{4,5}.xlsx"), ("PersonalIncome/PersonalIncome.m", "PersonalIncome/PersIncome.xlsx")]
audit = {a["file"]: a for a in sw.AUDIT if a["mode"] in ("code", "both")}
rows_a1 = []
for mfile, dfile in readers:
    lines = (PKG / "Data" / mfile).read_text(errors="replace").splitlines()
    fo = [(i + 1, l.strip()) for i, l in enumerate(lines) if re.match(r"\s*First_Obs\s*=", l)]
    if mfile.startswith("Jolts"):                                         # second block reads Jolts.xlsx (first: CompositeHWI, unused)
        fo = [x for x in fo if x[0] > 30]
    m = re.search(r"\[\s*(\d{4})\s+(\d+)\s*\]", fo[0][1])
    a = audit[dfile]
    lib_first = a["first_obs"]
    txt_first = f"{int(m.group(1))}-{int(m.group(2)):02d}" if "Q" not in lib_first else f"{int(m.group(1))}Q{int(m.group(2))}"
    rows_a1.append(dict(reader=f"Data/{mfile}:{fo[0][0]}", First_Obs_in_reader=fo[0][1], data_file=dfile, first_obs_used_by_library=lib_first,
                        reader_text_equals_library=txt_first == lib_first or dfile.startswith("PCE"),
                        sheet_first_date=a["sheet_first"], offset_months=a["offset"], rows_read=a["rows"],
                        consecutive_dates=a["consecutive"], xlsread_would_trim=a["xlsread_would_trim"]))
# 240-month identity, cell by cell, on the 32 series the two readers place
g = {f: sw.grid("IndustrialProduction/" + f, "Monthly") for f in ("G17_Markets.xlsx", "G17_Industries.xlsx")}
sheet = {}
for f, gg in g.items():
    dates = [sw.period(r[0], "M") for r in gg[1:]]
    for j, nm in enumerate(gg[0][1:]):
        if nm is not None:
            sheet[str(nm).strip()] = pd.Series([sw.num(r[1 + j]) for r in gg[1:]], index=pd.PeriodIndex(dates, freq="M"))
Lc, Lf = pan["code"]["level"], pan["fixed"]["level"]
moved = [j for j in range(Lc.shape[1]) if not np.array_equal(np.isnan(Lc[:, j]), np.isnan(Lf[:, j]))
         or not np.allclose(np.nan_to_num(Lc[:, j]), np.nan_to_num(Lf[:, j]))]
cells = dict(code_cells=0, code_mismatch=0, fixed_cells=0, fixed_mismatch=0)
series32 = []
for j in moved:
    nm = meta.loc[j, "name"]; s = sheet[nm]
    c = pd.Series(Lc[:, j], index=CAL_M); fx = pd.Series(Lf[:, j], index=CAL_M)
    for lab, ser, sh in (("code", c, 240), ("fixed", fx, 0)):
        v = ser.dropna()
        refv = np.array([s.get(tt - sh, np.nan) for tt in v.index])
        cells[lab + "_cells"] += len(v); cells[lab + "_mismatch"] += int((~np.isclose(v.to_numpy(), refv, rtol=0, atol=0)).sum())
    series32.append(dict(name=nm, desc=meta.loc[j, "desc"], workbook="Markets" if meta.loc[j, "desc"].startswith("IP:Mk") else "Industries",
                         factor_series=bool(meta.loc[j, "Code_3"] == 1), outlier_flag=float(meta.loc[j, "Code_5"]),
                         sheet_first=str(s.first_valid_index()), first_in_panel_as_read=str(c.first_valid_index()),
                         first_in_panel_corrected=str(fx.first_valid_index())))
# aggregate against components: monthly growth of total IP against four sub-indexes, sheet-dated and as read (+240)
gs = sw.grid("IndustrialProduction/G17_Summary.xlsx", "Monthly")
jt = [str(x).strip() for x in gs[0][1:]].index("INDPRO")
sheet_tot = pd.Series([sw.num(r[1 + jt]) for r in gs[1:]], index=pd.PeriodIndex([sw.period(r[0], "M") for r in gs[1:]], freq="M"))
tot = np.log(sheet_tot).diff()
windows = {"1972m1-2019m12": ("1972-01", "2019-12"), "1972m2-2019m12": ("1972-02", "2019-12"),
           "1970m1-2020m2 (pre-COVID factor sample)": ("1970-01", "2020-02"), "1992m2-2019m12 (all four series observed in both datings)": ("1992-02", "2019-12")}
aggc = {}
for nm in ("IPMAN", "IPMANSICS", "IPCONGD", "IPMAT"):
    gr = np.log(sheet[nm]).diff()
    rd = gr.copy(); rd.index = rd.index + 240
    for lab, x in (("as_dated", gr), ("as_read", rd)):
        for wl, (a, b) in windows.items():
            jj = pd.concat([tot, x], axis=1, keys=["tot", "x"]).loc[a:b].dropna()
            aggc.setdefault(nm, {}).setdefault(lab, {})[wl] = dict(corr=float(jj.corr().iloc[0, 1]), n=len(jj),
                                                                  first=str(jj.index[0]), last=str(jj.index[-1]))
ip_tot = int(np.flatnonzero(meta["desc"] == "IP: Total index")[0])
for nm in ("IPMAN", "IPMANSICS"):                                        # the panel's own transformed series
    jx = int(np.flatnonzero(meta["name"] == nm)[0])
    for d in ("code", "fixed"):
        tr = pan[d]["trans"]; w = sw.smpl(CAL_M, "1972-01", "2019-12")
        x, y = tr[w, ip_tot], tr[w, jx]; mm = ~np.isnan(x) & ~np.isnan(y)
        aggc[nm][f"panel_trans_{DATING[d]}_1972m1-2019m12"] = dict(corr=float(np.corrcoef(x[mm], y[mm])[0, 1]), n=int(mm.sum()),
                                                                   first=str(CAL_M[w][mm][0]), last=str(CAL_M[w][mm][-1]))
two = [r for r in rows_a1 if r["offset_months"] != 0]
ok1 = (cells["code_cells"] == 19972 and cells["code_mismatch"] == 0 and cells["fixed_mismatch"] == 0 and len(moved) == 32
       and sorted(r["reader"].split(":")[0] for r in two) == ["Data/IndustrialProduction/IP_Industries_Data.m", "Data/IndustrialProduction/IP_Markets_Data.m"]
       and all(r["offset_months"] == -240 for r in two) and all(r["reader_text_equals_library"] for r in rows_a1))
R["A1_readers"] = key(
    "Reader audit: First_Obs read from each reader script called by CreateDataSet_Raw.m:62-124 against the first date in its sheet "
    "(Get_Fred_Data.m:5,17 place rows by position); the 32 series that move; cell-by-cell identity panel(t) = sheet(t-240) as read and "
    "sheet(t) corrected over 1959m1-2024m11; growth of INDPRO against IPMAN, IPMANSICS, IPCONGD, IPMAT",
    dict(readers=rows_a1, n_reader_scripts=len(rows_a1), misdated_readers=[r["reader"] for r in two], n_series_moved=len(moved),
         n_factor_series_moved=int(sum(s["factor_series"] for s in series32)),
         n_markets=int(sum(s["workbook"] == "Markets" for s in series32)), n_industries=int(sum(s["workbook"] == "Industries" for s in series32)),
         series=series32, shift_identity=cells, agg_component_corr=aggc,
         als_iterations=iters),
    dict(tolerance="19,972 of 19,972 as-read cells equal the sheet value 240 months earlier; corrected cells equal the sheet at the same date; "
                   "only the two IP readers offset (-240); reader text equals library setting",
         largest_gap=f"{cells['code_mismatch']} mismatching as-read cells of {cells['code_cells']}; {cells['fixed_mismatch']} corrected of {cells['fixed_cells']}",
         passed=bool(ok1)),
    "12 reader scripts are called (EarningsProductivity_q.m also reads quarterly_tfp.xlsx, checked by swlib by its first label 1947:Q2); "
    "dating_check.json lists the first 11 audit lines. The correlation 0.025 is IPMANSICS on the panel's own growth "
    "series over 1972m1-2019m12 (576 months); the correlation -0.00 is IPMAN over 1972m2-2019m12, where the as-read IPMAN exists only "
    "from 1992m2. als_iterations lists the iteration count of every model cell under each stopping rule.")
TIMES["A1_readers"] = time.time() - t

# ===================================================================================================== A2: Appendix 1
t = time.time()
pages = TXT.read_text().split("\f")
app = "\n".join(pages[79:84])                                            # PDF pp. 80-84
pat = re.compile(r"^[ \t]*(\S+)[ \t]+(.+?)[ \t]+(\d{4}):([MQ])(\d+)-(\d{4}):([MQ])(\d+)[ \t]+(\d)[ \t]+(Y[ \t]+)?(\d)[ \t]*$", re.M)
printed = {}
for mt in pat.finditer(app):
    printed[(mt.group(1), mt.group(4))] = dict(first=(int(mt.group(3)), int(mt.group(5))), last=(int(mt.group(6)), int(mt.group(8))),
                                               trans=int(mt.group(9)), factor=mt.group(10) is not None, outlier=int(mt.group(11)))
n_q = None
spans, a2 = {}, {}
for d in ("code", "fixed"):
    mq_all, dq_all = sw.quarterly_dataset(d, meta_m[d], data_m[d])
    nq = int(mq_all["category"].isin(["NIPA Real", "Productivity"]).sum()); n_q = nq
    stored = [("M", meta_m[d].loc[i], data_m[d][i], CAL_M) for i in range(len(meta_m[d]))] + \
             [("Q", mq_all.loc[i], dq_all[i], CAL_Q) for i in range(nq)]
    mism, n = [], 0
    for fr, mrow, col, cal in stored:
        k_ = (mrow["name"], fr)
        v = col.to_numpy(float); ok = np.flatnonzero(~np.isnan(v))
        sp = ((cal[ok[0]].year, cal[ok[0]].month if fr == "M" else cal[ok[0]].quarter),
              (cal[ok[-1]].year, cal[ok[-1]].month if fr == "M" else cal[ok[-1]].quarter))
        spans.setdefault(d, {})[f"{k_[0]}:{fr}"] = [f"{sp[0][0]}:{fr}{sp[0][1]}", f"{sp[1][0]}:{fr}{sp[1][1]}"]
        if k_ not in printed:
            continue
        n += 1
        pr = printed[k_]
        same = (sp == (pr["first"], pr["last"]) and int(mrow["Code_2"]) == pr["trans"] and (mrow["Code_3"] == 1) == pr["factor"]
                and int(mrow["Code_5"]) == pr["outlier"])
        if not same:
            mism.append(dict(name=k_[0], freq=fr, stored=spans[d][f"{k_[0]}:{fr}"],
                             printed=[f"{pr['first'][0]}:{fr}{pr['first'][1]}", f"{pr['last'][0]}:{fr}{pr['last'][1]}"]))
    a2[d] = dict(n_compared=n, n_mismatch=len(mism), mismatches=mism, n_stored=len(stored))
unparsed = sorted(k for k in spans["code"] if tuple(k.split(":")) not in printed)
R["A2_appendix1"] = key(
    "Appendix 1 (PDF pp. 80-84, layout text) sample spans, transformation, factor and outlier codes against the first and last stored "
    "observation of each series (Data_Appendix_1.m:94-101), as read and corrected",
    dict(as_read=a2["code"], corrected=a2["fixed"], n_printed_rows_parsed=len(printed), stored_series_not_parsed=unparsed),
    dict(tolerance="every printed row equals the as-read span and codes", largest_gap=f"{a2['code']['n_mismatch']} mismatches as read "
         f"of {a2['code']['n_compared']}; {a2['fixed']['n_mismatch']} corrected", passed=bool(a2["code"]["n_compared"] >= 147 and a2["code"]["n_mismatch"] == 0
                                                                                   and not unparsed)),
    "All 151 rows (128 monthly, 23 quarterly) parse; an earlier count of 147 came from a pattern that let a category header "
    "(Jolts, Sales, Misc, Productivity) take the place of the first series below it. Codes compared: span, transformation, factor flag, outlier flag.")
TIMES["A2_appendix1"] = time.time() - t

# ===================================================================================================== A4: number of factors
t = time.time()
nf = {}
for d in ("code", "fixed"):
    X = est_panel(pan[d], MSET[0])
    out = {}
    for rule, lab in ((1e-6, "als_loose_1e-6"), (1e-8, "als_tol_1e-8"), ("full", "als_full")):
        rows = []
        for k in range(1, 11):
            if rule == "full":
                ssr, tss, nobs, nt, it, conv = als_fast(X, k)
            else:
                f_, lam_, ssr, tss, nobs, nt, it, conv = als(X, k, rule, max_it=20000)
            nbar = nobs / nt
            rows.append(dict(k=k, trace_r2=1 - ssr / tss, bai_ng=float(np.log(ssr / nobs) + k * np.log(min(nbar, nt)) * (nbar + nt) / nobs),
                             ssr=ssr, iterations=it, converged=conv))
        out[lab] = rows
    # balanced principal components (exact least squares on a balanced panel: uncentered SVD)
    def pcs(Xb, restd=False):
        if restd:
            Xb = (Xb - Xb.mean(0)) / Xb.std(0, ddof=1)
        s2 = np.linalg.svd(Xb, compute_uv=False) ** 2
        nt_, ns_ = Xb.shape; nobs = nt_ * ns_
        return [dict(k=k, trace_r2=float(s2[:k].sum() / s2.sum()),
                     bai_ng=float(np.log(s2[k:].sum() / nobs) + k * np.log(min(ns_, nt_)) * (ns_ + nt_) / nobs)) for k in range(1, 11)], [nt_, ns_]
    full_cols = ~np.isnan(X).any(0)
    out["pca_series_balanced"], dims_s = pcs(X[:, full_cols])
    rows_tb = (sw.smpl(CAL_M, "1970-01", "2020-02") & ~np.isnan(pan["code"]["std"][:, meta["Code_3"] == 1]).any(1)
               & ~np.isnan(pan["fixed"]["std"][:, meta["Code_3"] == 1]).any(1))
    Xt = pan[d]["std"][rows_tb][:, meta["Code_3"].to_numpy() == 1]
    out["pca_time_balanced"], dims_t = pcs(Xt)
    out["pca_time_balanced_restandardized"], _ = pcs(Xt, True)
    for lab in list(out):
        bn = [r["bai_ng"] for r in out[lab]]; am = int(np.argmin(bn))
        out[lab] = dict(rows=out[lab], argmin=am + 1, gap_next=[float(bn[j] - bn[am]) for j in range(10)])
    out["pca_series_balanced"]["panel"] = dict(T=dims_s[0], N=dims_s[1], window="1970m1-2020m2",
                                               series_dropped=meta.loc[meta["Code_3"] == 1, "name"].to_numpy()[~full_cols].tolist())
    out["pca_time_balanced"]["panel"] = dict(T=dims_t[0], N=dims_t[1], window=f"{CAL_M[rows_tb][0]}..{CAL_M[rows_tb][-1]}")
    out["sw_check_n_factor_stats_full"] = R0["factors"]["nfac_" + d]
    out["als_full_vs_sw_check_k1_8_max_abs_trace_r2"] = float(max(abs(a["trace_r2"] - b["trace_r2"]) for a, b in
                                                              zip(out["als_full"]["rows"][:8], R0["factors"]["nfac_" + d][:8])))
    nf[DATING[d]] = out
tr = nf["as_read"]["als_tol_1e-8"]["rows"]
pub4 = dict(trace_r2_k1="0.13", trace_r2_k3="0.25")
ok4 = r1(tr[0]["trace_r2"], 2) == "0.13" and r1(tr[2]["trace_r2"], 2) == "0.25"
gap4 = max(abs(tr[0]["trace_r2"] - 0.13), abs(tr[2]["trace_r2"] - 0.25))
R["A4_nfac"] = key(
    "Trace R2 (1 - SSR/TSS, uncentered) and Bai-Ng ICp penalty (bai_ng.m:8-9) for k = 1..10 on the 77 Code_3 = 1 series, 1970m1-2020m2 "
    "(Number_of_Factor_Statistics.m:10-22); alternating least squares stopped at |dSSR| <= 1e-6*nt*ns (fac_est_ols.m:3), 1e-8*nt*ns "
    "(Number_of_Factor_Statistics.m:11), or 1e-12*SSR; principal components on the series-balanced panel and on the time-balanced window",
    nf,
    dict(tolerance="as read, ALS at 1e-8: trace R2 for k = 1 and k = 3 print as 0.13 and 0.25", largest_gap=gap4, passed=bool(ok4),
         as_read=dict(k1=tr[0]["trace_r2"], k3=tr[2]["trace_r2"]), printed=pub4),
    "factor_estimation_ls is missing from the package; the ALS replica mirrors fac_est_ols.m and is checked bit for bit against "
    "swlib.ls_factors on the model cells (A1 values.als_iterations). The 1e-12*SSR rule runs the same iteration through batched normal "
    "equations with a cap of 200,000 iterations; sw_check_n_factor_stats_full is the library's own run of that rule, capped at 5,000. The est_nfac_bn.m header reads the tolerance as tol/(nt*ns); "
    "the 1e-12*SSR rule covers that reading. Bai-Ng uses nbar = nobs/nt for the unbalanced panel and N for the balanced ones. The "
    "restandardized time-balanced variant reproduces the first computation (bai_ng_icp2).")
TIMES["A4_nfac"] = time.time() - t

# ===================================================================================================== A5: monthly model
t = time.time()
rows2a = ["Qpceall", "Qpcegoods", "Qpcegdsdur", "Qpcegdsdurmotorveh", "Qpcegdsdurfurn", "Qpcegdsdurrecgoods", "Qpcegdsdurother",
          "Qpcegdsnd", "Qpcegdsndfood", "Qpcegdsndclothes", "Qpcegdsndenergy", "Qpcegdsndother", "Qpceservices", "Qpceserhealth",
          "Qpcesertrans", "Qpceserrec", "Qpceserfoodacc", "Qpceserfin", "Qpceserhousxenergy", "Qpceserhousenergy", "Qpceserother", "Qpcenpish"]
print2a = [-3.4, 7.9, 10.0, 6.6, 12.6, 16.2, -4.9, 0.1, -4.2, -10.7, -13.9, 15.1, -30.1, -60.4, -14.8, -34.6, -40.3, 0.3, 21.6, -5.9, -3.9, 11.5]
ia = [int(np.flatnonzero(meta["name"] == r)[0]) for r in rows2a]
win = sw.smpl(CAL_M, "1970-01", "2024-09"); pre, post = fm[PUB]["pre"], fm[PUB]["post"]
ip19 = np.flatnonzero((meta["category"] == "Industrial Production") & (meta["Code_3"] == 1))


def r2_on(y, X, rows):
    X = np.column_stack([np.ones(len(y)), X]); m = rows & ~np.isnan(X).any(1) & ~np.isnan(y)
    e = y[m] - X[m] @ sw.ols(y[m], X[m])
    return dict(r2=float(1 - (e ** 2).sum() / ((y[m] - y[m].mean()) ** 2).sum()), n=int(m.sum()), first=str(CAL_M[m][0]), last=str(CAL_M[m][-1]))


cellv = {}
for c in CELLS:
    f = fm[c]
    cellv[cname(c)] = dict(
        F=f["F"][win].tolist(), C=f["g"][post].tolist(), Lambda=f["lam"].tolist(), Gamma=f["Gam"].tolist(),
        table2A=[float(f["Gam"][i]) for i in ia], r2_covid_F=float(f["r2_f"]), r2_covid_FC=float(f["r2_fg"]),
        F3_on_19_shifted=r2_on(f["F"][:, 2], pan[c[0]]["std"][:, ip19], pre) if c[1] == 3 else None,
        spread_weight=float(-(f["Gam"][ia[12]] / f["Gam"][ia[1]]) * (pan[c[0]]["sdev"][ia[1]] / pan[c[0]]["sdev"][ia[12]])))
corrs = {}
for k_ in (3, 2):
    for s in ("theirs", "full"):
        a, b = fm[("code", k_, s)], fm[("fixed", k_, s)]
        corrs[f"{k_}F_{s}"] = dict(C=float(np.corrcoef(a["g"][post], b["g"][post])[0, 1]),
                                    F_pre=[float(np.corrcoef(a["F"][pre, j], b["F"][pre, j])[0, 1]) for j in range(k_)],
                                    F_post=[float(np.corrcoef(a["F"][post, j], b["F"][post, j])[0, 1]) for j in range(k_)])
corrs["C_published_vs_corrected_2F"] = float(np.corrcoef(fm[PUB]["g"][post], fm[SEC]["g"][post])[0, 1])
corrs["C_published_vs_published_full"] = float(np.corrcoef(fm[PUB]["g"][post], fm[("code", 3, "full")]["g"][post])[0, 1])
# saved factors (STATA/data/Factors_Monthly.xlsx, 5 decimals) against the published cell
gx = [r for r in sw.grid("../STATA/data/Factors_Monthly.xlsx")[1:] if r[0] is not None]
sav = np.array([[sw.num(v) for v in r[2:6]] for r in gx]); scal = pd.PeriodIndex([pd.Period(year=int(r[0]), month=int(r[1]), freq="M") for r in gx])
ours = np.column_stack([fm[PUB]["F"], fm[PUB]["g"]])[[idx(CAL_M, str(p_)) for p_ in scal]]
gap_sav = np.abs(ours - sav).max(0)
gap2a = max(abs(v - p_) for v, p_ in zip(cellv[cname(PUB)]["table2A"], print2a))
ok2a = [r1(v, 1) == r1(p_, 1) for v, p_ in zip(cellv[cname(PUB)]["table2A"], print2a)]
ok2a2 = [r21(v) == r1(p_, 1) for v, p_ in zip(cellv[cname(PUB)]["table2A"], print2a)]
ok5 = all(ok2a2) and gap_sav.max() <= 5e-6 + 1e-12
lines5 = {}
for j, nmF in enumerate(["F1", "F2", "F3"]):
    lines5[nmF] = dict(dates=ds(CAL_M[win]), as_read=fm[PUB]["F"][win, j], corrected_3F=fm[PRI]["F"][win, j],
                       corrected_2F=fm[SEC]["F"][win, j] if j < 2 else None,
                       compare_as_read_vs_corrected_3F=compare(fm[PUB]["F"][win, j], fm[PRI]["F"][win, j]),
                       compare_as_read_vs_corrected_2F=compare(fm[PUB]["F"][win, j], fm[SEC]["F"][win, j]) if j < 2 else None)
lines5["C"] = dict(dates=ds(CAL_M[post]), as_read=fm[PUB]["g"][post], corrected_3F=fm[PRI]["g"][post], corrected_2F=fm[SEC]["g"][post],
                   compare_as_read_vs_corrected_3F=compare(fm[PUB]["g"][post], fm[PRI]["g"][post]),
                   compare_as_read_vs_corrected_2F=compare(fm[PUB]["g"][post], fm[SEC]["g"][post]))
R["A5_model_m"] = key(
    "Monthly model for the grid {as read, corrected} x {3F, 2F} x {theirs: fac_est_ols.m:3, full: 1e-12*SSR}: F (In_Sample_Rslt.m:12-67, "
    "OOS_Sample_Rslt.m:23-31), Lambda, C (first eigenvector, OOS_Sample_Rslt.m:34-42, C = 1 in 2020m4 :103-109), Gamma (:44-51); Table 2A; "
    "correlations across datings; R2 of F3 on the 19 shifted series with a constant over the pre-COVID rows where all are observed",
    dict(series_names=meta["name"].tolist(), series_desc=meta["desc"].tolist(), F_dates=ds(CAL_M[win]), C_dates=ds(CAL_M[post]),
         table2A_rows=rows2a, table2A_printed=print2a, cells=cellv,
         table2A_three_cells={lab: cellv[cname(c)]["table2A"] for lab, c in THREE.items()}, correlations_across_datings=corrs,
         saved_factors_check=dict(columns=["ffac1", "ffac2", "ffac3", "cfac"], max_abs_gap=gap_sav.tolist(), n_months=len(scal)),
         plot_lines=lines5),
    dict(tolerance="published cell: 22 Table 2A entries round (one decimal) to the print; F1-F3 and C equal STATA/data/Factors_Monthly.xlsx within 5e-6",
         largest_gap=dict(table2A_max_abs=gap2a, entries_rounding_to_print_directly=int(sum(ok2a)), entries_rounding_to_print_via_csv=int(sum(ok2a2)),
                          not_direct=[rows2a[i] for i, o in enumerate(ok2a) if not o], saved_factors=float(gap_sav.max())), passed=bool(ok5),
         rule="an entry passes when its two-decimal value as written by Factor_Rslts_to_Spreadsheet.m:97 rounds (ties away from zero) to the print"),
    "F3 orthogonalized to F1, F2 only with three factors (In_Sample_Rslt.m:59-67); with two factors the normalization uses CES total nonfarm "
    "and real PCE. Lambda and Gamma are in the order of series_names. F covers 1970m1-2024m9 (in-sample to 2020m2, cross-section "
    "regressions after); C covers 2020m3-2024m9 and is zero before. spread_weight = -(Gamma_services/Gamma_goods)(sd_goods/sd_services), the 13.5 of p. 323. "
    "Food at home is -4.147: -4.15 in the package's two-decimal CSV and -4.2 in the table; rounded once it would print -4.1.")
TIMES["A5_model_m"] = time.time() - t

# ===================================================================================================== A10: quarterly Table 2B
t = time.time()
rows2b = ["Gross domestic product", "CES: Total Nonfarm", "Nonfarm Business Sector: Labor Productivity (Output per Hour) for All Workers",
          "CPS: Unemployment Rate", "CPS: LFPR"]
print2b = [3.5, -3.9, 6.1, 8.4, -7.9]
ib = [int(np.flatnonzero(metaq["desc"].str.strip() == n_)[0]) for n_ in rows2b]
tq1 = idx(CAL_Q, "2020Q1"); postq = fq[PUB]["post"]
qv = {}
for c in CELLS:
    f = fq[c]
    qv[cname(c)] = dict(table2B_2020Q2=[float(f["Gam"][i]) for i in ib], table2B_2020Q1=[float(f["Gam"][i] * f["g"][tq1]) for i in ib],
                        C_2020Q1_when_2020Q2_is_1=float(f["g"][tq1]), C=f["g"][postq].tolist(), Gamma=f["Gam"].tolist())
qcorr = {f"{k_}F_{s}": float(np.corrcoef(fq[("code", k_, s)]["g"][postq], fq[("fixed", k_, s)]["g"][postq])[0, 1]) for k_ in (3, 2) for s in ("theirs", "full")}
ok2b = [r1(v, 1) == r1(p_, 1) for v, p_ in zip(qv[cname(PUB)]["table2B_2020Q2"], print2b)]
ok2b2 = [r21(v) == r1(p_, 1) for v, p_ in zip(qv[cname(PUB)]["table2B_2020Q2"], print2b)]
R["A10_table2B"] = key(
    "Quarterly model (Factor_Model_quarterly.m; panel of Read_and_transform_data_q.m, 1970Q1-2019Q4 and 2020Q1-2024Q3) for the grid; Table 2B "
    "Gamma for GDP, employment, productivity, unemployment, participation, with C = 1 in 2020Q2 as coded (OOS_Sample_Rslt.m:110-116) and "
    "renormalized to C = 1 in 2020Q1 as the note says",
    dict(rows=rows2b, printed=print2b, quarterly_series_names=metaq["name"].tolist(), C_dates=ds(CAL_Q[postq]), cells=qv,
         three_cells={lab: dict(q2=qv[cname(c)]["table2B_2020Q2"], q1=qv[cname(c)]["table2B_2020Q1"]) for lab, c in THREE.items()},
         corr_C_quarterly_across_datings=qcorr),
    dict(tolerance="published cell, 2020Q2 normalization: 5 entries round (one decimal) to the print",
         largest_gap=float(max(abs(v - p_) for v, p_ in zip(qv[cname(PUB)]["table2B_2020Q2"], print2b))), passed=bool(all(ok2b2)),
         entries_rounding_to_print_directly=int(sum(ok2b)), entries_rounding_to_print_via_csv=int(sum(ok2b2)),
         not_direct=[rows2b[i] for i, o in enumerate(ok2b) if not o],
         rule="an entry passes when its two-decimal value as written by Factor_Rslts_to_Spreadsheet.m:97 rounds (ties away from zero) to the print"),
    "The 2020Q1 version is the 2020Q2 Gamma times C(2020Q1); the print matches 2020Q2 (variable t_2020q1 picks quarter 2). GDP is 3.4496: "
    "3.45 in the package's CSV, 3.5 in the table; rounded once it would print 3.4.")
TIMES["A10_table2B"] = time.time() - t

# ===================================================================================================== A13: Figure 16 and the counterfactual
t = time.time()
cfr = {c: sw.counterfactual(pan[c[0]], fm[c], CAL_M) for c in CELLS}
p16 = sw.published_fig16()
d16 = ds(pd.period_range("2021-01", "2022-12", freq="M"))


def first_at_or_below(path, lev=5.0):
    i = next((i for i, v in enumerate(path) if v <= lev), None)
    if i is None:
        return None, None
    frac = i - 1 + (path[i - 1] - lev) / (path[i - 1] - path[i]) if i > 0 else float(i)
    return i, frac


cv = {}
for c in CELLS:
    o = cfr[c]
    pce_gap = [100 * (a - b) for a, b in zip(o["pce"]["data"], o["pce"]["cf"])]
    ur, urc = o["ur"]["data"], o["ur"]["cf"]
    ia5, fa5 = first_at_or_below(ur); ic5, fc5 = first_at_or_below(urc)
    cv[cname(c)] = dict(
        paths={k_: dict(data=o[k_]["data"], cf=o[k_]["cf"]) for k_ in ("pce", "goods", "services", "ur")},
        pce_gap_pct=pce_gap, goods_gap_pct=[100 * (a - b) for a, b in zip(o["goods"]["data"], o["goods"]["cf"])],
        services_gap_pct=[100 * (a - b) for a, b in zip(o["services"]["data"], o["services"]["cf"])],
        pce_gap_2021m12=pce_gap[11], pce_gap_2022m12=pce_gap[23],
        ur_decline_rate_data=-o["ur_rate_actual"], ur_decline_rate_cf=-o["ur_rate_cf"],
        ur_first_month_at_or_below_5=dict(data=d16[ia5] if ia5 is not None else None, cf=d16[ic5] if ic5 is not None else None),
        months_sooner_to_5pct=(ic5 - ia5) if (ia5 is not None and ic5 is not None) else None,
        months_sooner_to_5pct_interpolated=(fc5 - fa5) if (fa5 is not None and fc5 is not None) else None,
        ur_gap_points=[b - a for a, b in zip(ur, urc)], ur_gap_points_2021m12=urc[11] - ur[11], ur_gap_points_2022m12=urc[23] - ur[23],
        bvec=o["sigma_ratio_bvec"])
pdfgap = {k_: dict(data=float(np.abs(np.array(cfr[PUB][k_]["data"]) - p16[k_]["data"]).max()),
                   cf=float(np.abs(np.array(cfr[PUB][k_]["cf"]) - p16[k_]["cf"]).max())) for k_ in p16}
pv = cv[cname(PUB)]
checks13 = dict(pdf_paths=max(max(v.values()) for v in pdfgap.values()) <= 5e-5, pce_5_3=r1(pv["pce_gap_2022m12"], 1) == "5.3",
                ur_cf_0_37=r1(pv["ur_decline_rate_cf"], 2) == "0.37", ur_data_0_53=r1(pv["ur_decline_rate_data"], 2) == "0.53",
                about_two_months=pv["months_sooner_to_5pct"] == 2)
lines16 = {}
for k_ in ("pce", "goods", "services", "ur"):
    for lt in ("data", "cf"):
        a, b, cc = np.array(cfr[PUB][k_][lt]), np.array(cfr[PRI][k_][lt]), np.array(cfr[SEC][k_][lt])
        lines16[f"{k_}_{lt}"] = dict(dates=d16, published_pdf=p16[k_][lt], as_read=a, corrected_3F=b, corrected_2F=cc,
                                     compare_as_read_vs_corrected_3F=compare(a, b), compare_as_read_vs_corrected_2F=compare(a, cc))
for gk in ("pce_gap_pct", "ur_gap_points"):
    lines16[gk] = dict(dates=d16, published_pdf=([100 * (a - b) for a, b in zip(p16["pce"]["data"], p16["pce"]["cf"])] if gk == "pce_gap_pct"
                                                 else [b - a for a, b in zip(p16["ur"]["data"], p16["ur"]["cf"])]),
                       as_read=pv[gk], corrected_3F=cv[cname(PRI)][gk], corrected_2F=cv[cname(SEC)][gk],
                       compare_as_read_vs_corrected_3F=compare(pv[gk], cv[cname(PRI)][gk]),
                       compare_as_read_vs_corrected_2F=compare(pv[gk], cv[cname(SEC)][gk]))
headline = {lab: {k_: cv[cname(c)][k_] for k_ in ("pce_gap_2021m12", "pce_gap_2022m12", "ur_decline_rate_data", "ur_decline_rate_cf",
                                                    "ur_first_month_at_or_below_5", "months_sooner_to_5pct", "months_sooner_to_5pct_interpolated",
                                                    "ur_gap_points_2021m12", "ur_gap_points_2022m12")} for lab, c in THREE.items()}
R["A13_fig16"] = key(
    "Counterfactual of VAR_Ftilde_CounterFactual.m:32-96 with decompose_f_and_g.m: VAR(6) without constant on F^F, 1985m1-2020m2; "
    "PCE-factor shock (projection b_vec = Sigma(:,2)/Sigma(2,2), :52) removed in 2021m1-m3; plotted lines cumsum(Std*sd) from the 2020m12 "
    "(log) level, 2021m1-2022m12 (:141-160); unemployment decline (12/9)ln(u(2021m12)/u(2021m3)) (:187-188), grid of cells",
    dict(dates=d16, cells=cv, three_cells=headline, plot_lines=lines16, published_cell_vs_pdf_paths=pdfgap,
         published_pce_gap_2022m12_from_pdf=100 * (p16["pce"]["data"][-1] - p16["pce"]["cf"][-1])),
    dict(tolerance="published cell: 8 lines within 5e-5 of the PDF paths; 5.3, 0.37, 0.53 round to the print; 'approximately two months' = 2",
         largest_gap=float(max(max(v.values()) for v in pdfgap.values())), checks=checks13, passed=bool(all(checks13.values()))),
    "Gaps: PCE = 100(data - counterfactual) in log points; unemployment = counterfactual - data in percentage points. Months to 5 percent: "
    "first plotted month at or below 5.0, and the linearly interpolated crossing. The data lines are cumulated detrended growth "
    "(code_map (f) item 4) and are identical in every cell; only the counterfactual moves.")
TIMES["A13_fig16"] = time.time() - t

# ===================================================================================================== A15: Andrews
t = time.time()
anv = {}
for c in CELLS:
    a = sw.andrews_all(pan[c[0]], fm[c], CAL_M)
    pvv = np.array(a["p"])
    anv[cname(c)] = dict(rej05=a["rej05"], rej10=a["rej10"], pct_5_25_50_75_95=a["pct"], p=a["p"],
                         rejected05=[[meta.loc[i, "desc"], float(p_)] for i, p_ in enumerate(pvv) if p_ < 0.05],
                         rejected10=[[meta.loc[i, "desc"], float(p_)] for i, p_ in enumerate(pvv) if p_ < 0.10])
pa = anv[cname(PUB)]
print_names = ["CES: SE: Information", "CES: GO: ST: nonEducation", "CPS: Unemployed", "HO: PE: Northeast", "PCE: Q Health care"]
print_p = ["0.04", "<0.01", "0.05", "0.01", "0.04"]; print_pct = ["0.07", "0.33", "0.62", "0.79", "0.96"]
norm = lambda s: re.sub(r"\s+", " ", s).strip()
got = {norm(n_): p_ for n_, p_ in pa["rejected05"]}
p_ok = [norm(n_) in got and ((r1(got[norm(n_)], 2) == pp) if not pp.startswith("<") else got[norm(n_)] < 0.01) for n_, pp in zip(print_names, print_p)]
checks15 = dict(rej05=pa["rej05"] == 5, rej10=pa["rej10"] == 11, names=sorted(got) == sorted(map(norm, print_names)) and all(p_ok),
                percentiles=[r1(v, 2) for v in pa["pct_5_25_50_75_95"]] == print_pct)
R["A15_andrews"] = key(
    "Andrews end-of-sample test of Lambda for all 128 series (lambda_eos_andrews_test.m:41-69, andrews_eos.m): regressors the first three "
    "C-cleaned factors (two with 2F; cleaning on eps^C lags 0-4 over 2020m3-2023m2), base 1985m1-2020m2, test window 2023m3-2024m9; "
    "percentiles with MATLAB prctile (hazen); grid of cells",
    dict(series_desc=meta["desc"].tolist(), cells=anv,
         three_cells={lab: {k_: anv[cname(c)][k_] for k_ in ("rej05", "rej10", "pct_5_25_50_75_95", "rejected05")} for lab, c in THREE.items()},
         printed=dict(rej05=5, rej10=11, names=print_names, p=print_p, pct=print_pct)),
    dict(tolerance="published cell: counts exact; percentiles at two decimals; the five names and their printed p-values",
         largest_gap=float(max(abs(v - float(p_)) for v, p_ in zip(pa["pct_5_25_50_75_95"], print_pct))), checks=checks15,
         passed=bool(all(checks15.values()))),
    "13 of 128 rejections are expected by chance at 10 percent.")
TIMES["A15_andrews"] = time.time() - t

# ===================================================================================================== A16: Table 3 and Figure 15
t = time.time()
t3rows = [("GDP", "Gross domestic product", [3.49, 2.49, 2.42, 2.51]),
          ("Nonfarm business sector: labor productivity", "Nonfarm Business Sector: Labor Productivity (Output per Hour) for All Workers", [1.96, 2.02, 1.68, 1.67]),
          ("CES: total nonfarm", "CES: Total Nonfarm", [2.33, 1.11, 1.32, 1.43]), ("CES: goods producing", "CES: Goods Producing", [0.70, -0.44, 0.95, 1.09]),
          ("CES: GD manufacturing", "CES: GD: Manufacturing", [0.84, -0.92, 0.42, 0.47]),
          ("CES: private service producing", "CES: Private Service Producing", [3.10, 1.68, 1.64, 1.63]),
          ("CES: SE wholesale trade", "CES: SE:Wholesale Trade", [2.28, 0.39, 0.49, 1.03]), ("CES: SE retail trade", "CES: SE: Retail Trade", [2.88, 0.56, 0.18, 0.33]),
          ("CES: SE professional and business services", "CES: SE: Prof and Bus Services", [3.58, 2.31, 1.94, 1.71]),
          ("CES: government", "CES: Government", [2.54, 0.78, 0.51, 0.92]),
          ("PCE: Total", "PCE: Q Personal consumption expenditures (PCE)", [3.67, 2.69, 2.42, 2.73]), ("PCE: Q goods", "PCE: Q Goods", [3.40, 3.26, 3.35, 3.30]),
          ("PCE: Q durable goods", "PCE: Q   Durable goods", [5.21, 5.20, 5.27, 4.89]), ("PCE: Q nondurable goods", "PCE: Q   Nondurable goods", [2.62, 2.21, 2.40, 2.49]),
          ("PCE: Q services", "PCE: Q Services", [3.93, 2.40, 1.97, 2.47]), ("IP: Total index", "IP: Total index", [3.18, 1.67, 0.56, 0.49]),
          ("IP: Consumer goods", "IP:Mk: Consumer goods", [4.75, 2.27, 2.79, 1.53]), ("IP: Materials", "IP:Mk: Materials", [5.22, 2.74, 5.05, 2.68]),
          ("IP: Manufacturing", "IP:Ind: Manufacturing SIC", [5.17, 3.14, 4.94, 2.55]),
          ("Gross private domestic investment", "Gross private domestic investment", [3.89, 3.57, 3.50, 3.41]),
          ("Government consumption expenditures and gross investment", "Government consumption expenditures and gross investment", [2.64, 1.27, 1.54, 1.87]),
          ("Personal income", "Personal Income real", [3.71, 2.62, 2.62, 2.30]),
          ("Personal income excluding transfers", "Real Personal Income Excluding Transfers", [3.49, 2.41, 2.59, 2.31])]
tabs = {d: sw.trend_table(panq[d]) for d in ("code", "fixed")}
t3, n_ok, gap3, bad3 = [], 0, 0.0, []
for lab, desc, pr in t3rows:
    rr = {d: next(r for r in tabs[d] if r["desc"].strip() == desc) for d in ("code", "fixed")}
    va, vc = rr["code"]["avg"] + rr["code"]["smooth"], rr["fixed"]["avg"] + rr["fixed"]["smooth"]
    okr = [r1(v, 2) == r1(p_, 2) for v, p_ in zip(va, pr)]
    n_ok += sum(okr); gap3 = max(gap3, max(abs(v - p_) for v, p_ in zip(va, pr)))
    if not all(okr):
        bad3.append(lab)
    t3.append(dict(row=lab, series=desc, name=rr["code"]["name"], printed=pr, as_read=va, corrected=vc,
                   changed=bool(not np.allclose(va, vc, rtol=0, atol=0))))
pdf = pymupdf.open(sw.PDF); pg = pdf[37]


def pub15(panel):
    if panel == "C":
        return sw.published_fig15c()
    if panel == "A":
        xm = sw.tick_map(pg, "x", 192.066, 80, 200, [0, 2, 4, 6, 8]); ym = sw.tick_map(pg, "y", 64.478, 110, 185, [8, 6, 4, 2, 0]); xr = (80, 210)
    else:
        xm = sw.tick_map(pg, "x", 192.066, 240, 360, [-1, 0, 1, 2, 3]); ym = sw.tick_map(pg, "y", 227.889, 110, 185, [3, 2, 1, 0, -1]); xr = (240, 372)
    pts = []
    for d_ in pg.get_drawings():
        r = d_["rect"]
        if d_["type"] == "f" and len(d_["items"]) == 4 and xr[0] < (r.x0 + r.x1) / 2 < xr[1] and 100 < (r.y0 + r.y1) / 2 < 195:
            pts.append((float(xm((r.x0 + r.x1) / 2)), float(ym((r.y0 + r.y1) / 2))))
    return np.array(sorted(pts))


f15, gap15 = {}, {}
for panel, cat in (("A", "PCE Real Quantities"), ("B", "Employment CES"), ("C", "Industrial Production")):
    pub = pub15(panel)
    ent = dict(published_pdf=pub.tolist())
    for d in ("code", "fixed"):
        sel = [r for r in tabs[d] if r["category"] == cat and r["icode"] == 1 and r["code"] == 5]
        pts = np.array([r["smooth"] for r in sel])
        sl, ic = np.polyfit(pts[:, 0], pts[:, 1], 1)
        ent[DATING[d]] = dict(names=[r["name"] for r in sel], x_2019Q4=pts[:, 0].tolist(), y_2024Q3=pts[:, 1].tolist(), slope=float(sl),
                              intercept=float(ic), corr=float(np.corrcoef(pts[:, 0], pts[:, 1])[0, 1]), n=len(sel))
    mine = np.array(sorted(zip(ent["as_read"]["x_2019Q4"], ent["as_read"]["y_2024Q3"])))
    nn = float(max(np.abs(mine - q).sum(1).min() for q in pub)) if len(pub) else None
    gap15[panel] = dict(n_published=len(pub), n_rebuilt=len(mine),
                        max_abs_sorted=float(np.abs(pub - mine).max()) if len(pub) == len(mine) else None, max_nearest_L1=nn)
    pub_sl = float(np.polyfit(pub[:, 0], pub[:, 1], 1)[0])
    ent["published_pdf_slope"] = pub_sl
    ent["compare_as_read_vs_corrected"] = dict(slope_change=ent["corrected"]["slope"] - ent["as_read"]["slope"],
                                               **compare(ent["as_read"]["y_2024Q3"], ent["corrected"]["y_2024Q3"]),
                                               x=compare(ent["as_read"]["x_2019Q4"], ent["corrected"]["x_2019Q4"]))
    f15[panel] = ent
ok16 = n_ok == 92 and all(g_["max_abs_sorted"] is not None and g_["max_abs_sorted"] <= 1e-3 for g_ in gap15.values())
R["A16_table3_fig15"] = key(
    "Trend_Change_AndScatter.m:22-108 on the quarterly panel: average growth 1960Q1-1989Q4 and 1989Q4-2019Q4 from outlier-adjusted levels, "
    "one-sided exponential smoothing (0.95) at 2019Q4 and 2024Q3, all 23 printed rows of Table 3 (p. 333); Figure 15 panels A-C "
    "(category & Code_3 = 1 & trans 5) with OLS slope, as read and corrected; published markers read from the PDF paths (p. 334)",
    dict(table3=t3, columns=["1960-1989", "1990-2019", "2019:Q4", "2024:Q3 (printed header 2023:Q3)"], fig15=f15, fig15_vs_pdf=gap15,
         rows_not_rounding_to_print=bad3),
    dict(tolerance="as read: 92 of 92 Table 3 cells print to two decimals as published; Figure 15 markers within 0.001",
         largest_gap=dict(table3_max_abs=gap3, cells_rounding_to_print=n_ok, fig15_max_abs=max(g_["max_abs_sorted"] or 0 for g_ in gap15.values())),
         passed=bool(ok16)),
    "Model-free: no factor or stopping-rule grid. Only the three IP sub-rows move with the dating; Figure 15 plots no line, the slope is "
    "an OLS fit added here (the paper's 'slope below one', p. 332). Markers matched after sorting both sets.")
TIMES["A16_table3_fig15"] = time.time() - t

# ===================================================================================================== A17: toy
tt_ = pd.period_range("2019-01", "2021-12", freq="M")
j = int(np.flatnonzero(meta["name"] == "IPMAN")[0])
read = pd.Series(Lc[:, j], index=CAL_M).reindex(tt_); dated = sheet["IPMAN"].reindex(tt_)
indp = sheet_tot.reindex(tt_)
dl = lambda s: 100 * np.log(s / s.shift(1))
R["A17_toy"] = key(
    "IPMAN (manufacturing, NAICS) level 2019m1-2021m12 as read (sheet value 240 months earlier, what the panel holds) and as dated in "
    "G17_Industries.xlsx; INDPRO (G17_Summary.xlsx, read correctly) for reference",
    dict(dates=ds(tt_), as_read=read.to_numpy(), as_dated=dated.to_numpy(), indpro=indp.to_numpy(),
         april_2020_log_change_x100=dict(as_read=float(dl(read)["2020-04"]), as_dated=float(dl(dated)["2020-04"]), indpro=float(dl(indp)["2020-04"])),
         compare_as_read_vs_as_dated=compare(read.to_numpy(), dated.to_numpy())),
    dict(tolerance="none (illustration)", largest_gap=float(np.abs(read.to_numpy() - dated.to_numpy()).max()), passed=None),
    "The as-read values for 2019m1-2021m12 are the sheet's 1999m1-2001m12 values.")

# ===================================================================================================== write
for k_ in R:
    v = R[k_]["validation"]
    v["label"] = "validated" if v.get("passed") else ("unvalidated" if v.get("passed") is False else "no validation target")
OUTJ = clean(R)
RES.parent.mkdir(parents=True, exist_ok=True)
with open(RES, "w") as fh:
    json.dump(OUTJ, fh, indent=1, allow_nan=False)
rt = time.time() - T0
(WORK / "runtime.json").write_text(json.dumps(dict(total_seconds=rt, by_key=TIMES), indent=1))     # kept out of the results file
print(json.dumps({k_: dict(passed=R[k_]["validation"].get("passed"), gap=clean(R[k_]["validation"]["largest_gap"])) for k_ in R}, indent=1))
print(f"runtime {rt:.1f} s -> {RES}")
