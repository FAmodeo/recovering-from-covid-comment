"""Shared library of the replication package, and the first check of the IP dating in Stock and Watson (2025), "Recovering
from COVID" (BPEA, Spring 2025), and of what it changes in their results.

Run from the package root:  python3.13 -I code/swlib.py   ->  output/results/dating_check.json
The script reads Stock and Watson's replication workbooks as data; their .m and .do files are never run. Every result is
computed twice:
  'code'  -- each workbook row placed where their reading scripts place it (row position counted from First_Obs);
  'fixed' -- each row placed at the date printed in its own sheet.
Paths are relative to the package root: Stock and Watson's package in data/, results in output/results/.
"""
import sys, json
import numpy as np, pandas as pd, openpyxl, pymupdf

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]                     # package root
PKG = ROOT / "data/ReplicationFiles James Stock"               # Stock and Watson's replication package, unzipped
DATA = PKG / "Data"
PDF = ROOT / "data/BPEA-SP25_WEB_Stock_Watson.pdf"             # the paper as published (BPEA, Spring 2025; 216 PDF pages)
RESULTS = ROOT / "output/results"
CAL_M = pd.period_range("1959-01", "2024-12", freq="M")          # CreateDataSet_Raw.m, monthly calendar
CAL_Q = pd.period_range("1959Q1", "2024Q4", freq="Q")            # quarterly calendar
P = lambda s: pd.Period(s, "Q" if "Q" in s else "M")


# =============================================================== 1. reading the workbooks (Get_Fred_Data.m and friends)
_grid = {}
def grid(f, sheet=None):
    k = (f, sheet)
    if k not in _grid:
        wb = openpyxl.load_workbook(DATA / f, read_only=True, data_only=True)
        _grid[k] = [list(r) for r in (wb[sheet] if sheet else wb[wb.sheetnames[0]]).iter_rows(values_only=True)]
        wb.close()
    return _grid[k]


def num(v):
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else np.nan


def period(v, freq):
    if isinstance(v, str) and ":Q" in v:
        y, q = v.split(":Q"); return pd.Period(year=int(y), quarter=int(q), freq="Q")
    return pd.Timestamp(v).to_period(freq)


def calendar(first, last, freq):
    a = pd.Period(year=first[0], **{"month" if freq == "M" else "quarter": first[1]}, freq=freq)
    b = pd.Period(year=last[0], **{"month" if freq == "M" else "quarter": last[1]}, freq=freq)
    return pd.period_range(a, b, freq=freq)


AUDIT = []   # one line per workbook read: how the code dates row 1 of the block versus the sheet


def get_fred(series_f, data_f, sheet, n_ser, n_data, n_codes, first, last, freq, prefix, mode, fred_md=False):
    """Get_Fred_Data.m / Get_Fred_MD_Data.m: series list from rows 3.., block xlsread(Data_File, sheet, 'B2:..') with
    nobs = rows implied by First_Obs..Last_Obs (FRED-MD: from row 3, row 2 holds transformation codes)."""
    s = grid(series_f)
    c0 = 3 if fred_md else 2
    code_names = [str(x).strip() for x in s[1][c0:c0 + n_codes]]
    rows = s[2:2 + n_ser]
    meta = pd.DataFrame({"name": [str(r[0]).strip() for r in rows],
                         "desc": [(prefix + str(r[1] or "")).strip() for r in rows]})
    meta["category"] = [str(r[2]).strip() for r in rows] if fred_md else None
    for j, c in enumerate(code_names):
        meta[c] = [num(r[c0 + j]) for r in rows]
    g = grid(data_f, sheet)
    row0 = 3 if fred_md else 2                                   # first Excel row of the numeric block
    sheet_first = period(g[row0 - 1][0], freq)
    if mode == "fixed":
        first = (sheet_first.year, sheet_first.month if freq == "M" else sheet_first.quarter)
    cal = calendar(first, last, freq)
    names = [str(x).strip() if x is not None else "" for x in g[0][1:1 + n_data]]
    block = np.full((len(cal), n_data), np.nan)
    sheet_dates = []
    for i, r in enumerate(g[row0 - 1: row0 - 1 + len(cal)]):
        vals = (r[1:1 + n_data] + [None] * n_data)[:n_data]
        block[i] = [num(v) for v in vals]
        sheet_dates.append(period(r[0], freq))
    # MATLAB xlsread drops leading rows/columns of the numeric block that hold no number: check it cannot bite here
    trim_row, trim_col = bool(np.all(np.isnan(block[0]))), bool(np.all(np.isnan(block[:, 0])))
    consecutive = all((b - a).n == 1 for a, b in zip(sheet_dates[:-1], sheet_dates[1:]))
    AUDIT.append(dict(file=data_f, mode=mode, first_obs=str(cal[0]), sheet_first=str(sheet_first),
                      offset=(sheet_first - cal[0]).n, rows=len(cal), consecutive=consecutive,
                      xlsread_would_trim=trim_row or trim_col))
    data = pd.DataFrame(np.nan, index=cal, columns=meta["name"])
    for nm in meta["name"]:
        data[nm] = block[:, names.index(nm)]
    return meta, data


def pce_source():
    """PCE_Data_RealQuantity_m.m: NIPA tables 2.8.5 (nominal) and 2.8.4 (prices), range C8.., 1959m1-2024m11, with the
    energy split of housing and utilities. Dated by the table's column headers (checked)."""
    s = grid("PCE/PCE_Series_List_RealQuantity_m.xlsx")
    code_names = [str(x).strip() for x in s[1][2:10]]
    rows = s[2:32]
    meta = pd.DataFrame({"name": [str(r[0]).strip() for r in rows], "desc": [str(r[1] or "") for r in rows]})
    for j, c in enumerate(code_names):
        meta[c] = [num(r[2 + j]) for r in rows]
    cal = calendar((1959, 1), (2024, 11), "M")
    def read(f):
        g = grid("PCE/" + f)
        assert str(g[5][2]).strip() == "1959" and str(g[6][2]).strip().upper() == "JAN"
        assert str(g[6][1 + len(cal)]).strip().upper() == "NOV"
        return np.array([[num(v) for v in r[2:2 + len(cal)]] for r in g[7:37]]).T
    nom, p = read("NIPA_2_8_5.xlsx"), read("NIPA_2_8_4.xlsx")
    e = meta["e_code"].to_numpy()
    one = lambda m, c: m[:, e == c][:, 0]
    nom_eg, p_eg, nom_hu, p_hu, nom_egs, p_egs = one(nom, 3), one(p, 3), one(nom, 4), one(p, 4), one(nom, 6), one(p, 6)
    dl = lambda v: np.r_[np.nan, np.log(v[1:] / v[:-1])]
    nom_es = nom_egs - nom_eg
    infl_es = (dl(p_egs) - (nom_eg / nom_egs) * dl(p_eg)) / (1 - nom_eg / nom_egs)
    p_es = 100 * np.exp(np.r_[0, np.cumsum(infl_es[1:])])
    s_es = nom_es / nom_hu
    infl_xes = (dl(p_hu) - s_es * infl_es) / (1 - s_es)
    p_xes = 100 * np.exp(np.r_[0, np.cumsum(infl_xes[1:])])
    npish = meta.loc[meta["name"] == "pcenpish"].iloc[0]
    meta = pd.concat([meta, pd.DataFrame([dict(npish, name="pceserhousxenergy", desc="    Housing and utilites (excl. energy)"),
                                          dict(npish, name="pceserhousenergy", desc="    Housing and utilites (energy)")])],
                     ignore_index=True)
    real = np.column_stack([nom, nom_hu - nom_es, nom_es]) / np.column_stack([p, p_xes, p_es])
    keep = meta["InclCode"].to_numpy() != 0                          # MATLAB: NaN ~= 0 is true
    meta = meta[keep].reset_index(drop=True)
    meta["desc"] = "PCE: Q " + meta["desc"]
    meta["name"] = "Q" + meta["name"]
    AUDIT.append(dict(file="PCE/NIPA_2_8_{4,5}.xlsx", mode="both", first_obs="1959-01", sheet_first="1959-01", offset=0,
                      rows=len(cal), consecutive=True, xlsread_would_trim=False))
    return meta, pd.DataFrame(real[:, keep], index=cal, columns=meta["name"])


def monthly_dataset(mode):
    """CreateDataSet_Raw.m, monthly part, in its order; then drop Code_3 == 0."""
    parts = []
    def add(meta, data, cat):
        meta = meta.copy()
        if cat is not None:
            meta["category"] = cat
        parts.append((meta, data.reindex(CAL_M)))
    m, d = get_fred("Employment/CES_Series.xlsx", "Employment/CES.xlsx", "Monthly", 30, 30, 5, (1939, 1), (2024, 11), "M", "CES: ", mode)
    add(m, d, "Employment CES")
    m, d = get_fred("Employment/CPS_Series.xlsx", "Employment/CPS.xlsx", "Monthly", 16, 16, 5, (1948, 1), (2024, 11), "M", "CPS: ", mode)
    dd = dict(zip(m["desc"], m["name"]))
    d[dd["CPS: Unemployment Rate"]] = 100 * d[dd["CPS: Unemployed"]] / d[dd["CPS: Labor Force"]]
    d[dd["CPS: LFPR"]] = 100 * d[dd["CPS: Labor Force"]] / d[dd["CPS: Population"]]
    add(m, d, "Employment CPS")
    m, d = get_fred("FRED_MD/Fred_MD_Series.xlsx", "FRED_MD/Fred_MD.xlsx", None, 27, 126, 5, (1959, 1), (2024, 10), "M", "", mode, fred_md=True)
    add(m, d, None)
    m, d = get_fred("Housing/HousingPermitsAndStarts_Series.xlsx", "Housing/HousingPermitsAndStarts.xlsx", "Monthly", 10, 10, 5, (1959, 1), (2024, 11), "M", "HO: ", mode)
    add(m, d, "Housing Permits and Starts")
    m, d = get_fred("IndustrialProduction/G17_Summary_Series_IP_Total.xlsx", "IndustrialProduction/G17_Summary.xlsx", "Monthly", 1, 17, 5, (1919, 1), (2024, 11), "M", "IP: ", mode)
    add(m, d, "Industrial Production")
    m, d = get_fred("IndustrialProduction/G17_Markets_Series.xlsx", "IndustrialProduction/G17_Markets.xlsx", "Monthly", 32, 33, 5, (1939, 1), (2024, 11), "M", "IP:Mk: ", mode)
    add(m, d, "Industrial Production")
    m, d = get_fred("IndustrialProduction/G17_Industries_Series.xlsx", "IndustrialProduction/G17_Industries.xlsx", "Monthly", 28, 28, 5, (1939, 1), (2024, 11), "M", "IP:Ind: ", mode)
    add(m, d, "Industrial Production")
    m, d = get_fred("Jolts/Jolts_Series.xlsx", "Jolts/Jolts.xlsx", "Monthly", 64, 67, 5, (2000, 12), (2024, 10), "M", "", mode)
    add(m, d, "Jolts")
    m, d = pce_source()
    add(m, d, "PCE Real Quantities")
    m, d = get_fred("PersonalIncome/PersonalIncome_Series.xlsx", "PersonalIncome/PersIncome.xlsx", "Monthly", 16, 16, 9, (1959, 1), (2024, 11), "M", "", mode)
    price = d["PCEPI"] / 100
    for i, r in m.iterrows():
        if r["DefCode"] == 1:
            d[r["name"]] = d[r["name"]] / price
            m.loc[i, "desc"] = r["desc"] + " real"
    add(m, d, "Personal Income Real")
    meta = pd.concat([p[0][["name", "desc", "category", "Code_1", "Code_2", "Code_3", "Code_5"]] for p in parts], ignore_index=True)
    data = pd.concat([p[1] for p in parts], axis=1)
    data.columns = range(data.shape[1])
    keep = meta["Code_3"].to_numpy() != 0                            # MATLAB: NaN ~= 0 is true
    meta, data = meta[keep].reset_index(drop=True), data.loc[:, keep]
    data.columns = range(data.shape[1])
    return meta, data


def quarterly_dataset(mode, meta_m, data_m):
    """CreateDataSet_Raw.m quarterly part (productivity + Fernald TFP, NIPA 1.1.3), then Read_and_transform_data_q.m:
    monthly series averaged over the quarter (mtoq, imeth=0) and appended."""
    m1, d1 = get_fred("EarningsProductivity/EarningsProductivity_Series_q.xlsx", "EarningsProductivity/EarningsProductivity.xlsx",
                      "Quarterly", 5, 27, 5, (1947, 1), (2024, 3), "Q", "", mode)
    g = grid("EarningsProductivity/quarterly_tfp.xlsx", "quarterly")
    assert g[3][0] == "1947:Q2"
    n = len(d1)
    d1["dtfp"] = np.r_[np.nan, [num(r[11]) for r in g[3:3 + n - 1]]]
    d1["dtfp_util"] = np.r_[np.nan, [num(r[13]) for r in g[3:3 + n - 1]]]
    m1 = pd.concat([m1, pd.DataFrame([dict(name="dtfp", desc="TFP growth rate (Fernald)", Code_1=3, Code_2=1, Code_3=1, Code_4=0, Code_5=0),
                                      dict(name="dtfp_util", desc="Utilization-Adjusted TFP growth rate (Fernald)", Code_1=3, Code_2=1, Code_3=2, Code_4=0, Code_5=0)])],
                   ignore_index=True)
    m1["category"] = "Productivity"
    m2, d2 = get_fred("NIPA/nipa_table_1_1_3_Series.xlsx", "NIPA/nipa_table_1_1_3.xlsx", "Quarterly", 24, 24, 5, (1947, 1), (2024, 3), "Q", "", mode)
    m2["category"] = "NIPA Real"
    cols = ["name", "desc", "category", "Code_1", "Code_2", "Code_3", "Code_5"]
    meta_q = pd.concat([m1[cols], m2[cols]], ignore_index=True)
    data_q = pd.concat([d1.reindex(CAL_Q), d2.reindex(CAL_Q)], axis=1)
    data_q.columns = range(data_q.shape[1])
    keep = meta_q["Code_3"].to_numpy() != 0
    meta_q, data_q = meta_q[keep].reset_index(drop=True), data_q.loc[:, keep]
    mq = data_m.groupby(data_m.index.asfreq("Q")).agg(lambda x: x.mean() if x.notna().all() and len(x) == 3 else np.nan)
    mq = mq.reindex(CAL_Q)
    meta = pd.concat([meta_q, meta_m], ignore_index=True)
    data = pd.concat([data_q, mq], axis=1)
    data.columns = range(data.shape[1])
    return meta, data


# =============================================================== 2. Watson's utilities, as called in the package
def transx(x, code):
    if code == 1: return x.copy()
    if code == 2: return x.diff()
    if code == 4: return np.log(x)
    if code == 5: return np.log(x).diff()
    raise ValueError(code)


PCTILE = "ceil"     # settled below by matching the published Figure 3; alternatives kept for the check
def pctile(v, p, how=None):
    how = how or PCTILE
    v = np.sort(np.asarray(v, float)); n = v.size; p = np.atleast_1d(p)
    if how == "ceil":   return v[np.maximum(np.ceil(p * n).astype(int), 1) - 1]
    if how == "floor":  return v[np.clip(np.floor(p * n).astype(int), 0, n - 1)]
    if how == "round":  return v[np.clip(np.round(p * n).astype(int), 1, n) - 1]
    if how == "interp": return np.quantile(v, p)
    raise ValueError(how)


ADJWIN = "incl"     # adjout option 4: median of y(t-5..t); settled by matching Figure 3A ("prev5" = y(t-5..t-1))
def adjout(y, thr, how=None):
    how = how or ADJWIN
    v = np.asarray(y, float).copy()
    ok = ~np.isnan(v)
    q1, md, q3 = pctile(v[ok], [0.25, 0.50, 0.75])
    with np.errstate(invalid="ignore"):
        out = np.abs(v - md) > thr * (q3 - q1)
    x = v.copy()
    for i in np.flatnonzero(out):
        w = v[max(0, i - 5):i] if how == "prev5" else v[max(0, i - 5):i + 1]
        w = w[~np.isnan(w)]
        x[i] = np.median(w) if w.size else np.nan
    return x, int(out.sum())


def bw_trend(y, bw):
    """Biweight-kernel local mean, weights truncated at the sample ends and over missing values."""
    v = np.asarray(y, float); n = v.size; ok = ~np.isnan(v); vv = np.where(ok, v, 0.0)
    t = np.arange(n); out = np.full(n, np.nan)
    for i in range(n):
        u = (t - i) / bw
        w = np.where(np.abs(u) < 1, (1 - u ** 2) ** 2, 0.0) * ok
        if w.sum() > 0:
            out[i] = (w * vv).sum() / w.sum()
    return out


def ols(y, X):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def packr_ols(y, X):
    m = ~np.isnan(y) & ~np.isnan(X).any(1)
    return ols(y[m], X[m])


def lag(x, k):
    """Watson's lag: lag(x,1) = x_{t-1}, lag(x,-1) = x_{t+1}, NaN padded."""
    x = np.asarray(x, float); out = np.full_like(x, np.nan)
    if k > 0: out[k:] = x[:-k]
    elif k < 0: out[:k] = x[-k:]
    else: out = x.copy()
    return out


def lagmatrix(x, lags):
    x = np.asarray(x, float)
    x2 = x[:, None] if x.ndim == 1 else x
    return np.column_stack([lag(x2, k) for k in lags])


# =============================================================== 3. Read_and_transform_data_{m,q}.m
def transform(meta, data, cal, est, oos, bw, thr, sign_series, sign_lags):
    """Transform, outlier-adjust (pre-COVID only), BW-detrend over the pre-COVID sample, flat trend afterwards, scale by the
    pre-COVID SD; procyclical sign from the sum of coefficients on leads and lags of the sign series."""
    pre = np.asarray((cal >= est[0]) & (cal <= est[1])); post = np.asarray((cal >= oos[0]) & (cal <= oos[1]))
    n = data.shape[1]
    T = {k: np.full((len(cal), n), np.nan) for k in ("trans", "trans_oa", "std")}
    sdev = np.full(n, np.nan); n_out = 0
    for j in range(n):
        y = transx(data[j], int(meta.loc[j, "Code_2"])).to_numpy(float)
        yoa = y.copy()
        if meta.loc[j, "Code_5"] == 1:
            yoa[pre], k = adjout(y[pre], thr); n_out += k
        tr = np.full(len(cal), np.nan)
        tmp = bw_trend(yoa[pre], bw)
        tr[pre] = tmp; tr[post] = tmp[-1]
        d = yoa - tr
        sdev[j] = np.nanstd(d[pre], ddof=1)
        T["trans"][:, j], T["trans_oa"][:, j], T["std"][:, j] = y, yoa, d / sdev[j]
    i0 = int(np.flatnonzero(meta["desc"] == sign_series)[0])
    x = T["std"][:, i0]
    Z = np.column_stack([lag(x, k) for k in sign_lags])
    sign = np.ones(n)
    for j in range(n):
        b = packr_ols(T["std"][pre, j], np.column_stack([np.ones(pre.sum()), Z[pre]]))
        sign[j] = 1.0 if b[1:].sum() > 0 else -1.0
    return dict(meta=meta, cal=cal, pre=pre, post=post, sdev=sdev, sign=sign, n_out=n_out, level=data.to_numpy(float), **T)


def monthly_panel(mode):
    meta, data = monthly_dataset(mode)
    return transform(meta, data, CAL_M, (P("1970-01"), P("2020-02")), (P("2020-03"), P("2024-09")), 300, 5.0,
                     "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])


def quarterly_panel(mode, meta_m, data_m):
    meta, data = quarterly_dataset(mode, meta_m, data_m)
    return transform(meta, data, CAL_Q, (P("1970Q1"), P("2019Q4")), (P("2020Q1"), P("2024Q3")), 100, 3.0,
                     "Gross domestic product", [-1, 0, 1])


# =============================================================== 4. Figure 3 and its published version
def xquant(panel_std, sign, rows, probs=(0.05, 0.25, 0.75, 0.95, 0.50), how=None):
    out = np.full((rows.sum(), len(probs)), np.nan)
    for k, t in enumerate(np.flatnonzero(rows)):
        v = panel_std[t] * sign
        v = v[~np.isnan(v)]
        if v.size > 25:
            out[k] = pctile(v, probs, how)
    return out


def tick_map(page, along, at, lo, hi, values):
    """Linear map from page coordinate to axis value, fitted on the exact tick marks: horizontal ticks starting at x=at
    with y in [lo, hi] (along='y'), or vertical ticks starting at y=at with x in [lo, hi] (along='x'). `values` lists the
    tick labels printed on the page, top to bottom or left to right."""
    pos = set()
    for d in page.get_drawings():
        if d["type"] != "s":
            continue
        for it in d["items"]:
            if it[0] != "l":
                continue
            a, b = it[1], it[2]
            if along == "y" and abs(a.y - b.y) < 1e-6 and abs(a.x - at) < 0.2 and lo < a.y < hi:
                pos.add(round(a.y, 4))
            if along == "x" and abs(a.x - b.x) < 1e-6 and abs(max(a.y, b.y) - at) < 0.2 and lo < a.x < hi:
                pos.add(round(a.x, 4))
    pos = sorted(pos)
    assert len(pos) == len(values), (pos, values)
    slope, icpt = np.polyfit(pos, values, 1)
    assert np.abs(np.polyval([slope, icpt], pos) - values).max() < 1e-3 * (max(values) - min(values))
    return lambda c: slope * np.asarray(c, float) + icpt


def published_fig3():
    """Figure 3 (p. 306) from the PDF's vector paths: each shaded band is one closed path, one point per month on each
    edge; y axes fitted on the exact tick marks (Panel A: -4..3; Panel B: -60..20)."""
    page = pymupdf.open(PDF)[9]
    fills = [d for d in page.get_drawings() if d["type"] == "f" and len(d["items"]) > 100]
    dark = lambda d: d["fill"][1] < 0.3                              # red (25-75) versus salmon (5-25, 75-95)
    out = {}
    maps = {"A": (tick_map(page, "y", 72.3, 110, 232, [3, 2, 1, 0, -1, -2, -3, -4]), 600),
            "B": (tick_map(page, "y", 72.3, 280, 401, [20, 10, 0, -10, -20, -30, -40, -50, -60]), 69)}
    for panel, (ymap, n) in maps.items():
        def edges(d):
            """Points grouped by month from their x position (one point per month on each edge): min and max per month."""
            pts = [d["items"][0][1]] + [it[2] for it in d["items"]]
            xy = np.array([(q.x, q.y) for q in pts])
            step = (xy[:, 0].max() - xy[:, 0].min()) / (n - 1)
            k = np.rint((xy[:, 0] - xy[:, 0].min()) / step).astype(int)
            assert np.array_equal(np.bincount(k, minlength=n)[:n] >= 2, np.ones(n, bool)) and k.max() == n - 1
            v = ymap(xy[:, 1])
            return [np.array([v[k == m].min() for m in range(n)]), np.array([v[k == m].max() for m in range(n)])]
        fs = [d for d in fills if len(d["items"]) == 2 * n]
        q25, q75 = edges([d for d in fs if dark(d)][0])
        light = sorted([edges(d) for d in fs if not dark(d)], key=lambda e: np.mean(e[0]))
        out[panel] = np.column_stack([light[0][0], q25, q75, light[1][1]])     # 5th, 25th, 75th, 95th
        out[panel + "_inner_gap"] = float(max(np.abs(light[0][1] - q25).max(), np.abs(light[1][0] - q75).max()))
    return out


# =============================================================== 5. factor model (In_Sample_Rslt.m, OOS_Sample_Rslt.m)
def ls_factors(X, k, tol_scale=1e-6, max_it=5000, tight=False):
    """fac_est_ols.m: PCs of the balanced sub-panel, then alternating least squares on the unbalanced panel until the SSR
    changes by less than tol*nt*ns (tight=True iterates to 1e-12 relative change)."""
    nt, ns = X.shape
    M = ~np.isnan(X); X0 = np.where(M, X, 0.0)
    bal = X[:, M.all(0)]
    Z = bal - bal.mean(0)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    f = (Z @ Vt.T)[:, :k]
    lam = np.zeros((ns, k)); ssr = 0.0
    for it in range(max_it):
        for i in range(ns):
            lam[i] = ols(X[M[:, i], i], f[M[:, i]])
        for t in range(nt):
            f[t] = ols(X[t, M[t]], lam[M[t]])
        ssr_old, ssr = ssr, float(((X0 - f @ lam.T) ** 2 * M).sum())
        if (abs(ssr_old - ssr) <= tol_scale * nt * ns) if not tight else (abs(ssr_old - ssr) <= 1e-12 * ssr):
            break
    return f, lam, ssr, float((X0 ** 2).sum()), int(M.sum()), nt


def factor_model(pan, n_fac, est, oos, norm_t, monthly=True, tight=False):
    S, meta, cal = pan["std"], pan["meta"], pan["cal"]
    pre = np.asarray((cal >= est[0]) & (cal <= est[1])); post = np.asarray((cal >= oos[0]) & (cal <= oos[1]))
    icode = meta["Code_3"].to_numpy()
    assert set(np.unique(icode)) <= {1.0, 2.0}
    inc = icode == 1
    f, _, _, _, _, _ = ls_factors(S[pre][:, inc], n_fac, tight=tight)
    lam = np.array([packr_ols(S[pre, i], f) for i in range(S.shape[1])])
    norm_names = ["CES: Total Nonfarm", "PCE: Q Personal consumption expenditures (PCE)", "IP: Total index"][:n_fac]
    L = np.array([lam[int(np.flatnonzero(meta["desc"] == nm)[0])] for nm in norm_names])
    lam = lam @ np.linalg.inv(L)
    F = np.full((len(cal), n_fac), np.nan); F[pre] = f @ L.T
    if n_fac == 3:
        b = ols(F[pre, 2], F[pre, :2])
        F[pre, 2] = F[pre, 2] - F[pre, :2] @ b
        lam[:, 0] += lam[:, 2] * b[0]; lam[:, 1] += lam[:, 2] * b[1]
    # COVID period: F by cross-section regression on the 77 loadings; C = first PC of the part orthogonal to them
    li = lam[inc]
    Foos = np.full((len(cal), n_fac), np.nan)
    for t in np.flatnonzero(post):
        Foos[t] = ols(S[t, inc], li)
    X = S[post][:, inc]
    assert not np.isnan(S[post]).any()
    Mx = np.eye(li.shape[0]) - li @ np.linalg.inv(li.T @ li) @ li.T
    w, V = np.linalg.eigh(Mx @ (X.T @ X) @ Mx.T)
    gam = V[:, np.argmax(w)]
    g = np.zeros(len(cal)); g[post] = X @ gam
    Gam = np.array([ols(S[post, i] - Foos[post] @ lam[i], g[post][:, None])[0] for i in range(S.shape[1])])
    tn = int(np.flatnonzero(cal == norm_t)[0])
    gn = g[tn]; g = g / gn; Gam = Gam * gn
    Ffs = np.where(pre[:, None], F, np.where(post[:, None], Foos, np.nan))
    resid_f = S - Ffs @ lam.T
    resid_fg = resid_f - np.outer(g, Gam)
    tss = (S[post] ** 2).sum()
    out = dict(F=Ffs, g=g, lam=lam, Gam=Gam, pre=pre, post=post, inc=inc, resid_f=resid_f, resid_fg=resid_fg,
               r2_f_date=1 - (resid_f[post] ** 2).sum(1) / (S[post] ** 2).sum(1),
               r2_fg_date=1 - (resid_fg[post] ** 2).sum(1) / (S[post] ** 2).sum(1),
               r2_f=1 - (resid_f[post] ** 2).sum() / tss, r2_fg=1 - (resid_fg[post] ** 2).sum() / tss)
    return out


def resid_lead_lag(pan, fm, cal, first, last):
    """Factor_Model_monthly.m: residuals from regressing each series on F and C(t+1), C(t), C(t-1), 1970m1-2024m9."""
    S = pan["std"]; rows = np.asarray((cal >= first) & (cal <= last))
    x = np.column_stack([fm["F"], lag(fm["g"], -1), fm["g"], lag(fm["g"], 1)])
    R = np.full_like(S, np.nan)
    for i in range(S.shape[1]):
        b = packr_ols(S[rows, i], x[rows])
        R[:, i] = S[:, i] - x @ b
    return R


# =============================================================== 6. shocks, decomposition, counterfactual, VARs, Andrews
def smpl(cal, a, b):
    return np.asarray((cal >= P(a)) & (cal <= P(b)))


def c_shock(fm, cal):
    """Regress C on one lag of (C, F) over 2020m7-2023m2; eta set to zero outside 2020m3-2023m2."""
    g, F = fm["g"], fm["F"]
    X = lag(np.column_stack([g, F]), 1)
    s = smpl(cal, "2020-07", "2023-02")
    b = ols(g[s], X[s])
    eta = g - X @ b
    eta[smpl(cal, "1970-01", "2020-02")] = 0; eta[smpl(cal, "2023-03", "2024-12")] = 0
    return eta, b


def f_minus_c(F, eta, cal, a, b, nl=4):
    X = lagmatrix(eta, range(nl + 1)); s = smpl(cal, a, b)
    fit = np.column_stack([X @ ols(F[s, i], X[s]) for i in range(F.shape[1])])
    return F - fit, fit


def var_ols(Y, cal, a, b, p):
    """VAR(p), no constant, dependent variable over a..b, lags from the full series."""
    X = lagmatrix(Y, range(1, p + 1)); s = smpl(cal, a, b)
    s &= ~np.isnan(X).any(1) & ~np.isnan(Y).any(1)
    B = np.linalg.lstsq(X[s], Y[s], rcond=None)[0]
    U = Y[s] - X[s] @ B
    return B, U, s


def counterfactual(pan, fm, cal):
    """VAR_Ftilde_CounterFactual.m with decompose_f_and_g.m: zero the PCE-factor shock (projection on the second VAR
    residual) in 2021m1-m3; returns the PCE log-level gap (data minus counterfactual) in 2022m12 and the UR paths."""
    n = fm["F"].shape[1]; S, sd, lam, Gam = pan["std"], pan["sdev"], fm["lam"], fm["Gam"]
    eta, b = c_shock(fm, cal)
    rho_cc, rho_cf = b[0], b[1:]
    f2, f1 = f_minus_c(fm["F"], eta, cal, "2020-03", "2024-09")
    rho_T = np.zeros((len(cal), n)); rho_T[smpl(cal, "2020-03", "2023-02")] = rho_cf
    t0 = int(np.flatnonzero(cal == P("1970-01"))[0]); tt = t0 + 1 + 4 + 1
    def recurse(x):
        g = np.zeros(len(cal))
        for t in range(tt + 1, len(cal)):
            g[t] = rho_cc * g[t - 1] + x[t]
        return g
    g1 = recurse(eta + np.nansum(lag(f1, 1) * rho_T, 1) * np.where(np.isnan(lag(f1, 1)).any(1), np.nan, 1))
    g2 = recurse(np.sum(lag(f2, 1) * rho_T, 1))
    B, U, s = var_ols(f2, cal, "1985-01", "2020-02", 6)
    Sig = U.T @ U / U.shape[0]
    bvec = Sig[:, 1] / Sig[1, 1]
    X = lagmatrix(f2, range(1, 7))
    res = f2 - X @ B
    res_cf = res.copy(); z = smpl(cal, "2021-01", "2021-03")
    res_cf[z] = res[z] - np.outer(res[z, 1], bvec)
    t1 = int(np.flatnonzero(cal == P("2021-01"))[0])
    Mc = np.zeros((6 * n, 6 * n)); Mc[:n] = B.T; Mc[n:, :-n] = np.eye(5 * n)
    state = np.concatenate([f2[t1 - i] for i in range(1, 7)])
    f2cf = f2.copy(); f2cf[t1:] = np.nan
    for t in range(t1, len(cal)):
        state = Mc @ state + np.r_[res_cf[t], np.zeros(5 * n)]
        f2cf[t] = state[:n]
    g2cf = recurse(np.sum(lag(f2cf, 1) * rho_T, 1))
    fit = fm["F"] @ lam.T + np.outer(fm["g"], Gam)
    fit_cf = (f1 @ lam.T + np.outer(g1, Gam)) + (f2cf @ lam.T + np.outer(g2cf, Gam))
    meta = pan["meta"]; out = {}
    w = smpl(cal, "2021-01", "2022-12"); t20 = int(np.flatnonzero(cal == P("2020-12"))[0])
    for key, desc in (("pce", "PCE: Q Personal consumption expenditures (PCE)"), ("goods", "PCE: Q Goods"),
                      ("services", "PCE: Q Services"), ("ur", "CPS: Unemployment Rate")):
        i = int(np.flatnonzero(meta["desc"] == desc)[0])
        Y = S[:, i] * sd[i]; Ycf = Y + (fit_cf[:, i] - fit[:, i]) * sd[i]
        y0 = pan["level"][t20, i] if key == "ur" else np.log(pan["level"][t20, i])
        out[key] = dict(data=(np.cumsum(Y[w]) + y0).tolist(), cf=(np.cumsum(Ycf[w]) + y0).tolist())
    pce = out["pce"]; ur = out["ur"]
    out["pce_gap_2022m12_pct"] = 100 * (pce["data"][-1] - pce["cf"][-1])
    out["ur_rate_actual"] = (12 / 9) * np.log(ur["data"][11] / ur["data"][2])
    out["ur_rate_cf"] = (12 / 9) * np.log(ur["cf"][11] / ur["cf"][2])
    out["sigma_ratio_bvec"] = bvec.tolist()
    return out


def andrews_eos(y, x, m):
    n = len(y) - m; d = x.shape[1]
    bh = ols(y, x); uh = y - x @ bh
    sig = np.zeros((m, m))
    for t in range(n - m + 1):
        u = uh[t:t + m]; sig += np.outer(u, u)
    sinv = np.linalg.inv(sig / (n - m + 1))
    def stat(xj, uj):
        if m >= d:
            a = xj.T @ sinv @ uj; v = xj.T @ sinv @ xj
            return float(a @ np.linalg.solve(v, a))
        return float(uj @ sinv @ uj)
    s = stat(x[n:n + m], uh[n:n + m])
    jj = m // 2; sv = np.zeros(n - m + 1)
    for j in range(n - m + 1):
        ii = np.zeros(n + m, bool); ii[:n] = True; ii[j:j + jj] = False
        bj = ols(y[ii], x[ii]); uj = y - x @ bj
        sv[j] = stat(x[j:j + m], uj[j:j + m])
    return float(np.mean(sv > s))


def andrews_all(pan, fm, cal):
    eta, _ = c_shock(fm, cal)
    fe, _ = f_minus_c(fm["F"], eta, cal, "2020-03", "2023-02")
    base, eos = smpl(cal, "1985-01", "2020-02"), smpl(cal, "2023-03", "2024-09")
    pv = []
    for i in range(pan["std"].shape[1]):
        Y = pan["std"][:, i]
        m1 = base & ~np.isnan(Y) & ~np.isnan(fe[:, :3]).any(1)
        y = np.r_[Y[m1], Y[eos]]; x = np.vstack([fe[m1, :3], fe[eos, :3]])
        pv.append(andrews_eos(y, x, int(eos.sum())))
    pv = np.array(pv)
    return dict(p=pv.tolist(), rej05=int((pv < 0.05).sum()), rej10=int((pv < 0.10).sum()),
                pct=np.percentile(pv, [5, 25, 50, 75, 95], method="hazen").tolist())


def var14(fm, cal):
    """F1F2_VAR_Split_Sample.m: VAR(2), no constant, in the first two C-cleaned factors; Cholesky shock SDs."""
    eta, _ = c_shock(fm, cal)
    fe, _ = f_minus_c(fm["F"], eta, cal, "2020-03", "2023-02")
    out = {}
    for a, b in (("1985-01", "2020-02"), ("2020-03", "2024-09"), ("2021-07", "2024-09")):
        B, U, s = var_ols(fe[:, :2], cal, a, b, 2)
        for dof, Sig in (("T", U.T @ U / len(U)), ("T-k", U.T @ U / (len(U) - 4))):
            G = np.linalg.cholesky(Sig)
            out[f"{a}_{b}_{dof}"] = [float(G[0, 0]), float(G[1, 1])]
    return out


# =============================================================== 7. number of factors, Table 3, Figure 15
def n_factor_stats(pan, kmax=10):
    S = pan["std"][pan["pre"]][:, pan["meta"]["Code_3"].to_numpy() == 1]
    rows = []
    for k in range(1, kmax + 1):
        f, lam, ssr, tss, nobs, nt = ls_factors(S, k, tight=True)
        nbar = nobs / nt
        bn = np.log(ssr / nobs) + k * np.log(min(nbar, nt)) * (nbar + nt) / nobs
        rows.append(dict(k=k, trace_r2=1 - ssr / tss, bn=float(bn)))
    return rows


def trend_table(panq):
    """Trend_Change_AndScatter.m: average growth 1960Q1-1989Q4 and 1989Q4-2019Q4 (from outlier-adjusted levels) and
    one-sided exponential smoothing (0.95) of growth at 2019Q4 and 2024Q3, annualized."""
    meta, cal, TO = panq["meta"], panq["cal"], panq["trans_oa"]
    df = 0.95; out = []
    for i in range(TO.shape[1]):
        code = int(meta.loc[i, "Code_2"]); y = TO[:, i]
        lev = np.full(len(cal), np.nan); ok = ~np.isnan(y)
        lev[ok] = np.cumsum(y[ok]) if code in (2, 5) else y[ok]
        avg = []
        for a, b in (("1960Q1", "1989Q4"), ("1989Q4", "2019Q4")):
            v = lev[smpl(cal, a, b)]
            avg.append(400 * (v[-1] - v[0]) / (len(v) - 1) if code in (2, 5) else np.mean(v[1:]))
        sm = []
        for d in ("2019Q4", "2024Q3"):
            ii = int(np.flatnonzero(cal == P(d))[0])
            v = y[:ii + 1]; v = v[~np.isnan(v)]
            wts = df ** np.arange(len(v))[::-1]; sm.append(float((wts / wts.sum()) @ v) * (400 if code in (2, 5) else 1))
        out.append(dict(desc=meta.loc[i, "desc"], name=meta.loc[i, "name"], category=meta.loc[i, "category"],
                        icode=float(meta.loc[i, "Code_3"]), code=code, avg=[float(a) for a in avg], smooth=sm))
    return out


def fig15c(tab):
    pts = np.array([r["smooth"] for r in tab if r["category"] == "Industrial Production" and r["icode"] == 1 and r["code"] == 5])
    slope, icpt = np.polyfit(pts[:, 0], pts[:, 1], 1)
    return pts, float(slope), float(icpt), float(np.corrcoef(pts[:, 0], pts[:, 1])[0, 1])


# =============================================================== 8. published Figures 15C and 16 from the PDF's vector paths
def published_fig15c():
    """Figure 15, Panel C (p. 334): marker centres; both axes fitted on the exact tick marks (-10..20)."""
    page = pymupdf.open(PDF)[37]
    xmap = tick_map(page, "x", 322.65, 160, 280, [-10, -5, 0, 5, 10, 15, 20])
    ymap = tick_map(page, "y", 150.44, 240, 320, [20, 15, 10, 5, 0, -5, -10])
    pts = []
    for d in page.get_drawings():
        r = d["rect"]
        if d["type"] == "f" and len(d["items"]) == 4 and 150 < r.x0 < 300 and 230 < r.y0 < 325:
            pts.append((float(xmap((r.x0 + r.x1) / 2)), float(ymap((r.y0 + r.y1) / 2))))
    return np.array(sorted(pts))


def published_fig16():
    """Figure 16 (p. 337): the eight 24-point lines (2021m1-2022m12), solid = data, dashed = counterfactual; each
    panel's y axis from its tick marks and the tick labels printed on the page."""
    page = pymupdf.open(PDF)[40]
    axes = {"pce": (84.99, 105, 190, tick_map(page, "y", 84.99, 110, 180, [11.90, 11.89, 11.88, 11.87, 11.86, 11.85])),
            "goods": (245.66, 105, 190, tick_map(page, "y", 245.66, 115, 175, [10.85, 10.80, 10.75, 10.70])),
            "services": (84.99, 230, 315, tick_map(page, "y", 84.99, 240, 300, [11.48, 11.46, 11.44, 11.42])),
            "ur": (245.66, 230, 315, tick_map(page, "y", 245.66, 240, 300, [6.0, 5.5, 5.0, 4.5, 4.0]))}
    out = {}
    for d in page.get_drawings():
        if d["type"] != "s" or len(d["items"]) != 23:
            continue
        pts = [d["items"][0][1]] + [it[2] for it in d["items"]]
        x0, y = pts[0].x, np.array([p.y for p in pts])
        for k, (ax_x, ylo, yhi, ymap) in axes.items():
            if abs(x0 - ax_x) < 1 and ylo < y.mean() < yhi:
                out.setdefault(k, {})["cf" if d.get("dashes", "[] 0").strip() != "[] 0" else "data"] = ymap(y)
    return out


def main(out=None):
    R = {}
    M = (P("1970-01"), P("2020-02")), (P("2020-03"), P("2024-09")), P("2020-04")
    Q = (P("1970Q1"), P("2019Q4")), (P("2020Q1"), P("2024Q3")), P("2020Q2")
    pan, panq, fm, fq = {}, {}, {}, {}
    for mode in ("code", "fixed"):
        meta_m, data_m = monthly_dataset(mode)
        pan[mode] = transform(meta_m, data_m, CAL_M, M[0], M[1], 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
        panq[mode] = quarterly_panel(mode, meta_m, data_m)
        fm[mode] = factor_model(pan[mode], 3, *M)
        fq[mode] = factor_model(panq[mode], 3, *Q, monthly=False)
    meta = pan["code"]["meta"]
    # --- 1. the dating error
    R["audit"] = [a for a in AUDIT if a["mode"] in ("code", "both")][:11]
    Lc, Lf = pan["code"]["level"], pan["fixed"]["level"]
    moved = [j for j in range(Lc.shape[1]) if not np.array_equal(np.isnan(Lc[:-1, j]), np.isnan(Lf[:-1, j]))
             or not np.allclose(np.nan_to_num(Lc[:-1, j]), np.nan_to_num(Lf[:-1, j]))]
    full = {}
    for sf, dfile, ns, nd in (("IndustrialProduction/G17_Markets_Series.xlsx", "IndustrialProduction/G17_Markets.xlsx", 32, 33),
                              ("IndustrialProduction/G17_Industries_Series.xlsx", "IndustrialProduction/G17_Industries.xlsx", 28, 28)):
        full.update(get_fred(sf, dfile, "Monthly", ns, nd, 5, (1939, 1), (2024, 11), "M", "", "fixed")[1].to_dict("series"))
    cells, mism = 0, 0
    for j in moved:
        s = full[meta.loc[j, "name"]]
        c = pd.Series(Lc[:, j], index=CAL_M).loc[:"2024-11"]
        ref = np.array([s.get(t - 240, np.nan) for t in c.index])
        ok = np.array_equal(np.isnan(c.to_numpy()), np.isnan(ref)) and np.allclose(c.dropna(), ref[~np.isnan(ref)])
        cells += int(c.notna().sum()); mism += 0 if ok else 1
    R["moved"] = dict(n=len(moved), names=meta.loc[moved, "name"].tolist(), factor=int((meta.loc[moved, "Code_3"] == 1).sum()),
                      market=int(meta.loc[moved, "desc"].str.startswith("IP:Mk").sum()), industry=int(meta.loc[moved, "desc"].str.startswith("IP:Ind").sum()),
                      cells_checked=cells, series_not_a_240_shift=mism,
                      first_obs={meta.loc[j, "name"]: [str(full[meta.loc[j, "name"]].first_valid_index()),
                                                       str(pd.Series(Lc[:, j], index=CAL_M).first_valid_index())] for j in moved})
    t = pd.period_range("2019-01", "2021-12", freq="M"); j = int(np.flatnonzero(meta["name"] == "IPMAN")[0])
    R["toy"] = dict(dates=[str(x) for x in t], true=full["IPMAN"].reindex(t).tolist(),
                    read=pd.Series(Lc[:, j], index=CAL_M).reindex(t).tolist())
    # --- 2. Figure 3
    pub = published_fig3()
    rA, rB = smpl(CAL_M, "1970-01", "2019-12"), smpl(CAL_M, "2019-01", "2024-09")
    R["fig3"] = {}
    for mode in ("code", "fixed"):
        qa = xquant(pan[mode]["std"], pan[mode]["sign"], rA, (0.05, 0.25, 0.75, 0.95))
        qb = xquant(pan[mode]["std"], pan[mode]["sign"], rB, (0.05, 0.25, 0.75, 0.95))
        ga, gb = np.abs(qa - pub["A"]), np.abs(qb - pub["B"])
        R["fig3"][mode] = dict(A_max=float(ga.max()), A_median=float(np.median(ga)), B_max=float(gb.max()), B_median=float(np.median(gb)),
                               B_rel_max=float((gb / np.maximum(np.abs(pub["B"]), 1)).max()), cellsA=int(ga.size), cellsB=int(gb.size))
        if mode == "fixed":
            w = slice(12, 30)                                          # 2020m1-2021m6
            R["fig3b"] = dict(dates=[str(x) for x in CAL_M[rB][w]], pub=[pub["B"][w, 1].tolist(), pub["B"][w, 2].tolist()],
                              fix=[qb[w, 1].tolist(), qb[w, 2].tolist()])
    R["fig3"]["helpers"] = dict(pctile=PCTILE, adjout=ADJWIN, inner_edge_gap=[pub["A_inner_gap"], pub["B_inner_gap"]])
    # --- 3. Table 2
    rows2a = ["Qpceall", "Qpcegoods", "Qpcegdsdur", "Qpcegdsdurmotorveh", "Qpcegdsdurfurn", "Qpcegdsdurrecgoods", "Qpcegdsdurother",
              "Qpcegdsnd", "Qpcegdsndfood", "Qpcegdsndclothes", "Qpcegdsndenergy", "Qpcegdsndother", "Qpceservices", "Qpceserhealth",
              "Qpcesertrans", "Qpceserrec", "Qpceserfoodacc", "Qpceserfin", "Qpceserhousxenergy", "Qpceserhousenergy", "Qpceserother", "Qpcenpish"]
    rows2b = ["Gross domestic product", "CES: Total Nonfarm", "Nonfarm Business Sector: Labor Productivity (Output per Hour) for All Workers",
              "CPS: Unemployment Rate", "CPS: LFPR"]
    R["table2"] = {}
    for mode in ("code", "fixed"):
        mm, mq = pan[mode]["meta"], panq[mode]["meta"]
        ib = [int(np.flatnonzero(mq["desc"].str.strip() == n)[0]) for n in rows2b]
        t1 = int(np.flatnonzero(CAL_Q == P("2020Q1"))[0])
        ig, isv = (int(np.flatnonzero(mm["name"] == n)[0]) for n in ("Qpcegoods", "Qpceservices"))
        sd = pan[mode]["sdev"]
        R["table2"][mode] = dict(A=[float(fm[mode]["Gam"][int(np.flatnonzero(mm["name"] == r)[0])]) for r in rows2a],
                                 B=[float(fq[mode]["Gam"][i]) for i in ib], B_2020Q1=[float(fq[mode]["Gam"][i] * fq[mode]["g"][t1]) for i in ib],
                                 spread=float(-(fm[mode]["Gam"][isv] / fm[mode]["Gam"][ig]) * (sd[ig] / sd[isv])))
    # --- 4. factors: number, fit, correlations, the third factor
    post, pre = fm["code"]["post"], fm["code"]["pre"]
    R["factors"] = dict(corr_C=float(np.corrcoef(fm["code"]["g"][post], fm["fixed"]["g"][post])[0, 1]),
                        corr_F_pre=[float(np.corrcoef(fm["code"]["F"][pre, k], fm["fixed"]["F"][pre, k])[0, 1]) for k in range(3)])
    for mode in ("code", "fixed"):
        R["factors"]["nfac_" + mode] = n_factor_stats(pan[mode])
    S = pan["code"]["std"]; ip19 = np.flatnonzero((meta["category"] == "Industrial Production") & (meta["Code_3"] == 1))
    def r2(y, X, rows):
        X = np.column_stack([np.ones(len(y)), X]); m = rows & ~np.isnan(X).any(1) & ~np.isnan(y)
        e = y[m] - X[m] @ ols(y[m], X[m]); return float(1 - (e ** 2).sum() / ((y[m] - y[m].mean()) ** 2).sum()), int(m.sum())
    R["factors"]["F3_on_ip19_code"] = r2(fm["code"]["F"][:, 2], S[:, ip19], pre)
    R["factors"]["F3_on_ip19_fixed"] = r2(fm["fixed"]["F"][:, 2], pan["fixed"]["std"][:, ip19], pre)
    R["factors"]["r2_covid"] = {m: [float(fm[m]["r2_f"]), float(fm[m]["r2_fg"])] for m in ("code", "fixed")}
    # --- 5. Figure 7, counterfactual, Figure 14, Andrews
    R["fig7"], R["cf"], R["var14"], R["andrews"] = {}, {}, {}, {}
    for mode in ("code", "fixed"):
        Rll = resid_lead_lag(pan[mode], fm[mode], CAL_M, P("1970-01"), P("2024-09"))
        qb = xquant(fm[mode]["resid_f"], pan[mode]["sign"], smpl(CAL_M, "2020-04", "2020-04"), (0.05, 0.25, 0.75, 0.95))
        qc = xquant(Rll, pan[mode]["sign"], smpl(CAL_M, "2020-04", "2020-04"), (0.05, 0.25, 0.75, 0.95))
        R["fig7"][mode] = dict(B_2020m4=qb[0].tolist(), C_2020m4=qc[0].tolist())
        R["cf"][mode] = counterfactual(pan[mode], fm[mode], CAL_M)
        R["var14"][mode] = var14(fm[mode], CAL_M)
        a = andrews_all(pan[mode], fm[mode], CAL_M)
        R["andrews"][mode] = dict(rej05=a["rej05"], rej10=a["rej10"], pct=a["pct"],
                                  rejected05=[(pan[mode]["meta"].loc[i, "desc"].replace("  ", " ").replace("  ", " "), p) for i, p in enumerate(a["p"]) if p < 0.05])
    # --- 6. Table 3 and Figure 15C
    R["table3"] = {}
    for mode in ("code", "fixed"):
        tab = trend_table(panq[mode]); d = {r["desc"].strip(): r for r in tab}
        R["table3"][mode] = {k: d[k]["avg"] + d[k]["smooth"] for k in ("Gross domestic product", "IP: Total index", "IP:Mk: Consumer goods",
                                                                      "IP:Mk: Materials", "IP:Ind: Manufacturing SIC", "PCE: Q Services")}
        pts, slope, icpt, corr = fig15c(tab)
        R.setdefault("fig15c", {})[f"{mode}_pts"] = pts.tolist()
        R["fig15c"][f"slope_{mode}"], R["fig15c"][f"corr_{mode}"] = slope, corr
    pp = published_fig15c(); cp = np.array(sorted(map(tuple, R["fig15c"]["code_pts"])))
    R["fig15c"]["published_markers"] = len(pp)
    R["fig15c"]["max_gap_vs_pdf"] = float(np.abs(pp - cp).max()) if len(pp) == len(cp) else None
    # --- 7. Figure 16 against the PDF
    p16 = published_fig16()
    R["fig16_vs_pdf"] = {k: dict(data=float(np.abs(np.array(R["cf"]["code"][k]["data"]) - p16[k]["data"]).max()),
                                 cf=float(np.abs(np.array(R["cf"]["code"][k]["cf"]) - p16[k]["cf"]).max())) for k in p16}
    R["fig16a"] = dict(data=R["cf"]["code"]["pce"]["data"], cf_pub=p16["pce"]["cf"].tolist(), cf_fix=R["cf"]["fixed"]["pce"]["cf"],
                       gap_pub=float(100 * (p16["pce"]["data"][-1] - p16["pce"]["cf"][-1])), gap_fix=R["cf"]["fixed"]["pce_gap_2022m12_pct"])
    # --- 8. robustness: the loose stopping rule, and the number of factors Bai-Ng picks after the correction
    R["robust"] = {}
    for mode, nf, tight in (("code", 3, True), ("fixed", 3, True), ("fixed", 2, False), ("fixed", 1, False), ("code", 2, False)):
        f_m = factor_model(pan[mode], nf, *M, tight=tight); f_q = factor_model(panq[mode], nf, *Q, monthly=False, tight=tight)
        mm, mq = pan[mode]["meta"], panq[mode]["meta"]
        R["robust"][f"{mode}_nf{nf}_{'tight' if tight else 'loose'}"] = dict(
            A=[float(f_m["Gam"][int(np.flatnonzero(mm["name"] == r)[0])]) for r in rows2a],
            B=[float(f_q["Gam"][int(np.flatnonzero(mq["desc"].str.strip() == n)[0])]) for n in rows2b],
            cf=counterfactual(pan[mode], f_m, CAL_M)["pce_gap_2022m12_pct"] if nf >= 2 else None)
    for v in R["cf"].values():
        for k in ("pce", "goods", "services", "ur"):
            v[k] = {kk: list(map(float, vv)) for kk, vv in v[k].items()}
    out = Path(out) if out else RESULTS / "dating_check.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(R, open(out, "w"), indent=1, default=float)
    return R


if __name__ == "__main__":
    R = main()
    print(json.dumps({k: R[k] for k in ("moved", "fig3", "factors", "fig15c", "fig16_vs_pdf")}, default=float)[:6000])
