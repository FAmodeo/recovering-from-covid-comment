"""Mechanism, robustness and diagnostics for the comment on Stock and Watson (2025), "Recovering from COVID", BPEA Spring 2025, pp. 297-346:
why the stimulus number moves (B1), how robust the corrected numbers are (B2), the misdated block as a factor (B3), the
shift scan (B4), numbers others reuse (B5), discrepancies unrelated to the dating (B6), the p. 299 variance shares (B7),
and a dose-response placebo (B8).

Run from the package root:  python3.13 -I code/mechanism.py   ->  output/results/mechanism.json  (scratch files in work/mechanism/)
The script imports code/swlib.py unchanged, reads the
replication workbooks as data, the paper's PDF as vector paths (pymupdf) and its text with coordinates through
`pdftotext -bbox`. No file of the replication package is executed.
'code' = workbook rows placed where the readers place them (First_Obs = [1939 1] in IP_Markets_Data.m:11 and
IP_Industries_Data.m:11); 'fixed' = First_Obs = [1919 1] in those two readers and nothing else.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"                                             # single-threaded linear algebra: bitwise determinism
import sys, json, time, re, subprocess, warnings, itertools, math
from pathlib import Path

T_START = time.time()
ROOT = Path(__file__).resolve().parents[1]
OUT, RES = ROOT / "work/mechanism", ROOT / "output/results/mechanism.json"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code"))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, pymupdf
import swlib as sw

P, CAL_M, CAL_Q = sw.P, sw.CAL_M, sw.CAL_Q
PDF = sw.PDF
M70, Q70 = (P("1970-01"), P("2020-02")), (P("1970Q1"), P("2019Q4"))  # Read_and_transform_data_m.m:21-24; _q.m:21-24
M84, Q84 = (P("1984-01"), P("2020-02")), (P("1984Q1"), P("2019Q4"))  # p. 318: "or in 1984"
OOS_M, OOS_Q, NORM_M, NORM_Q = (P("2020-03"), P("2024-09")), (P("2020Q1"), P("2024Q3")), P("2020-04"), P("2020Q2")
NORM_NAMES = ["CES: Total Nonfarm", "PCE: Q Personal consumption expenditures (PCE)", "IP: Total index"]
ROWS2A = {"pce": "Qpceall", "goods": "Qpcegoods", "services": "Qpceservices"}
ROWS2B = {"gdp": "Gross domestic product", "employment": "CES: Total Nonfarm",
          "productivity": "Nonfarm Business Sector: Labor Productivity (Output per Hour) for All Workers",
          "unemployment": "CPS: Unemployment Rate", "participation": "CPS: LFPR"}
PUB2 = dict(pce=-3.4, goods=7.9, services=-30.1, gdp=3.5, employment=-3.9, productivity=6.1, unemployment=8.4,
            participation=-7.9)                                       # Table 2, p. 322
W24 = pd.period_range("2021-01", "2022-12", freq="M")                 # Figure 16 window (VAR_Ftilde_CounterFactual.m:151)
idx = lambda cal, p: int(np.flatnonzero(cal == (P(p) if isinstance(p, str) else p))[0])


def jclean(o):
    """Numpy -> JSON types, NaN/inf -> None; floats keep full precision (json writes repr)."""
    if isinstance(o, dict):
        return {str(k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, np.ndarray):
        return jclean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def key(spec, values, tolerance, gap, status, notes):
    return dict(spec=spec, values=values, validation=dict(tolerance=tolerance, largest_gap=gap, status=status), notes=notes)


def line_cmp(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = ~np.isnan(a) & ~np.isnan(b)
    return dict(corr=float(np.corrcoef(a[m], b[m])[0, 1]) if m.sum() > 2 else None, max_abs_gap=float(np.abs(a[m] - b[m]).max()))


# ======================================================================= panels
def panels(mode, est_m=M70, est_q=Q70):
    mm, dm = sw.monthly_dataset(mode)
    pan = sw.transform(mm, dm, CAL_M, est_m, OOS_M, 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
    mq, dq = sw.quarterly_dataset(mode, mm, dm)
    panq = sw.transform(mq, dq, CAL_Q, est_q, OOS_Q, 100, 3.0, "Gross domestic product", [-1, 0, 1])
    return pan, panq


# ======================================================================= factor model, any number of factors
def fmx(pan, n_fac, est, oos, norm_t, tight=False, drop=()):
    """swlib.factor_model generalized: n_fac 1..4 and an optional set of names moved out of estimation (Code_3 -> 2).
    In_Sample_Rslt.m:41-67 normalizes on three series only; with four factors F4 is left as estimated (L row = e4).
    Gamma and the counterfactual are invariant to any normalization that keeps PCE's loading row at e2."""
    S, meta, cal = pan["std"], pan["meta"], pan["cal"]
    pre = np.asarray((cal >= est[0]) & (cal <= est[1])); post = np.asarray((cal >= oos[0]) & (cal <= oos[1]))
    icode = meta["Code_3"].to_numpy().copy()
    icode[meta["name"].isin(list(drop)).to_numpy() & (icode == 1)] = 2.0
    inc = icode == 1
    f, _, _, _, _, _ = sw.ls_factors(S[pre][:, inc], n_fac, tight=tight)
    lam = np.array([sw.packr_ols(S[pre, i], f) for i in range(S.shape[1])])
    L = np.eye(n_fac)
    for k in range(min(n_fac, 3)):
        L[k] = lam[int(np.flatnonzero(meta["desc"] == NORM_NAMES[k])[0])]
    lam = lam @ np.linalg.inv(L)
    F = np.full((len(cal), n_fac), np.nan); F[pre] = f @ L.T
    if n_fac == 3:
        b = sw.ols(F[pre, 2], F[pre, :2])
        F[pre, 2] = F[pre, 2] - F[pre, :2] @ b
        lam[:, 0] += lam[:, 2] * b[0]; lam[:, 1] += lam[:, 2] * b[1]
    li = lam[inc]
    Foos = np.full((len(cal), n_fac), np.nan)
    for t in np.flatnonzero(post):
        Foos[t] = sw.ols(S[t, inc], li)
    X = S[post][:, inc]
    Mx = np.eye(li.shape[0]) - li @ np.linalg.inv(li.T @ li) @ li.T
    w, V = np.linalg.eigh(Mx @ (X.T @ X) @ Mx.T)
    gam = V[:, np.argmax(w)]
    g = np.zeros(len(cal)); g[post] = X @ gam
    Gam = np.array([sw.ols(S[post, i] - Foos[post] @ lam[i], g[post][:, None])[0] for i in range(S.shape[1])])
    gn = g[idx(cal, norm_t)]; g = g / gn; Gam = Gam * gn
    Ffs = np.where(pre[:, None], F, np.where(post[:, None], Foos, np.nan))
    return dict(F=Ffs, g=g, lam=lam, Gam=Gam, pre=pre, post=post, inc=inc, n_est=int(inc.sum()))


# ======================================================================= counterfactual, with its pieces
def cfx(pan, fm, cal, est0):
    """VAR_Ftilde_CounterFactual.m:32-96 with decompose_f_and_g.m:1-47, as swlib.counterfactual, but with the C
    recursion started at First_Obs_est (decompose_f_and_g.m:40-41; VAR_Ftilde_CounterFactual.m:91-92) and every piece
    returned. Returns None with one factor (b_vec needs the second, PCE, factor)."""
    n = fm["F"].shape[1]
    if n < 2:
        return None
    S, sd, lam, Gam, meta = pan["std"], pan["sdev"], fm["lam"], fm["Gam"], pan["meta"]
    eta, b = sw.c_shock(fm, cal)
    rho_cc, rho_cf = float(b[0]), b[1:].copy()
    f2, f1 = sw.f_minus_c(fm["F"], eta, cal, "2020-03", "2024-09")
    rho_T = np.zeros((len(cal), n)); rho_T[sw.smpl(cal, "2020-03", "2023-02")] = rho_cf
    tt = idx(cal, est0) + 1 + 4 + 1

    def recurse(x):
        gg = np.zeros(len(cal))
        for t in range(tt + 1, len(cal)):
            gg[t] = rho_cc * gg[t - 1] + x[t]
        return gg
    g1 = recurse(eta + np.nansum(sw.lag(f1, 1) * rho_T, 1) * np.where(np.isnan(sw.lag(f1, 1)).any(1), np.nan, 1))
    g2 = recurse(np.sum(sw.lag(f2, 1) * rho_T, 1))
    B, U, s = sw.var_ols(f2, cal, "1985-01", "2020-02", 6)
    Sig = U.T @ U / U.shape[0]
    bvec = Sig[:, 1] / Sig[1, 1]
    X = sw.lagmatrix(f2, range(1, 7))
    res = f2 - X @ B
    z = sw.smpl(cal, "2021-01", "2021-03")
    res_cf = res.copy(); res_cf[z] = res[z] - np.outer(res[z, 1], bvec)
    t1 = idx(cal, "2021-01")
    Mc = np.zeros((6 * n, 6 * n)); Mc[:n] = B.T; Mc[n:, :-n] = np.eye(5 * n)
    state = np.concatenate([f2[t1 - i] for i in range(1, 7)])
    f2cf = f2.copy(); f2cf[t1:] = np.nan
    for t in range(t1, len(cal)):
        state = Mc @ state + np.r_[res_cf[t], np.zeros(5 * n)]
        f2cf[t] = state[:n]
    g2cf = recurse(np.sum(sw.lag(f2cf, 1) * rho_T, 1))
    fit = fm["F"] @ lam.T + np.outer(fm["g"], Gam)
    fit_cf = (f1 @ lam.T + np.outer(g1, Gam)) + (f2cf @ lam.T + np.outer(g2cf, Gam))
    w = np.asarray((cal >= W24[0]) & (cal <= W24[-1])); t20 = idx(cal, "2020-12")
    out = dict(paths={})
    for k, desc in (("pce", NORM_NAMES[1]), ("goods", "PCE: Q Goods"), ("services", "PCE: Q Services"),
                    ("ur", "CPS: Unemployment Rate")):
        i = int(np.flatnonzero(meta["desc"] == desc)[0])
        Y = S[:, i] * sd[i]; Ycf = Y + (fit_cf[:, i] - fit[:, i]) * sd[i]
        y0 = pan["level"][t20, i] if k == "ur" else np.log(pan["level"][t20, i])
        out["paths"][k] = dict(data=np.cumsum(Y[w]) + y0, cf=np.cumsum(Ycf[w]) + y0)
    pce, ur = out["paths"]["pce"], out["paths"]["ur"]
    first5 = lambda v: str(W24[int(np.flatnonzero(v <= 5.0)[0])]) if (v <= 5.0).any() else None
    ip = int(np.flatnonzero(meta["desc"] == NORM_NAMES[1])[0])
    out.update(
        pce_gap_2022m12_pct=float(100 * (pce["data"][-1] - pce["cf"][-1])),
        pce_gap_by_month_pct=100 * (pce["data"] - pce["cf"]),
        ur_decline_rate_cf=float(-(12 / 9) * np.log(ur["cf"][11] / ur["cf"][2])),      # VAR_Ftilde_CounterFactual.m:187
        ur_decline_rate_dataline=float(-(12 / 9) * np.log(ur["data"][11] / ur["data"][2])),  # :188, the plotted line
        ur_gap_2021m12_pts=float(ur["cf"][11] - ur["data"][11]), ur_gap_2022m12_pts=float(ur["cf"][23] - ur["data"][23]),
        ur_gap_by_month_pts=ur["cf"] - ur["data"],
        first_month_ur_le_5=dict(data=first5(ur["data"]), cf=first5(ur["cf"])),
        pieces=dict(lam_pce=lam[ip].copy(), gam_pce=float(Gam[ip]), sd_pce=float(sd[ip]), B=B, bvec=bvec, Sig=Sig,
                    u2=res[z, 1].copy(), rho_cc=rho_cc, rho_cf=rho_cf, n=n,
                    largest_root=float(np.abs(np.linalg.eigvals(Mc)).max())))
    return out


def irf(B, n, H=24):
    A = [B[j * n:(j + 1) * n, :].T for j in range(6)]                 # f_t = sum_j A_j f_{t-j} + u_t
    Psi = [np.eye(n)]
    for h in range(1, H):
        Psi.append(sum(A[j - 1] @ Psi[h - j] for j in range(1, min(h, 6) + 1)))
    return Psi


def response(pc, H=24):
    """Response of log PCE (percent) to u2 = 1 in month 0, the other residuals moving by b_vec: F channel lam'Psi_h b
    and C^F channel Gam*dG_h, dG_h = rho_cc dG_{h-1} + rho_cf'Psi_{h-1} b (rho_cf active over the whole window)."""
    Psi = irf(pc["B"], pc["n"], H); v = [P_ @ pc["bvec"] for P_ in Psi]
    rF = np.array([pc["lam_pce"] @ x for x in v])
    dG = np.zeros(H)
    for h in range(1, H):
        dG[h] = pc["rho_cc"] * dG[h - 1] + pc["rho_cf"] @ v[h - 1]
    k = 100 * pc["sd_pce"]
    return k * rF, k * pc["gam_pce"] * dG


def gap_from(pc):
    """PCE gap at 2022m12 (percent) from the pieces: sum over the three zeroed months s of u2(s) times the response
    cumulated over the 24 - s months left to 2022m12. Equals the companion-form recursion exactly."""
    rF, rC = response(pc)
    cF, cC = np.cumsum(rF), np.cumsum(rC)
    gF = sum(pc["u2"][s] * cF[23 - s] for s in range(3)); gC = sum(pc["u2"][s] * cC[23 - s] for s in range(3))
    return float(gF + gC), float(gF), float(gC)


# ======================================================================= B1 accounting
PIECES5 = {"Lambda_pce": ("lam_pce",), "VAR_coefficients": ("B",), "b_vec": ("bvec",), "u2_2021m1_m3": ("u2",),
           "CF_term": ("gam_pce", "rho_cc", "rho_cf")}


def accounting(pa, pb, names, mix):
    """Swap pieces from run a (start) to run b (end). mix(sel) builds the piece set with the pieces in sel from b.
    Returns one-at-a-time swaps from each end, the interaction residuals, two sequential orders and Shapley values."""
    G = {}
    def val(sel):
        k = frozenset(sel)
        if k not in G:
            G[k] = gap_from(mix(k))[0]
        return G[k]
    full, none = frozenset(names), frozenset()
    total = val(full) - val(none)
    from_a = {k: val({k}) - val(none) for k in names}
    from_b = {k: val(full) - val(full - {k}) for k in names}
    seq = {}
    for lab, order in (("forward", list(names)), ("reverse", list(names)[::-1])):
        cur, steps = set(), {}
        for k in order:
            before = val(cur); cur.add(k); steps[k] = val(cur) - before
        seq[lab] = dict(order=order, steps=steps, sum=float(sum(steps.values())))
    m = len(names); shap = {}
    for k in names:
        others = [x for x in names if x != k]; s = 0.0
        for r in range(m):
            for c in itertools.combinations(others, r):
                wgt = math.factorial(r) * math.factorial(m - r - 1) / math.factorial(m)
                s += wgt * (val(set(c) | {k}) - val(set(c)))
        shap[k] = s
    return dict(start=val(none), end=val(full), total_change=total,
                one_at_a_time_from_start=from_a, interaction_from_start=total - sum(from_a.values()),
                one_at_a_time_from_end=from_b, interaction_from_end=total - sum(from_b.values()),
                sequential=seq, shapley=shap, shapley_sum=float(sum(shap.values())), n_evaluations=len(G))


def mix5(pa, pb):
    def f(sel):
        pc = dict(pa)
        for k in sel:
            for field in PIECES5[k]:
                pc[field] = pb[field]
        return pc
    return f


def invariant_mix(pa, pb):
    """Normalization-free split: shocks u2 versus propagation (F channel, C^F channel), via the response functions."""
    ra, rb = response(pa), response(pb)
    def f(sel):
        u2 = pb["u2"] if "u2_2021m1_m3" in sel else pa["u2"]
        rF = rb[0] if "propagation_F" in sel else ra[0]
        rC = rb[1] if "propagation_CF" in sel else ra[1]
        return dict(_u2=u2, _rF=rF, _rC=rC)
    return f


def gap_inv(pc):
    cF, cC = np.cumsum(pc["_rF"]), np.cumsum(pc["_rC"])
    return float(sum(pc["_u2"][s] * (cF[23 - s] + cC[23 - s]) for s in range(3)))


# ======================================================================= Figure 12 from the PDF
def pdftotext_words(page_no):
    html = subprocess.run(["pdftotext", "-f", str(page_no), "-l", str(page_no), "-bbox", str(PDF), "-"],
                          capture_output=True, text=True, check=True).stdout
    out = []
    for m in re.finditer(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]*)</word>', html):
        out.append((float(m[1]), float(m[2]), float(m[3]), float(m[4]), m[5]))
    return out


def tonum(s):
    s = s.replace("–", "-").replace("−", "-")
    return float(s) if re.fullmatch(r"-?\d+(\.\d+)?", s) else None


def fig12_lines():
    """Each subplot's solid black 'Data' line (Variable_Shock_Decomp_Figure_12.m:86, 103), y axis fitted on the tick
    marks paired with the tick labels that pdftotext prints beside them."""
    doc = pymupdf.open(PDF); out = []
    for pi, panels_ in ((30, "ABC"), (31, "DEF")):
        page = doc[pi]; ds = page.get_drawings(); words = pdftotext_words(pi + 1)
        rects = [it[1] for d in ds if d["type"] == "s" for it in d["items"] if it[0] == "re"]
        segs = [(it[1], it[2]) for d in ds if d["type"] == "s" and d.get("width", 1) < 0.75 for it in d["items"] if it[0] == "l"]
        lines = [d for d in ds if d["type"] == "s" and len(d["items"]) in (35, 29) and max(d["color"]) < 0.05
                 and d.get("dashes", "").strip().startswith("[]")]
        found = []
        for d in lines:
            pts = [d["items"][0][1]] + [it[2] for it in d["items"]]
            xs, ys = np.array([q.x for q in pts]), np.array([q.y for q in pts])
            r = [rr for rr in rects if rr.x0 - 1 <= xs.min() and xs.max() <= rr.x1 + 1 and rr.y0 - 1 <= ys.min() and ys.max() <= rr.y1 + 1]
            assert len(r) == 1, r
            found.append((r[0], pts, xs, ys))
        found.sort(key=lambda f: (round(f[0].y0, 1), f[0].x0))          # rows top to bottom, left column first
        assert len(found) == 6
        for j, (r, pts, xs, ys) in enumerate(found):
            # 0.5-pt horizontal segments starting on the left axis: 3-pt tick marks and the full-width zero line (the 1-pt,
            # 3.8-pt stubs drawn at zero in the left column are not ticks and are excluded by the width filter)
            ticks = sorted({round(a.y, 3) for a, b in segs if abs(a.y - b.y) < 1e-6 and abs(min(a.x, b.x) - r.x0) < 0.2
                            and abs(a.x - b.x) < 5 and r.y0 - 0.5 <= a.y <= r.y1 + 0.5})
            zl = sorted({round(a.y, 3) for a, b in segs if abs(a.y - b.y) < 1e-6 and abs(min(a.x, b.x) - r.x0) < 0.2
                         and abs(a.x - b.x) > 0.9 * (r.x1 - r.x0) and r.y0 - 0.5 <= a.y <= r.y1 + 0.5})
            labs = [((w[1] + w[3]) / 2, tonum(w[4])) for w in words if r.x0 - 9 <= w[2] <= r.x0 - 0.5
                    and r.y0 - 5 <= (w[1] + w[3]) / 2 <= r.y1 + 5 and tonum(w[4]) is not None]
            pairs = {}
            for src, ys_ in ((1, ticks), (0, zl)):                       # a short tick wins over the zero line
                for ty in ys_:
                    c = min(labs, key=lambda l: abs(l[0] - ty))
                    if abs(c[0] - ty) < 2.5 and (c[1] not in pairs or src > pairs[c[1]][1]):
                        pairs[c[1]] = (ty, src)
            n_zero_line_used = sum(v[1] == 0 for v in pairs.values())
            pairs = sorted((v[0], k_) for k_, v in pairs.items())
            assert len(pairs) >= 2 and len({p[1] for p in pairs}) == len(pairs), (pi, j, ticks, labs)
            sl, ic = np.polyfit([p[0] for p in pairs], [p[1] for p in pairs], 1)
            fit_err = float(np.abs(np.polyval([sl, ic], [p[0] for p in pairs]) - [p[1] for p in pairs]).max())
            n = len(pts)
            out.append(dict(panel=panels_[j // 2], window="2020m1-2022m12" if n == 36 else "2020m7-2022m12",
                            start="2020-01" if n == 36 else "2020-07", n=n, values=sl * ys + ic,
                            axis_range=float(abs(sl) * (r.y1 - r.y0)), ticks=[p[1] for p in pairs], tick_fit_err=fit_err,
                            zero_line_value=[float(sl * y + ic) for y in zl], zero_line_used_as_tick=n_zero_line_used,
                            x_step_cv=float(np.std(np.diff(xs)) / np.mean(np.diff(xs)))))
    return out


# ======================================================================= shift scan (construction and flagging rule fixed before looking)
def block_of(meta):
    out = []
    for d, c in zip(meta["desc"], meta["category"]):
        d = str(d)
        if d.startswith("CES: "): out.append("CES")
        elif d.startswith("CPS: "): out.append("CPS")
        elif d.startswith("HO: "): out.append("Housing")
        elif d.startswith("IP:Mk: "): out.append("IP Markets")
        elif d.startswith("IP:Ind: "): out.append("IP Industries")
        elif d.startswith("IP: "): out.append("IP Summary")
        elif c == "PCE Real Quantities": out.append("PCE")
        elif c == "Personal Income Real": out.append("Personal income")
        elif c == "Jolts": out.append("JOLTS")
        else: out.append("FRED-MD")
    return np.array(out)


def robust_z(x):
    v = x[~np.isnan(x)]
    med = np.median(v); iqr = np.subtract(*np.percentile(v, [75, 25]))
    return np.clip((x - med) / (iqr / 1.349), -5, 5)


def r2_shift(y, F, K):
    out = np.full(2 * K + 1, np.nan); T = len(y)
    for j, k in enumerate(range(-K, K + 1)):
        yy = np.full(T, np.nan)
        if k >= 0: yy[:T - k] = y[k:]
        else: yy[-k:] = y[:T + k]
        m = ~np.isnan(yy) & ~np.isnan(F).any(1)
        if m.sum() < 240: continue
        X = np.column_stack([np.ones(m.sum()), F[m]])
        e = yy[m] - X @ np.linalg.lstsq(X, yy[m], rcond=None)[0]
        out[j] = 1 - (e ** 2).sum() / ((yy[m] - yy[m].mean()) ** 2).sum()
    return out


def scan(pan, blk, moved, K=300, NF=3):
    W = np.asarray((CAL_M >= P("1959-02")) & (CAL_M <= P("2019-12")))
    meta = pan["meta"]
    Z = np.column_stack([robust_z(pan["trans"][W, j]) for j in range(len(meta))])
    cover = (~np.isnan(Z)).mean(0)
    res = {"blocks": {}, "series": {}, "curves": {}}
    for b in sorted(set(blk)):
        if b == "JOLTS": continue
        rest = (blk != b) & (blk != "JOLTS") & (cover == 1.0)
        Zr = Z[:, rest]; Zr = (Zr - Zr.mean(0)) / Zr.std(0)
        u, s_, vt = np.linalg.svd(Zr, full_matrices=False)
        F = u[:, :NF] * s_[:NF]
        mine = (blk == b) & (cover >= 0.6)
        Zb = Z[:, mine]
        Cb = pd.DataFrame(Zb).corr().to_numpy()
        wv = np.linalg.eigh(np.nan_to_num(Cb))[1][:, -1]
        num_ = np.nansum(Zb * wv, 1); den = (~np.isnan(Zb) * np.abs(wv)).sum(1)
        p = np.where((~np.isnan(Zb)).mean(1) >= 0.5, num_ / np.where(den > 0, den, np.nan), np.nan)
        r = r2_shift(p, F, K)
        ks = int(np.nanargmax(r)) - K
        res["blocks"][b] = dict(n_series=int((blk == b).sum()), n_scanned=int(mine.sum()), r2_0=float(r[K]), kstar=ks,
                                r2_kstar=float(np.nanmax(r)), gain=float(np.nanmax(r) - r[K]),
                                flagged=bool(abs(ks) >= 12 and np.nanmax(r) - r[K] >= 0.10),
                                r2_max_off0=float(np.nanmax(np.r_[r[:K - 6], r[K + 7:]])),
                                r2_at_240=float(r[K + 240]), r2_at_m240=float(r[K - 240]))
        if b in ("IP Markets", "IP Industries"):
            res["curves"][b] = r
        for j in np.flatnonzero(blk == b):
            if cover[j] < 0.6: continue
            rj = r2_shift(Z[:, j], F, K); kj = int(np.nanargmax(rj)) - K
            res["series"][meta.loc[j, "name"]] = dict(block=b, moved=bool(moved[j]), r2_0=float(rj[K]), kstar=kj,
                                                      r2_kstar=float(np.nanmax(rj)), r2_at_240=float(rj[K + 240]),
                                                      flagged=bool(abs(kj) >= 12 and np.nanmax(rj) - rj[K] >= 0.10))
    return res


# ======================================================================= helpers for B3, B6, B7
def nfac_unbalanced(pan, kmax):
    """Number_of_Factor_Statistics.m:10-22 with bai_ng.m:8-9 (IC_p2 penalty), estimator as swlib.n_factor_stats
    (alternating least squares to full convergence; factor_estimation_ls is missing from the package)."""
    S = pan["std"][pan["pre"]][:, pan["meta"]["Code_3"].to_numpy() == 1]
    rows = []
    for k in range(1, kmax + 1):
        f, lam, ssr, tss, nobs, nt = sw.ls_factors(S, k, tight=True)
        nbar = nobs / nt; g = np.log(min(nbar, nt)) * (nbar + nt) / nobs
        rows.append(dict(k=k, ssr=ssr, tss=tss, trace_r2=1 - ssr / tss, bn=float(np.log(ssr / nobs) + k * g), g=float(g),
                         nobs=nobs, nt=nt))
    return rows


def smooth_at(panq, i, date):
    """Trend_Change_AndScatter.m:57-79: one-sided exponential average (0.95) of Trans_OA through `date`, x400 for codes 2, 5."""
    y = panq["trans_oa"][:, i]; ii = idx(CAL_Q, date)
    v = y[:ii + 1]; v = v[~np.isnan(v)]
    wts = 0.95 ** np.arange(len(v))[::-1]
    code = int(panq["meta"].loc[i, "Code_2"])
    return float((wts / wts.sum()) @ v) * (400 if code in (2, 5) else 1)


TABLE3 = [("Gross domestic product", "A191RA3Q086SBEA", 2.42, 2.51), ("Labor productivity", "OPHNFB", 1.68, 1.67),
          ("CES: total nonfarm", "PAYEMS", 1.32, 1.43), ("CES: goods producing", "USGOOD", 0.95, 1.09),
          ("CES: GD manufacturing", "MANEMP", 0.42, 0.47), ("CES: private service producing", "CES0800000001", 1.64, 1.63),
          ("CES: SE wholesale trade", "USWTRADE", 0.49, 1.03), ("CES: SE retail trade", "USTRADE", 0.18, 0.33),
          ("CES: SE professional and business services", "USPBS", 1.94, 1.71), ("CES: government", "USGOVT", 0.51, 0.92),
          ("PCE total", "Qpceall", 2.42, 2.73), ("PCE goods", "Qpcegoods", 3.35, 3.30), ("PCE durable goods", "Qpcegdsdur", 5.27, 4.89),
          ("PCE nondurable goods", "Qpcegdsnd", 2.40, 2.49), ("PCE services", "Qpceservices", 1.97, 2.47),
          ("IP total index", "INDPRO", 0.56, 0.49), ("IP consumer goods", "IPCONGD", 2.79, 1.53), ("IP materials", "IPMAT", 5.05, 2.68),
          ("IP manufacturing", "IPMANSICS", 4.94, 2.55), ("Gross private domestic investment", "A006RA3Q086SBEA", 3.50, 3.41),
          ("Government consumption and investment", "B822RA3Q086SBEA", 1.54, 1.87), ("Personal income", "PI", 2.62, 2.30),
          ("Personal income excluding transfers", "W875RX1", 2.59, 2.31)]   # p. 333: name, mnemonic, 2019:Q4, "2023:Q3"

VS_NAMES = dict(ur="UNRATE", emp="PAYEMS", pce="Qpceall", serv="Qpceservices", dur="Qpcegdsdur", hs="HOUST")
VS_PUB = dict(ur=95, emp=97, pce=75, serv=73, dur=37, hs=56)          # p. 299


def var_shares(pan, fm):
    """The nine candidate definitions of the p. 299 variance shares: the COVID-shock part of a
    series = projection on eta^C lags 0-4 over 2020m3-2024m9, shares over 2020m3-2021m12."""
    cal, meta, Y = pan["cal"], pan["meta"], pan["std"]
    eta, _ = sw.c_shock(fm, cal)
    X = sw.lagmatrix(eta, range(5))
    fg = fm["F"] @ fm["lam"].T + np.outer(fm["g"], fm["Gam"])
    W = sw.smpl(cal, "2020-03", "2021-12"); s = sw.smpl(cal, "2020-03", "2024-09"); c0 = sw.smpl(cal, "2020-01", "2024-09")
    out = {}
    for k, nm in VS_NAMES.items():
        i = int(np.flatnonzero(meta["name"] == nm)[0])
        xc = np.zeros(len(cal)); xc[s] = X[s] @ sw.ols(fg[s, i], X[s])
        xy = np.zeros(len(cal)); xy[s] = X[s] @ sw.ols(Y[s, i], X[s])
        y = Y[:, i]; r = {}
        r["A_1-SSR/SS"] = 1 - ((y[W] - xc[W]) ** 2).sum() / (y[W] ** 2).sum()
        r["B_demeaned"] = 1 - ((y[W] - xc[W]) ** 2).sum() / ((y[W] - y[W].mean()) ** 2).sum()
        r["C_corr2"] = np.corrcoef(y[W], xc[W])[0, 1] ** 2
        r["D_SSc/SS"] = (xc[W] ** 2).sum() / (y[W] ** 2).sum()
        r["E_direct"] = 1 - ((y[W] - xy[W]) ** 2).sum() / (y[W] ** 2).sum()
        r["F_varxc/vary"] = xc[W].var() / y[W].var()
        L = np.cumsum(np.where(c0, y, 0)); Lc = np.cumsum(np.where(c0, xc, 0))
        r["G_level_1-SSR/SSdm"] = 1 - ((L[W] - Lc[W]) ** 2).sum() / ((L[W] - L[W].mean()) ** 2).sum()
        r["H_level_corr2"] = np.corrcoef(L[W], Lc[W])[0, 1] ** 2
        r["I_level_1-SSR/SS"] = 1 - ((L[W] - Lc[W]) ** 2).sum() / (L[W] ** 2).sum()
        out[k] = {d: 100 * float(v) for d, v in r.items()}
    return out


# ======================================================================= main
def main():
    R, timing = {}, {}
    t = time.time()
    PAN = {}
    for mode in ("code", "fixed"):
        PAN[(mode, 70)] = panels(mode, M70, Q70)
        PAN[(mode, 84)] = panels(mode, M84, Q84)
    timing["panels"] = time.time() - t
    meta = PAN[("code", 70)][0]["meta"]
    Lc, Lf = PAN[("code", 70)][0]["level"], PAN[("fixed", 70)][0]["level"]
    moved = np.array([not (np.array_equal(np.isnan(Lc[:-1, j]), np.isnan(Lf[:-1, j]))
                           and np.allclose(np.nan_to_num(Lc[:-1, j]), np.nan_to_num(Lf[:-1, j]))) for j in range(Lc.shape[1])])
    inc77 = meta["Code_3"].to_numpy() == 1
    MOVED19 = meta.loc[moved & inc77, "name"].tolist()
    assert moved.sum() == 32 and len(MOVED19) == 19 and inc77.sum() == 77

    # ---------------------------------------------------------- the model grid (B1, B2, B5, B6)
    t = time.time()
    CELLS = {}
    def run_cell(mode, nf, rule, sample=70, drop=(), est84=False):
        pan, panq = PAN[(mode, sample)]
        est_m, est_q = (M84, Q84) if (sample == 84 or est84) else (M70, Q70)
        fm = fmx(pan, nf, est_m, OOS_M, NORM_M, tight=(rule == "tight"), drop=drop)
        fq = fmx(panq, nf, est_q, OOS_Q, NORM_Q, tight=(rule == "tight"), drop=drop)
        cf = cfx(pan, fm, CAL_M, str(est_m[0]))
        mm, mq = pan["meta"], panq["meta"]
        gm = {k: float(fm["Gam"][int(np.flatnonzero(mm["name"] == v)[0])]) for k, v in ROWS2A.items()}
        iq = {k: int(np.flatnonzero(mq["desc"].str.strip() == v)[0]) for k, v in ROWS2B.items()}
        tq1 = idx(CAL_Q, "2020Q1")
        gq = {k: float(fq["Gam"][i]) for k, i in iq.items()}
        gq1 = {k: float(fq["Gam"][i] * fq["g"][tq1]) for k, i in iq.items()}
        ig, isv = (int(np.flatnonzero(mm["name"] == n)[0]) for n in ("Qpcegoods", "Qpceservices"))
        sd = pan["sdev"]
        return dict(fm=fm, fq=fq, cf=cf, gam_m=gm, gam_q=gq, gam_q_2020Q1=gq1, n_est_m=fm["n_est"], n_est_q=fq["n_est"],
                    ratio_sd_units=float(-fm["Gam"][isv] / fm["Gam"][ig]),
                    ratio_growth_units=float(-(fm["Gam"][isv] / fm["Gam"][ig]) * (sd[ig] / sd[isv])))
    for mode in ("code", "fixed"):
        for nf in (1, 2, 3, 4):
            for rule in ("theirs", "tight"):
                CELLS[(mode, nf, rule, "base")] = run_cell(mode, nf, rule)
        for nf in (2, 3):
            for rule in ("theirs", "tight"):
                CELLS[(mode, nf, rule, "1984")] = run_cell(mode, nf, rule, sample=84)
                CELLS[(mode, nf, rule, "1984est")] = run_cell(mode, nf, rule, est84=True)
                CELLS[(mode, nf, rule, "drop19")] = run_cell(mode, nf, rule, drop=MOVED19)
    timing["grid"] = time.time() - t
    cname = lambda c: f"{c[0]}_{c[1]}F_{c[2]}_{c[3]}"
    PUBC, COR3, COR2 = ("code", 3, "theirs", "base"), ("fixed", 3, "theirs", "base"), ("fixed", 2, "theirs", "base")

    # internal checks against swlib: factor model and counterfactual
    chk = {}
    for mode in ("code", "fixed"):
        pan, panq = PAN[(mode, 70)]
        for nf in (2, 3):
            for tight in (False, True):
                a = sw.factor_model(pan, nf, M70, OOS_M, NORM_M, tight=tight)
                b = CELLS[(mode, nf, "tight" if tight else "theirs", "base")]["fm"]
                aq = sw.factor_model(panq, nf, Q70, OOS_Q, NORM_Q, monthly=False, tight=tight)
                bq = CELLS[(mode, nf, "tight" if tight else "theirs", "base")]["fq"]
                ca = sw.counterfactual(pan, a, CAL_M); cb = CELLS[(mode, nf, "tight" if tight else "theirs", "base")]["cf"]
                chk[f"{mode}_{nf}F_{'tight' if tight else 'theirs'}"] = dict(
                    gam_m=float(np.abs(a["Gam"] - b["Gam"]).max()), gam_q=float(np.abs(aq["Gam"] - bq["Gam"]).max()),
                    F=float(np.nanmax(np.abs(a["F"] - b["F"]))),
                    pce_gap=abs(ca["pce_gap_2022m12_pct"] - cb["pce_gap_2022m12_pct"]),
                    paths=max(float(np.abs(np.array(ca[k][s]) - cb["paths"][k][s]).max()) for k in ("pce", "goods", "services", "ur") for s in ("data", "cf")),
                    gap_from_pieces=abs(gap_from(cb["pieces"])[0] - cb["pce_gap_2022m12_pct"]))
    chk_max = max(max(v.values()) for v in chk.values())
    assert chk_max < 1e-9, chk
    # invariance of Gamma and of the counterfactual to the IP-total normalization of F3 (code: rotate F3 freely)
    pan = PAN[("code", 70)][0]; fmA = CELLS[PUBC]["fm"]
    Rm = np.array([[1.3, 0.2, -0.4], [0, 1.0, 0], [0.37, -0.81, 2.5]])   # second row e2: keeps PCE's loading row at e2
    fmR = dict(fmA); fmR["F"] = fmA["F"] @ Rm.T; fmR["lam"] = fmA["lam"] @ np.linalg.inv(Rm)
    cfR = cfx(pan, fmR, CAL_M, "1970-01")
    inv_gap = max(abs(cfR["pce_gap_2022m12_pct"] - CELLS[PUBC]["cf"]["pce_gap_2022m12_pct"]),
                  abs(cfR["ur_gap_2022m12_pts"] - CELLS[PUBC]["cf"]["ur_gap_2022m12_pts"]))
    inv_dB = float(np.abs(cfR["pieces"]["B"] - CELLS[PUBC]["cf"]["pieces"]["B"]).max())

    # ---------------------------------------------------------- B1: accounting
    t = time.time()
    pubf16 = sw.published_fig16()
    cfA = CELLS[PUBC]["cf"]
    f16gap = max(float(np.abs(cfA["paths"][k][s] - pubf16[k][s]).max()) for k in pubf16 for s in ("data", "cf"))
    B1 = {"by_cell": {}, "accounting": {}, "plot": {}}
    for c in [x for x in CELLS if x[3] == "base" and x[1] in (2, 3)]:
        cf = CELLS[c]["cf"]; pc = cf["pieces"]
        rF, rC = response(pc); g, gF, gC = gap_from(pc)
        B1["by_cell"][cname(c)] = dict(
            pce_gap_2022m12_pct=cf["pce_gap_2022m12_pct"], gap_F_channel=gF, gap_CF_channel=gC,
            cum_response_pct_per_unit_u2={"12m": float((rF + rC)[:12].sum()), "24m": float((rF + rC).sum())},
            cum_response_F_channel={"12m": float(rF[:12].sum()), "24m": float(rF.sum())},
            cum_response_CF_channel={"12m": float(rC[:12].sum()), "24m": float(rC.sum())},
            sd_u2=float(np.sqrt(pc["Sig"][1, 1])),
            cum_response_pct_per_sd_u2={"12m": float((rF + rC)[:12].sum() * np.sqrt(pc["Sig"][1, 1])),
                                        "24m": float((rF + rC).sum() * np.sqrt(pc["Sig"][1, 1]))},
            u2_2021m1_m3=pc["u2"], u2_in_sd=pc["u2"] / np.sqrt(pc["Sig"][1, 1]), largest_root=pc["largest_root"],
            lam_pce=pc["lam_pce"], gam_pce=pc["gam_pce"], bvec=pc["bvec"], rho_cc=pc["rho_cc"], rho_cf=pc["rho_cf"],
            sd_pce=pc["sd_pce"])
    for lab, a, b in (("theirs_3F_asread_to_3F_corrected", PUBC, COR3),
                      ("tight_3F_asread_to_3F_corrected", ("code", 3, "tight", "base"), ("fixed", 3, "tight", "base"))):
        pa, pb = CELLS[a]["cf"]["pieces"], CELLS[b]["cf"]["pieces"]
        assert abs(pa["sd_pce"] - pb["sd_pce"]) < 1e-15
        B1["accounting"][lab + "_five_pieces"] = accounting(pa, pb, list(PIECES5), mix5(pa, pb))
    for lab, a, b in (("theirs_3F_asread_to_3F_corrected", PUBC, COR3), ("theirs_3F_asread_to_2F_corrected", PUBC, COR2),
                      ("tight_3F_asread_to_3F_corrected", ("code", 3, "tight", "base"), ("fixed", 3, "tight", "base")),
                      ("tight_3F_asread_to_2F_corrected", ("code", 3, "tight", "base"), ("fixed", 2, "tight", "base"))):
        pa, pb = CELLS[a]["cf"]["pieces"], CELLS[b]["cf"]["pieces"]
        mix = invariant_mix(pa, pb)
        names = ["u2_2021m1_m3", "propagation_F", "propagation_CF"]
        G = {}
        def val(sel):
            k = frozenset(sel)
            if k not in G: G[k] = gap_inv(mix(k))
            return G[k]
        full = frozenset(names); total = val(full) - val(frozenset())
        shap = {}
        for k in names:
            others = [x for x in names if x != k]; s = 0.0
            for r in range(3):
                for cmb in itertools.combinations(others, r):
                    s += math.factorial(r) * math.factorial(2 - r) / 6 * (val(set(cmb) | {k}) - val(set(cmb)))
            shap[k] = s
        fa = {k: val({k}) - val(frozenset()) for k in names}; fb = {k: val(full) - val(full - {k}) for k in names}
        B1["accounting"][lab + "_invariant"] = dict(
            start=val(frozenset()), end=val(full), total_change=total, one_at_a_time_from_start=fa,
            interaction_from_start=total - sum(fa.values()), one_at_a_time_from_end=fb, interaction_from_end=total - sum(fb.values()),
            shapley=shap, shapley_sum=float(sum(shap.values())),
            pieces_note="u2 = PCE-factor VAR residuals 2021m1-m3 (PCE SD units); propagation_F = lam_pce'Psi_h b_vec; "
                        "propagation_CF = Gam_pce x C^F response; all three are invariant to the normalization of F1 and F3")
    for c, lab in ((PUBC, "asread_3F"), (COR3, "corrected_3F"), (COR2, "corrected_2F")):
        rF, rC = response(CELLS[c]["cf"]["pieces"])
        B1["plot"][lab] = dict(horizon_months=list(range(1, 25)), cum_response_pct_per_unit_u2=np.cumsum(rF + rC),
                               dates=[str(x) for x in W24], pce_gap_by_month_pct=CELLS[c]["cf"]["pce_gap_by_month_pct"])
    B1["plot"]["compare"] = {f"{lab}_vs_asread_3F": dict(
        cum_response=line_cmp(B1["plot"]["asread_3F"]["cum_response_pct_per_unit_u2"], B1["plot"][lab]["cum_response_pct_per_unit_u2"]),
        pce_gap_by_month=line_cmp(B1["plot"]["asread_3F"]["pce_gap_by_month_pct"], B1["plot"][lab]["pce_gap_by_month_pct"]))
        for lab in ("corrected_3F", "corrected_2F")}
    gpub = CELLS[PUBC]["cf"]["pce_gap_2022m12_pct"]
    R["B1_accounting"] = key(
        "Accounting for the PCE gap at 2022m12 (VAR_Ftilde_CounterFactual.m:32-108, decompose_f_and_g.m:1-47): gap = 100 sd_pce "
        "sum_s u2(s) x cumulated response; pieces swapped between the as-read and corrected runs: PCE's loadings (In_Sample_Rslt.m:49-67), "
        "VAR(6) coefficients (:41-47), b_vec (:52), 2021m1-m3 residuals (:54-69), C^F term (Gam_pce, rho_cc, rho_cf; :88-96)",
        B1, "as-read gap rounds to the printed 5.3 (p. 338); as-read Fig 16 lines within 5e-5 of the PDF paths; pieces formula "
        "equals the companion recursion within 1e-9", dict(gap_vs_print=abs(gpub - 5.3), fig16_paths=f16gap, pieces_vs_recursion=chk_max),
        "pass" if (round(gpub, 1) == 5.3 and f16gap < 5e-5) else "fail",
        "PCE's loading row on F is (0,1,0) under both datings by the unit-effect normalization, so its swap contributes exactly zero. "
        "The five-piece swap mixes factor spaces and depends on the normalization of F1 and F3 (identical rule in both datings); "
        "the invariant split (u2, F propagation, C^F propagation) does not. Rotating F3 freely changes the gap by "
        f"{inv_gap:.2e} (normalization invariance check). Cumulated responses are in percent of log PCE per unit u2 (u2 in PCE "
        "pre-COVID SD units); '12m' sums horizons 0-11, '24m' horizons 0-23.")
    timing["B1"] = time.time() - t

    # ---------------------------------------------------------- B2: robustness of the headline set
    t = time.time()
    B2 = {"cells": {}}
    HEAD = ["pce_gap_2022m12_pct", "ur_gap_2021m12_pts", "ur_gap_2022m12_pts", "ur_decline_rate_cf"]
    for c, v in CELLS.items():
        cf = v["cf"]
        row = {h: (cf[h] if cf is not None else None) for h in HEAD}
        row.update({f"gam_{k}": x for k, x in v["gam_m"].items()}); row.update({f"gam_{k}": x for k, x in v["gam_q"].items()})
        row.update(n_est_monthly=v["n_est_m"], n_est_quarterly=v["n_est_q"],
                   ur_decline_rate_dataline=cf["ur_decline_rate_dataline"] if cf else None,
                   first_month_ur_le_5=cf["first_month_ur_le_5"] if cf else None)
        B2["cells"][cname(c)] = row
    hk = HEAD + [f"gam_{k}" for k in ROWS2A] + [f"gam_{k}" for k in ROWS2B]
    def rng(filt):
        out = {}
        for h in hk:
            vals = [B2["cells"][cname(c)][h] for c in CELLS if filt(c) and B2["cells"][cname(c)][h] is not None]
            out[h] = dict(min=min(vals), max=max(vals), n=len(vals))
        return out
    B2["range_corrected_2F_3F_base_1984_1984est_both_rules"] = rng(lambda c: c[0] == "fixed" and c[1] in (2, 3) and c[3] != "drop19")
    B2["range_asread_2F_3F_base_1984_1984est_both_rules"] = rng(lambda c: c[0] == "code" and c[1] in (2, 3) and c[3] != "drop19")
    B2["range_corrected_3F_base_1984_1984est_both_rules"] = rng(lambda c: c[0] == "fixed" and c[1] == 3 and c[3] != "drop19")
    B2["range_corrected_2F_3F_base_both_rules"] = rng(lambda c: c[0] == "fixed" and c[1] in (2, 3) and c[3] == "base")
    B2["paired_change_corrected_minus_asread"] = {}
    for c in CELLS:
        if c[0] != "fixed": continue
        a_, f_ = B2["cells"][cname(("code",) + c[1:])], B2["cells"][cname(c)]
        B2["paired_change_corrected_minus_asread"][cname(c)[6:]] = {h: (f_[h] - a_[h]) if (f_[h] is not None and a_[h] is not None) else None
                                                                    for h in hk}
    pubrow = B2["cells"][cname(PUBC)]
    gaps2 = {k: abs(pubrow[f"gam_{k}"] - PUB2[k]) for k in PUB2}
    gaps2.update(pce_gap=abs(pubrow["pce_gap_2022m12_pct"] - 5.3), ur_rate_cf=abs(pubrow["ur_decline_rate_cf"] - 0.37),
                 ur_rate_dataline=abs(pubrow["ur_decline_rate_dataline"] - 0.53))
    worst = max(gaps2, key=gaps2.get)
    fail2 = [k for k, g in gaps2.items() if g > 0.05 + 1e-12]
    R["B2_robust"] = key(
        "Headline set (PCE gap 2022m12; UR gap cf-minus-data at 2021m12, 2022m12; counterfactual UR decline rate 2021m3-m12; Gam for "
        "total PCE, goods, services (monthly, C=1 in 2020m4) and GDP, employment, productivity, UR, participation (quarterly, C=1 in "
        "2020Q2 as OOS_Sample_Rslt.m:110-116)) for dating x factors 1-4 x stopping rule (fac_est_ols.m:3 vs full convergence), "
        "pre-COVID sample from 1984m1/1984Q1 (First_Obs_est in Read_and_transform_data_m.m:21, _q.m:21; p. 318: '1984'), the same "
        "with transformations kept on 1970 ('1984est'), and the 19 misdated factor series moved out of estimation (Code_3 -> 2) "
        "with 2 and 3 factors",
        B2, "published cell rounds to the print: Table 2 to one decimal (half-width 0.05), 5.3, 0.37, 0.53",
        dict(largest=gaps2[worst], which=worst, all=gaps2), "pass" if not fail2 else "partial",
        f"Entries outside the rounding band in the published cell: {fail2 or 'none'}. One factor: no counterfactual (b_vec needs "
        "the PCE factor, VAR_Ftilde_CounterFactual.m:52). Four factors: F1-F3 normalized as theirs, F4 as estimated (their "
        "normalization list has three series, In_Sample_Rslt.m:41-45, so their code stops at n_fac = 4); Gamma and the counterfactual "
        "do not depend on that choice. '1984' run: First_Obs_est = 1984m1, so transformations (outlier adjustment, trend, SD, "
        "sign), factors and the C recursion start at 1984m1; '1984est': only factor estimation and the C recursion start there. "
        "The VAR sample 1985m1-2020m2 is theirs in both. With the 19 moved out of estimation the two datings coincide except for the 32 series' own "
        "loadings. UR gap > 0 means the counterfactual rate is higher.")
    timing["B2"] = time.time() - t

    # ---------------------------------------------------------- B3: the misdated block as a factor
    t = time.time()
    pre = np.asarray((CAL_M >= M70[0]) & (CAL_M <= M70[1]))
    Sc, Sf = PAN[("code", 70)][0]["std"], PAN[("fixed", 70)][0]["std"]
    ok = pre & ~np.isnan(Sc[:, inc77]).any(1) & ~np.isnan(Sf[:, inc77]).any(1)
    Bin = moved[inc77]
    B3 = dict(window=[str(CAL_M[ok][0]), str(CAL_M[ok][-1]), int(ok.sum())], N_A=int((~Bin).sum()), N_B=int(Bin.sum()), by_dating={})
    NF = {}
    for mode in ("code", "fixed"):
        pan = PAN[(mode, 70)][0]
        X = pan["std"][ok][:, inc77]; T_, N_ = X.shape
        C = np.corrcoef(X, rowvar=False)
        w, V = np.linalg.eigh(C); w, V = w[::-1], V[:, ::-1]
        wa = np.linalg.eigvalsh(np.corrcoef(X[:, ~Bin], rowvar=False))[::-1]
        wb = np.linalg.eigvalsh(np.corrcoef(X[:, Bin], rowvar=False))[::-1]
        union = np.sort(np.r_[wa, wb])[::-1]
        off = lambda M_: np.abs(M_[~np.eye(M_.shape[0], dtype=bool)])
        g = (N_ + T_) / (N_ * T_) * np.log(min(N_, T_))
        thr = [dict(k_to_kplus1=f"{k}->{k + 1}", eig_kplus1=float(w[k]), threshold=float((np.exp(g) - 1) * w[k + 1:].sum()),
                    add=bool(w[k] > (np.exp(g) - 1) * w[k + 1:].sum())) for k in range(0, 7)]
        Z = (X - X.mean(0)) / X.std(0, ddof=1); s2 = np.linalg.svd(Z, compute_uv=False) ** 2
        ic = [float(np.log((s2.sum() - s2[:k].sum()) / (N_ * T_)) + k * g) for k in range(0, 9)]
        fm = CELLS[(mode, 3, "theirs", "base")]["fm"]; F = fm["F"]
        r2 = {"F12": {}, "F123": {}}
        for lab, cols in (("F12", [0, 1]), ("F123", [0, 1, 2])):
            vals = []
            for i in np.flatnonzero(inc77):
                y = pan["std"][pre, i]; Xf = F[pre][:, cols]; m = ~np.isnan(y)
                e = y[m] - Xf[m] @ sw.ols(y[m], Xf[m]); vals.append(1 - (e ** 2).sum() / (y[m] ** 2).sum())
            r2[lab] = np.array(vals)
        ip19 = np.flatnonzero(moved & inc77)
        Xr = np.column_stack([np.ones(pre.sum()), pan["std"][pre][:, ip19]]); yr = F[pre, 2]; m = ~np.isnan(Xr).any(1)
        er = yr[m] - Xr[m] @ sw.ols(yr[m], Xr[m])
        Zb = (X[:, Bin] - X[:, Bin].mean(0)) / X[:, Bin].std(0, ddof=1)
        pcB = np.linalg.svd(Zb, full_matrices=False)[0][:, 0]
        NF[mode] = nfac_unbalanced(pan, 7)
        ub = [dict(k_to_kplus1=f"{a['k']}->{b['k']}", marginal_trace_r2=float((a["ssr"] - b["ssr"]) / a["tss"]),
                   threshold=float((np.exp(b["g"]) - 1) * b["ssr"] / b["tss"]), add=bool(a["ssr"] / b["ssr"] > np.exp(b["g"])))
              for a, b in zip(NF[mode][:-1], NF[mode][1:])]
        B3["by_dating"][mode] = dict(
            top6_eig=w[:6], eigA_top4=wa[:4], eigB_top4=wb[:4], union_top6=union[:6],
            union_max_abs_gap_top6=float(np.abs(union[:6] - w[:6]).max()),
            B_share_of_eigvec=[float((V[Bin, k] ** 2).sum()) for k in range(3)],
            mean_abs_corr_A_B=float(np.abs(C[np.ix_(~Bin, Bin)]).mean()), mean_abs_corr_within_A=float(off(C[np.ix_(~Bin, ~Bin)]).mean()),
            mean_abs_corr_within_B=float(off(C[np.ix_(Bin, Bin)]).mean()),
            balanced_bai_ng=dict(g=float(g), ic_p2_k0_to_8=ic, argmin_k1_to_8=int(np.argmin(ic[1:]) + 1), thresholds=thr),
            unbalanced_bai_ng=dict(rows=[{k_: v_ for k_, v_ in r_.items() if k_ in ("k", "trace_r2", "bn", "g")} for r_ in NF[mode]],
                                   argmin=int(np.argmin([r_["bn"] for r_ in NF[mode]]) + 1), thresholds=ub),
            r2_F12_mean_B19=float(r2["F12"][Bin].mean()), r2_F12_mean_A58=float(r2["F12"][~Bin].mean()),
            r2_F3_increment_mean_B19=float((r2["F123"] - r2["F12"])[Bin].mean()),
            r2_F3_increment_mean_A58=float((r2["F123"] - r2["F12"])[~Bin].mean()),
            F3_on_19_R2=float(1 - (er ** 2).sum() / ((yr[m] - yr[m].mean()) ** 2).sum()),
            abs_corr_F_with_blockPC1=[float(abs(np.corrcoef(F[ok][:, k], pcB)[0, 1])) for k in range(3)])
    agg = {}
    i_t = int(np.flatnonzero(meta["name"] == "INDPRO")[0])
    for mode in ("code", "fixed"):
        tr = PAN[(mode, 70)][0]["trans"]
        for nm in ("IPMAN", "IPMANSICS", "IPCONGD", "IPMAT"):
            j = int(np.flatnonzero(meta["name"] == nm)[0])
            for wl, a, b in (("1972m1-2019m12", "1972-01", "2019-12"), ("1972m2-2019m12", "1972-02", "2019-12"),
                             ("1992m2-2019m12", "1992-02", "2019-12")):
                ww = sw.smpl(CAL_M, a, b); x, y = tr[ww, i_t], tr[ww, j]; mm_ = ~np.isnan(x) & ~np.isnan(y)
                cw = CAL_M[ww][mm_]
                agg[f"{mode}_{nm}_{wl}"] = dict(corr=float(np.corrcoef(x[mm_], y[mm_])[0, 1]), n=int(mm_.sum()),
                                                 first=str(cw[0]), last=str(cw[-1]))
    B3["aggregate_vs_component_growth_corr"] = agg
    bc = B3["by_dating"]["code"]
    R["B3_block"] = key(
        "Correlation matrix of the 77 factor series (Code_3 = 1) on the balanced window where all are observed in both datings; "
        "eigenvalues, A (58) / B (19) block union, eigenvector mass on B, cross-block correlation; uncentered R2 of each series on "
        "F1,F2 and the increment from F3 (their 3F model, In_Sample_Rslt.m:12-67); Bai-Ng IC_p2 (bai_ng.m:8-9) on balanced PCs and "
        "on the unbalanced 1970m1-2020m2 panel (Number_of_Factor_Statistics.m:10-22, full convergence), with the threshold for one "
        "more factor; monthly log growth of INDPRO (G17_Summary, correctly read) against four components",
        B3, "as read the criterion should pick 2 or 3 (p. 318: indifferent between two and three)",
        dict(balanced_argmin=bc["balanced_bai_ng"]["argmin_k1_to_8"], unbalanced_argmin=bc["unbalanced_bai_ng"]["argmin"],
             unbalanced_bn_gap_3_minus_2=bc["unbalanced_bai_ng"]["rows"][2]["bn"] - bc["unbalanced_bai_ng"]["rows"][1]["bn"]),
        "pass" if bc["balanced_bai_ng"]["argmin_k1_to_8"] in (2, 3) and bc["unbalanced_bai_ng"]["argmin"] in (2, 3) else "fail",
        "Threshold rule: IC_p2 prefers k+1 to k iff eig_{k+1} > (e^g - 1) sum_{j>k+1} eig_j (balanced), iff SSR_k/SSR_{k+1} > e^g "
        "(unbalanced; shown as marginal trace R2 against (e^g - 1)(1 - R2_{k+1})). Aggregate correlations: pairwise-complete "
        "months inside each window; as read IPMAN, IPCONGD and IPMAT start later in the panel than in the sheet.")
    timing["B3"] = time.time() - t

    # ---------------------------------------------------------- B4: shift scan
    t = time.time()
    blk = block_of(meta)
    SC = {mode: scan(PAN[(mode, 70)][0], blk, moved) for mode in ("code", "fixed")}
    B4 = {"rule": "flag when |k*| >= 12 months and R2(k*) - R2(0) >= 0.10 (fixed before looking)",
          "window": "1959m2-2019m12; series = Trans (before outlier adjustment), median/IQR z-scores clipped at +-5; rest-of-panel "
                    "factors = first 3 PCs of the other blocks' complete series; JOLTS skipped (starts 2000m12)"}
    for mode in ("code", "fixed"):
        ser = SC[mode]["series"]; fl = [n for n, d in ser.items() if d["flagged"]]
        B4[mode] = dict(blocks=SC[mode]["blocks"], flagged_blocks=[b for b, d in SC[mode]["blocks"].items() if d["flagged"]],
                        series=ser, n_series_scanned=len(ser), n_moved_scanned=sum(d["moved"] for d in ser.values()),
                        flagged_series=fl, n_flagged_moved=sum(ser[n]["moved"] for n in fl),
                        flagged_not_moved=[n for n in fl if not ser[n]["moved"]],
                        kstar_of_flagged_moved=sorted({ser[n]["kstar"] for n in fl if ser[n]["moved"]}),
                        moved_with_r2_240_gt_r2_0=sum(d["moved"] and d["r2_at_240"] > d["r2_0"] for d in ser.values()),
                        others_with_r2_240_gt_r2_0=sum((not d["moved"]) and d["r2_at_240"] > d["r2_0"] for d in ser.values()))
    B4["plot"] = {"shift_months": list(range(-300, 301))}
    for b in ("IP Markets", "IP Industries"):
        B4["plot"][b] = dict(asread=SC["code"]["curves"][b], corrected=SC["fixed"]["curves"][b],
                             compare=line_cmp(SC["code"]["curves"][b], SC["fixed"]["curves"][b]))
    ok4 = (sorted(B4["code"]["flagged_blocks"]) == ["IP Industries", "IP Markets"] and not B4["fixed"]["flagged_blocks"]
           and all(SC["code"]["blocks"][b]["kstar"] == 240 for b in ("IP Markets", "IP Industries")))
    R["B4_scan"] = key(
        "Shift scan: R2 of a block index (or a series) at t+k on three rest-of-panel factors at t, k = -300..300 months, by source "
        "workbook and by series, as read and corrected; construction and rule fixed in advance",
        B4, "no published counterpart; internal check: as read, exactly the two misdated workbooks flagged at k* = +240; "
        "corrected, none", dict(asread_flagged=B4["code"]["flagged_blocks"], corrected_flagged=B4["fixed"]["flagged_blocks"]),
        "internal pass" if ok4 else "internal fail",
        "R2(k) curves of the IP Markets and IP Industries indices stored under plot (x = shift in months; positive k = block "
        "index at t+k).")
    timing["B4"] = time.time() - t

    # ---------------------------------------------------------- B5: numbers others reuse
    t = time.time()
    B5 = {"cells": {}}
    postq = np.asarray((CAL_Q >= OOS_Q[0]) & (CAL_Q <= OOS_Q[1])); postm = np.asarray((CAL_M >= OOS_M[0]) & (CAL_M <= OOS_M[1]))
    for c in [x for x in CELLS if x[3] == "base" and x[1] in (2, 3)]:
        v = CELLS[c]
        B5["cells"][cname(c)] = dict(
            ratio_services_goods_sd_units=v["ratio_sd_units"], ratio_services_goods_growth_units=v["ratio_growth_units"],
            corr_C_quarterly_with_published_cell=float(np.corrcoef(v["fq"]["g"][postq], CELLS[PUBC]["fq"]["g"][postq])[0, 1]),
            corr_C_monthly_with_published_cell=float(np.corrcoef(v["fm"]["g"][postm], CELLS[PUBC]["fm"]["g"][postm])[0, 1]))
    B5["gertler_published"] = 3.8
    B5["sw_published_spread_weight"] = 13.5
    B5["gertler_arithmetic"] = dict(published_table=30.1 / 7.9)
    b5p = B5["cells"][cname(PUBC)]
    B5["plot"] = {}
    for c, lab in ((PUBC, "asread_3F"), (COR3, "corrected_3F"), (COR2, "corrected_2F")):
        B5["plot"][lab] = dict(dates=[str(x) for x in CAL_Q[postq]], C_quarterly=CELLS[c]["fq"]["g"][postq])
    B5["plot"]["compare"] = {lab: line_cmp(B5["plot"]["asread_3F"]["C_quarterly"], B5["plot"][lab]["C_quarterly"])
                             for lab in ("corrected_3F", "corrected_2F")}
    g5 = dict(growth_units_vs_13_5=abs(b5p["ratio_services_goods_growth_units"] - 13.5),
              sd_units_vs_3_8=abs(b5p["ratio_services_goods_sd_units"] - 3.8))
    R["B5_reuse"] = key(
        "Gam_services/Gam_goods (Table 2A, monthly, OOS_Sample_Rslt.m:44-51, 103-109) in SD units (Gertler's 3.8, p. 351 = 30.1/7.9) "
        "and in growth units (x sd_goods/sd_services: the 13.5 of p. 323); correlation of C across cells, monthly and quarterly",
        B5, "13.5 within 0.2 (as in A9_fig9); 3.8 within 0.05",
        dict(largest=max(g5.values()), all=g5), "pass" if g5["growth_units_vs_13_5"] < 0.2 and g5["sd_units_vs_3_8"] < 0.05 else "fail",
        "Plot arrays: quarterly C, 2020Q1-2024Q3, normalized to 1 in 2020Q2.")
    timing["B5"] = time.time() - t

    # ---------------------------------------------------------- B6: discrepancies unrelated to the dating
    t = time.time()
    B6 = {}
    lines = fig12_lines()
    CAND = {"PCE": "Qpceall", "services": "Qpceservices", "goods": "Qpcegoods", "durables": "Qpcegdsdur",
            "nondurables": "Qpcegdsnd", "food services and accommodations": "Qpceserfoodacc",
            "transportation services": "Qpcesertrans"}
    PRINTED = dict(A="PCE", B="services", C="goods", D="durables", E="nondurables", F="food services and accommodations")
    CODE_DRAWS = dict(A="PCE", B="services", C="durables", D="nondurables", E="food services and accommodations",
                      F="transportation services")                    # Variable_Shock_Decomp_Figure_12.m:50-57, n_series = 6
    sdiff = {}
    f12, worst12 = [], 0.0
    for L_ in lines:
        dts = pd.period_range(L_["start"], periods=L_["n"], freq="M")
        d = {}
        for lab, nm in CAND.items():
            series = {}
            for mode in ("code", "fixed"):
                pan = PAN[(mode, 70)][0]; i = int(np.flatnonzero(pan["meta"]["name"] == nm)[0])
                series[mode] = pd.Series(pan["std"][:, i], index=CAL_M).reindex(dts).to_numpy()
            sdiff[lab] = max(sdiff.get(lab, 0.0), float(np.abs(series["code"] - series["fixed"]).max()))
            e = L_["values"] - series["code"]
            d[lab] = dict(rmse=float(np.sqrt((e ** 2).mean())), max_abs=float(np.abs(e).max()),
                          corr=float(np.corrcoef(L_["values"], series["code"])[0, 1]), values=series["code"])
        ranked = sorted(d, key=lambda k: d[k]["rmse"]); best, second = ranked[0], ranked[1]
        worst12 = max(worst12, d[best]["max_abs"] / L_["axis_range"])
        A_ = np.column_stack([np.ones(L_["n"]), d[best]["values"]]); co = np.linalg.lstsq(A_, L_["values"], rcond=None)[0]
        aff = dict(intercept=float(co[0]), slope=float(co[1]), resid_rmse=float(np.sqrt(((L_["values"] - A_ @ co) ** 2).mean())))
        f12.append(dict(panel=L_["panel"], window=L_["window"], printed_label=PRINTED[L_["panel"]], code_draws=CODE_DRAWS[L_["panel"]],
                        best_match=best, best_rmse=d[best]["rmse"], best_max_abs=d[best]["max_abs"], axis_range=L_["axis_range"],
                        best_max_abs_over_axis_range=d[best]["max_abs"] / L_["axis_range"], best_corr=d[best]["corr"],
                        second_best=second, second_rmse=d[second]["rmse"], affine_fit_on_best=aff,
                        printed_label_rmse=d[PRINTED[L_["panel"]]]["rmse"], ticks=L_["ticks"], tick_fit_err=L_["tick_fit_err"],
                        distances={k: {kk: vv for kk, vv in v.items() if kk != "values"} for k, v in d.items()},
                        plot=dict(dates=[str(x) for x in dts], pdf_data_line=L_["values"], best_match_series=d[best]["values"])))
    B6["fig12"] = dict(panels=f12, all_best_equal_code_draws=all(p["best_match"] == p["code_draws"] for p in f12),
                       min_ratio_second_to_best_rmse=min(p["second_rmse"] / p["best_rmse"] for p in f12),
                       n_subplots_within_1pct=sum(p["best_max_abs_over_axis_range"] <= 0.01 for p in f12),
                       max_affine_resid_over_axis_range=max(p["affine_fit_on_best"]["resid_rmse"] / p["axis_range"] for p in f12),
                       n_best_equal_printed=sum(p["best_match"] == p["printed_label"] for p in f12),
                       candidate_series_asread_vs_corrected_max_diff=sdiff)
    B6["table2B_normalization"] = {cname(c): dict(norm_2020Q2=CELLS[c]["gam_q"], norm_2020Q1=CELLS[c]["gam_q_2020Q1"])
                                   for c in CELLS if c[3] == "base" and c[1] in (2, 3)}
    t2bgap = max(abs(CELLS[PUBC]["gam_q"][k] - PUB2[k]) for k in ROWS2B)
    t2bgap1 = max(abs(CELLS[PUBC]["gam_q_2020Q1"][k] - PUB2[k]) for k in ROWS2B)
    t3 = {}
    for mode in ("code", "fixed"):
        panq = PAN[(mode, 70)][1]; rows = []
        for nm_, mn, p19, p23 in TABLE3:
            i = int(np.flatnonzero(panq["meta"]["name"] == mn)[0])
            rows.append(dict(row=nm_, name=mn, printed_2019Q4=p19, printed_last=p23, s2019Q4=smooth_at(panq, i, "2019Q4"),
                             s2023Q3=smooth_at(panq, i, "2023Q3"), s2024Q3=smooth_at(panq, i, "2024Q3")))
        t3[mode] = dict(rows=rows,
                        n_match_2019Q4=sum(abs(r["s2019Q4"] - r["printed_2019Q4"]) <= 0.005 + 1e-9 for r in rows),
                        n_last_match_2024Q3=sum(abs(r["s2024Q3"] - r["printed_last"]) <= 0.005 + 1e-9 for r in rows),
                        n_last_match_2023Q3=sum(abs(r["s2023Q3"] - r["printed_last"]) <= 0.005 + 1e-9 for r in rows),
                        max_gap_last_vs_2024Q3=max(abs(r["s2024Q3"] - r["printed_last"]) for r in rows),
                        max_gap_last_vs_2023Q3=max(abs(r["s2023Q3"] - r["printed_last"]) for r in rows))
    B6["table3_column_date"] = t3
    pan = PAN[("code", 70)][0]; iu = int(np.flatnonzero(pan["meta"]["name"] == "UNRATE")[0])
    u3, u12 = pan["level"][idx(CAL_M, "2021-03"), iu], pan["level"][idx(CAL_M, "2021-12"), iu]
    B6["ur_decline"] = dict(ur_2021m3=float(u3), ur_2021m12=float(u12),
                            actual_rate=float(-(12 / 9) * np.log(u12 / u3)),
                            actual_rate_from_one_decimal_rates=float(-(12 / 9) * np.log(round(u12, 1) / round(u3, 1))),
                            plotted_dataline_rate=CELLS[PUBC]["cf"]["ur_decline_rate_dataline"],
                            plotted_dataline_2021m12=float(CELLS[PUBC]["cf"]["paths"]["ur"]["data"][11]), printed=0.53)
    t3c = t3["code"]
    f12_id = (B6["fig12"]["all_best_equal_code_draws"] and B6["fig12"]["min_ratio_second_to_best_rmse"] >= 5
              and B6["fig12"]["max_affine_resid_over_axis_range"] <= 1e-3)
    B6["status_by_item"] = dict(fig12_assignment="pass" if f12_id else "fail",
                                fig12_direct_1pct=f"{B6['fig12']['n_subplots_within_1pct']} of 12 within",
                                table2B_2020Q2="pass" if t2bgap <= 0.05 else f"GDP outside rounding band by {t2bgap - 0.05:.4f}",
                                table3_2024Q3="pass" if t3c["n_last_match_2024Q3"] == 23 else "fail",
                                ur_dataline_rate="pass" if round(B6["ur_decline"]["plotted_dataline_rate"], 2) == 0.53 else "fail")
    st6 = all(v == "pass" for k, v in B6["status_by_item"].items() if k != "fig12_direct_1pct") and worst12 <= 0.01
    R["B6_side"] = key(
        "Figure 12 (pp. 327-328; Variable_Shock_Decomp_Figure_12.m:50-68, 78, 86): RMSE between each panel's solid 'Data' path "
        "(PDF vector path, y axis from tick marks and pdftotext labels) and the standardized growth of each of 7 candidate series; "
        "Table 2B (p. 322) with C = 1 in 2020Q2 (OOS_Sample_Rslt.m:112) and in 2020Q1 (the note); Table 3 last column (p. 333) "
        "recomputed at 2023Q3 and 2024Q3 (Trend_Change_AndScatter.m:57-79); unemployment-rate decline 2021m3-2021m12",
        B6, "Fig 12 best match within 1 percent of the axis range (A6); identification also by an affine fit of the path on the "
        "series (residual RMSE <= 0.1 percent of the axis range, next candidate's RMSE >= 5 x best); Table 2B rounds to print "
        "under 2020Q2; Table 3 last column within 0.005 at 2024Q3 in all 23 rows; plotted-line UR rate rounds to 0.53",
        dict(fig12_best_max_gap_over_axis_range=worst12, fig12_max_affine_resid_over_axis_range=B6["fig12"]["max_affine_resid_over_axis_range"], table2B_2020Q2_vs_print=t2bgap, table2B_2020Q1_vs_print=t2bgap1,
             table3_last_vs_2024Q3=t3c["max_gap_last_vs_2024Q3"], table3_last_vs_2023Q3=t3c["max_gap_last_vs_2023Q3"]),
        "pass" if st6 else "partial (see status_by_item)",
        "Candidate series are model-free and identical under both datings (max difference stored). Fig 12: the best match is "
        "the series the code draws in all 12 subplots, with the next candidate's RMSE at least min_ratio_second_to_best_rmse "
        "times larger. The direct gaps of the two panel-F subplots (1.15 percent of the axis range) come from the axis scale "
        "read off the tick marks (affine slope 1.013 in both; residual RMSE after the affine fit at most 0.0013 SD). Table 2B GDP as read is 3.4496 against the printed 3.5 (0.0004 outside the rounding band); the "
        "other four round to print; the 2020Q1 normalization is far from the print. The actual rate uses the CPS levels in "
        "the package (100 x unemployed / labor force).")
    timing["B6"] = time.time() - t

    # ---------------------------------------------------------- B7: variance shares, p. 299
    t = time.time()
    B7 = {"published": VS_PUB, "series": VS_NAMES, "cells": {}}
    for c in (PUBC, COR3, COR2, ("code", 3, "tight", "base"), ("fixed", 3, "tight", "base")):
        B7["cells"][cname(c)] = var_shares(PAN[(c[0], 70)][0], CELLS[c]["fm"])
    defs = list(B7["cells"][cname(PUBC)]["ur"].keys())
    score = {}
    for dname in defs:
        gaps = {k: B7["cells"][cname(PUBC)][k][dname] - VS_PUB[k] for k in VS_PUB}
        score[dname] = dict(max_abs_gap=max(abs(v) for v in gaps.values()), mean_abs_gap=float(np.mean([abs(v) for v in gaps.values()])),
                            gaps=gaps)
    best7 = min(score, key=lambda d: score[d]["max_abs_gap"])
    B7["score_asread_vs_published"] = score; B7["closest_definition"] = best7
    B7["closest_definition_corrected"] = {cname(c): {k: B7["cells"][cname(c)][k][best7] for k in VS_PUB} for c in (COR3, COR2)}
    R["B7_varshares"] = key(
        "Share of variation in March 2020-December 2021 attributed to the COVID shock (p. 299) under nine candidate definitions "
        "(the nine candidate definitions), for UNRATE, PAYEMS growth, PCE, services, durables (growth) and "
        "housing starts (log level, Code_2 = 4); no code in the package computes them",
        B7, "each of the six shares within 1 point of the print (rounding)", dict(closest=best7, max_abs_gap=score[best7]["max_abs_gap"]),
        "not reproducible from the package" if score[best7]["max_abs_gap"] > 1 else "pass",
        "Shares in percent. Flagged not reproducible: no candidate definition reproduces the six printed shares; corrected values "
        "are reported under the closest definition with that label only.")
    timing["B7"] = time.time() - t

    # ---------------------------------------------------------- B8: placebo dose-response
    t = time.time()
    orig = sw.get_fred; SHIFT = {"k": None}
    def get_fred_shift(series_f, data_f, sheet, n_ser, n_data, n_codes, first, last, freq, prefix, mode, fred_md=False):
        if SHIFT["k"] is not None and data_f in ("IndustrialProduction/G17_Markets.xlsx", "IndustrialProduction/G17_Industries.xlsx"):
            k = SHIFT["k"]; first = (1919 + k // 12, 1 + k % 12); mode = "code"
        return orig(series_f, data_f, sheet, n_ser, n_data, n_codes, first, last, freq, prefix, mode, fred_md)
    sw.get_fred = get_fred_shift
    B8 = {"shifts": {}}
    try:
        for k in (0, 12, 60, 120, 240):
            SHIFT["k"] = k
            mm, dm = sw.monthly_dataset("code")
            pan = sw.transform(mm, dm, CAL_M, M70, OOS_M, 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
            nf = nfac_unbalanced(pan, 6)
            row = dict(first_obs=f"{1919 + k // 12}m{1 + k % 12}", bai_ng_argmin=int(np.argmin([r_["bn"] for r_ in nf]) + 1),
                       bn=[r_["bn"] for r_ in nf], trace_r2=[r_["trace_r2"] for r_ in nf])
            for nfac in (2, 3):
                fm = fmx(pan, nfac, M70, OOS_M, NORM_M)
                row[f"pce_gap_{nfac}F"] = cfx(pan, fm, CAL_M, "1970-01")["pce_gap_2022m12_pct"]
            B8["shifts"][str(k)] = row
    finally:
        sw.get_fred = orig; SHIFT["k"] = None
    e0 = max(abs(B8["shifts"]["0"]["pce_gap_3F"] - CELLS[COR3]["cf"]["pce_gap_2022m12_pct"]),
             abs(B8["shifts"]["0"]["pce_gap_2F"] - CELLS[COR2]["cf"]["pce_gap_2022m12_pct"]),
             max(abs(a["bn"] - b) for a, b in zip(NF["fixed"][:6], B8["shifts"]["0"]["bn"])))
    e240 = max(abs(B8["shifts"]["240"]["pce_gap_3F"] - CELLS[PUBC]["cf"]["pce_gap_2022m12_pct"]),
               abs(B8["shifts"]["240"]["pce_gap_2F"] - CELLS[("code", 2, "theirs", "base")]["cf"]["pce_gap_2022m12_pct"]),
               max(abs(a["bn"] - b) for a, b in zip(NF["code"][:6], B8["shifts"]["240"]["bn"])))
    R["B8_placebo"] = key(
        "Dose-response: First_Obs of IP_Markets_Data.m:11 and IP_Industries_Data.m:11 set to 1919m1 + k months (all 32 series "
        "k months late; 19 in estimation), k = 0, 12, 60, 120, 240; Bai-Ng IC_p2 argmin (k = 1..6) and trace R2 on the unbalanced "
        "1970m1-2020m2 panel; PCE gap at 2022m12 with 3 and 2 factors (their stopping rule)",
        B8, "internal: k = 0 reproduces the corrected run and k = 240 the as-read run within 1e-10",
        dict(k0_vs_corrected=e0, k240_vs_asread=e240), "internal pass" if max(e0, e240) < 1e-10 else "internal fail",
        "Appendix only.")
    timing["B8"] = time.time() - t

    R["_meta"] = dict(driver="code/mechanism.py", library="code/swlib.py (unchanged)", python=sys.version.split()[0],
                      numpy=np.__version__, pandas=pd.__version__, pymupdf=getattr(pymupdf, 'VersionBind', None),
                      internal_checks=dict(fmx_cfx_vs_sw_check_max_abs=chk_max, per_cell=chk, f3_rotation_invariance_gap=inv_gap,
                                           f3_rotation_max_change_in_VAR_coefficients=inv_dB),
                      moved_19=MOVED19, cells_run=len(CELLS), timing_seconds=timing)
    return R


if __name__ == "__main__":
    R = main()
    R["_meta"]["runtime_seconds_total"] = time.time() - T_START
    rt = R["_meta"].pop("runtime_seconds_total"); tm = R["_meta"].pop("timing_seconds")
    txt = json.dumps(jclean(R), indent=1, allow_nan=False)
    RES.parent.mkdir(parents=True, exist_ok=True)
    RES.write_text(txt)
    (OUT / "timing.json").write_text(json.dumps(dict(total=rt, **tm), indent=1))
    print(f"wrote {RES} ({len(txt)} bytes) in {rt:.1f} s")
