"""Figures 3 and 6-14 of Stock and Watson (2025), "Recovering from COVID" (BPEA, Spring 2025), rebuilt with the data as
read by their code and with the two IP start dates corrected.

Run from the package root:  python3.13 -I code/sw_figures.py   ->  output/results/sw_figures.json
Imports code/swlib.py unchanged; reads the package's workbooks as data and the paper's PDF as vector paths, to compare
each rebuilt line with the published one. No package code is run.
Grid: dating {code = as read, fixed = corrected} x factors {3, 2} x stopping rule {theirs = fac_est_ols.m:3, full}.
"""
import sys, json, re, time, warnings
from pathlib import Path
import numpy as np

T0 = time.time()
ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "output/results"
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "code"))
warnings.filterwarnings("ignore", message="Workbook contains no default style")
import swlib as sw                                            # noqa: E402
import pymupdf, openpyxl                                      # noqa: E402

P, CAL, NAN = sw.P, sw.CAL_M, np.nan
EST, OOS, NORM = (P("1970-01"), P("2020-02")), (P("2020-03"), P("2024-09")), P("2020-04")
PROBS = (0.05, 0.25, 0.50, 0.75, 0.95)
QN = ["q05", "q25", "q50", "q75", "q95"]
CELLS = [(m, k, r) for m in ("code", "fixed") for k in (3, 2) for r in ("theirs", "full")]
PUB, C3, C2 = ("code", 3, "theirs"), ("fixed", 3, "theirs"), ("fixed", 2, "theirs")
VERS = {"as_read": PUB, "corrected_3F": C3, "corrected_2F": C2}
PDFDOC = pymupdf.open(sw.PDF)


def ix(s): return (P(s) - CAL[0]).n
def win(a, b): return slice(ix(a), ix(b) + 1)
def dates(a, b): return [str(p) for p in CAL[win(a, b)]]
def cname(c): return f"{c[0]}_{c[1]}F_{c[2]}"
def fl(x): return None if x is None or not np.isfinite(x) else float(x)
def arr(v): return [fl(x) for x in np.asarray(v, float)]
def didx(meta, desc): return int(np.flatnonzero(meta["desc"] == desc)[0])


def corr_gap(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3: return dict(corr=None, max_gap=None, n=int(m.sum()))
    c = np.corrcoef(a[m], b[m])[0, 1] if a[m].std() > 0 and b[m].std() > 0 else NAN
    return dict(corr=fl(c), max_gap=fl(np.abs(a[m] - b[m]).max()), n=int(m.sum()))


# =============================================================== 1. the model objects for one cell of the grid
def quant(X, sign, a, b):
    """ts_qplot.m:8-15: quantiles date by date of sign-adjusted series, only if more than 25 series are present."""
    return sw.xquant(X, sign, sw.smpl(CAL, a, b), PROBS)


def decompose(fm):
    """decompose_f_and_g.m:1-47 (as inside swlib.counterfactual): eta, F^C = f1, F^F = f2, C^C = g1, C^F = g2."""
    F, n = fm["F"], fm["F"].shape[1]
    eta, b = sw.c_shock(fm, CAL)
    f2, f1 = sw.f_minus_c(F, eta, CAL, "2020-03", "2024-09")
    rho_cc, rho_cf = b[0], b[1:]
    rho_T = np.zeros((len(CAL), n)); rho_T[win("2020-03", "2023-02")] = rho_cf
    tt = ix("1970-01") + 1 + 4 + 1
    def recurse(x):
        g = np.zeros(len(CAL))
        for t in range(tt + 1, len(CAL)):
            g[t] = rho_cc * g[t - 1] + x[t]
        return g
    l1 = sw.lag(f1, 1)
    g1 = recurse(eta + np.nansum(l1 * rho_T, 1) * np.where(np.isnan(l1).any(1), NAN, 1))
    g2 = recurse(np.sum(sw.lag(f2, 1) * rho_T, 1))
    return dict(eta=eta, f1=f1, f2=f2, g1=g1, g2=g2, b_c=b)


def irf_var2(fe, a, b, scl=None, H=7):
    """F1F2_VAR_Split_Sample.m:49-96, 201-203: VAR(2), no constant, in the first two cleaned factors; Cholesky of
    Sigma/(T-k); responses to a shock with unit own impact, scaled by the 1985m1-2020m2 shock SD (scl)."""
    n = 2
    B, U, _ = sw.var_ols(fe[:, :n], CAL, a, b, 2)
    G = np.linalg.cholesky(U.T @ U / (len(U) - 2 * n))
    A = [B[l * n:(l + 1) * n].T for l in range(2)]
    Psi = [np.eye(n)]
    for h in range(1, H):
        Psi.append(sum(A[l] @ Psi[h - 1 - l] for l in range(2) if h - 1 - l >= 0))
    imp = G / np.diag(G)
    resp = np.array([Ps @ imp for Ps in Psi])                # resp[h, i, j]: factor i, shock j
    scl = np.diag(G) if scl is None else scl
    GT = np.linalg.cholesky(U.T @ U / len(U))                # Stata's oirf: one-SD shocks with Sigma/T (VAR_F1F2*.log)
    return resp * scl[None, None, :], G, np.array([Ps @ GT for Ps in Psi])


def stata_oirf(path):
    """Point oirf from 'irf table oirf' in a Stata log (read as text): out[h, i, j], response of factor i to shock j."""
    out, j = np.full((7, 2, 2), NAN), -1
    for line in open(path):
        if re.match(r"\. irf table oirf, impulse\(", line):
            j += 1; h = 0; continue
        m = re.match(r"\s+(\d+)\s+\|\s+(.*)$", line)
        if m and 0 <= j < 2 and h < 7 and int(m[1]) == h:
            v = [float(x) for x in m[2].split()]; out[h, 0, j], out[h, 1, j] = v[0], v[3]; h += 1
    return out


def build_cell(pan, nf, rule, deaths):
    fm = sw.factor_model(pan, nf, EST, OOS, NORM, tight=(rule == "full"))
    S, sd, meta, sign = pan["std"], pan["sdev"], pan["meta"], pan["sign"]
    F, g, lam, Gam, post = fm["F"], fm["g"], fm["lam"], fm["Gam"], fm["post"]
    o = dict(fm=fm)
    # Figure 6 (OOS_Sample_Rslt.m:57-99; Plot_R2.m)
    o["r2f"] = np.full(len(CAL), NAN); o["r2f"][post] = fm["r2_f_date"]
    o["r2fg"] = np.full(len(CAL), NAN); o["r2fg"][post] = fm["r2_fg_date"]
    w5 = win("2020-03", "2020-07"); tss5 = (S[w5] ** 2).sum()
    o["pooled_marginal_Mar_Jul_2020"] = float(((fm["resid_f"][w5] ** 2).sum() - (fm["resid_fg"][w5] ** 2).sum()) / tss5)
    # Figure 7 (Factor_Model_monthly.m:31-46, 63-68)
    Rll = sw.resid_lead_lag(pan, fm, CAL, P("1970-01"), P("2024-09"))
    o["q7"] = {"A": quant(fm["resid_f"], sign, "1970-01", "2019-12"), "B": quant(fm["resid_f"], sign, "2019-01", "2024-09"),
               "C": quant(Rll, sign, "2019-01", "2024-08")}
    # Figure 8 (Factor_Model_monthly.m:24-26; Factor_Fits.m:41-50)
    o["fitF"] = F @ lam.T; o["fitFC"] = o["fitF"] + np.outer(g, Gam)
    # Figure 9 (C_Factor_PCE_Spread_Approximation.m:3-16; Figure_9_Plots.m:13-15)
    ig, isv = didx(meta, "PCE: Q Goods"), didx(meta, "PCE: Q Services")
    Xr = np.column_stack([S[:, ig], S[:, isv], np.ones(len(CAL))])
    b9 = sw.ols(g[post], Xr[post]); o["fit9"] = Xr @ b9
    o["C9"] = g.copy(); o["C9"][ix("2024-10"):] = NAN
    lev = pan["level"]
    dlg, dls = (np.r_[NAN, np.diff(np.log(lev[:, i]))] for i in (ig, isv))
    w_gam = float(-(Gam[isv] / Gam[ig]) * (sd[ig] / sd[isv])); w_reg = float(-(b9[1] / sd[isv]) / (b9[0] / sd[ig]))
    gapp = Gam[ig] * S[:, ig] + Gam[isv] * S[:, isv]
    bg = sw.ols(g[post], np.column_stack([gapp, np.ones(len(CAL))])[post])
    o["gapp_scaled"] = np.column_stack([gapp, np.ones(len(CAL))]) @ bg
    o["spread_gam"] = dlg - w_gam * dls; o["spread_135"] = dlg - 13.5 * dls; o["gapp"] = gapp
    w2 = win("2020-01", "2024-09")
    def cc(x, w):
        a, c = x[w], g[w]; m = np.isfinite(a) & np.isfinite(c); return fl(np.corrcoef(a[m], c[m])[0, 1])
    o["fig9"] = dict(b_reg_goods_services_const=arr(b9), weight_regression_growth_units=w_reg, weight_gamma_growth_units=w_gam,
                     Gamma_goods=float(Gam[ig]), Gamma_services=float(Gam[isv]), sd_goods=float(sd[ig]), sd_services=float(sd[isv]),
                     corr_with_C_2020m3_2024m9=dict(regression_fit=cc(o["fit9"], post), gamma_spread_standardized=cc(gapp, post),
                                                    gamma_spread_growth_units=cc(o["spread_gam"], post), spread_weight_13p5=cc(o["spread_135"], post)),
                     corr_with_C_2020m1_2024m9=dict(regression_fit=cc(o["fit9"], w2), gamma_spread_standardized=cc(gapp, w2),
                                                    gamma_spread_growth_units=cc(o["spread_gam"], w2), spread_weight_13p5=cc(o["spread_135"], w2)))
    # Figures 10-13 (Figure_10_CShocks_Deaths.m:34-44; decompose_f_and_g.m; Factor_Shock_Decomp.m:24; Fig 12/13 scripts:26, 30-42)
    d = decompose(fm); o.update(d)
    o["gz"] = g.copy(); o["gz"][ix("2023-03"):] = 0.0                   # C zeroed after 2023m2 in Figs 11-13
    o["fitFCz"] = o["fitF"] + np.outer(o["gz"], Gam)
    o["fit1"] = d["f1"] @ lam.T + np.outer(d["g1"], Gam); o["fit2"] = d["f2"] @ lam.T + np.outer(d["g2"], Gam)
    # p. 324 "about 2.5 times": F2, its F-shock part F2^F, its C-shock part, and the residual of the VAR(6) in F^F
    B6, _, _ = sw.var_ols(d["f2"], CAL, "1985-01", "2020-02", 6)    # VAR_Ftilde_CounterFactual.m:32-46, 54-59
    o["res6"] = d["f2"] - sw.lagmatrix(d["f2"], range(1, 7)) @ B6
    # Figure 14 (F1F2_VAR_Split_Sample.m:26-79, 96, 201-203, 261-273)
    fe, _ = sw.f_minus_c(F, d["eta"], CAL, "2020-03", "2023-02")
    r85, G85, t85 = irf_var2(fe, "1985-01", "2020-02")
    o["irf"] = {"1985m1-2020m2": r85}; o["G"] = {"1985m1-2020m2": G85}; o["oirfT"] = {"1985m1-2020m2": t85}
    for a, b, k in (("2020-03", "2024-09", "2020m3-2024m9"), ("2021-07", "2024-09", "2021m7-2024m9")):
        o["irf"][k], o["G"][k], o["oirfT"][k] = irf_var2(fe, a, b, np.diag(G85))
    o["var14"] = sw.var14(fm, CAL)
    o["meta"], o["S"], o["sd"], o["level"] = meta, S, sd, lev
    return o


# =============================================================== 2. reading the published figures (vector paths)
def _num(s):
    s = s.replace("–", "-").replace("−", "-")
    return float(s) if re.fullmatch(r"-?\d+(\.\d+)?", s) else None


def _xval(s):
    m = re.fullmatch(r"(\d{4})m(\d{1,2})", s)
    return int(m[1]) + (int(m[2]) - 1) / 12 if m else _num(s)


def _linfit(pairs, what):
    pos, val = np.array([p for p, _ in pairs]), np.array([v for _, v in pairs])
    slope, icpt = np.polyfit(pos, val, 1)
    assert np.abs(np.polyval([slope, icpt], pos) - val).max() < 1e-3 * (val.max() - val.min()), (what, pairs)
    return lambda c: slope * np.asarray(c, float) + icpt, len(pairs)


def page_panels(pg):
    """Every axes box on a page: y maps (left, right) and x map fitted on the tick marks and the tick labels printed beside
    them; the stroked lines and filled bands inside the box, keyed by colour and dash pattern."""
    page = PDFDOC[pg]; dr = page.get_drawings(); words = page.get_text("words")
    segs = [(it[1], it[2]) for d in dr if d["type"] == "s" and len(d["items"]) <= 2 for it in d["items"] if it[0] == "l"]   # ticks, zero lines
    frames = sorted({(round(it[1].x0, 2), round(it[1].y0, 2), round(it[1].x1, 2), round(it[1].y1, 2)) for d in dr
                     if d["type"] == "s" for it in d["items"] if it[0] == "re" and it[1].width > 40 and it[1].height > 40})
    out = []
    for x0, y0, x1, y1 in frames:
        pn = dict(frame=(x0, y0, x1, y1), ymap={}, lines={}, fills=[])
        for side, ex in (("L", x0), ("R", x1)):
            labs = []
            for w in words:
                v = _num(w[4]); yc = (w[1] + w[3]) / 2
                if v is None or not (y0 - 6 < yc < y1 + 6): continue
                if (side == "L" and ex - 7 < w[2] <= ex + 0.5) or (side == "R" and ex - 0.5 <= w[0] < ex + 7):
                    labs.append((yc, v))
            for maxlen in (6, 1e9):                          # short tick marks first; full-width zero lines only if needed
                ticks = sorted({round(a.y, 3) for a, b in segs if abs(a.y - b.y) < 1e-6 and y0 - 0.5 < a.y < y1 + 0.5 and abs(a.x - b.x) < maxlen
                                and abs((min(a.x, b.x) if side == "L" else max(a.x, b.x)) - ex) < 0.35})
                pairs = [(t, v) for yc, v in labs for t in [min(ticks, key=lambda t: abs(t - yc))] if abs(t - yc) < 3] if ticks else []
                if len(pairs) >= 2: break
            if len(pairs) >= 2:
                pn["ymap"][side] = _linfit(pairs, (pg, side, x0, y0))
        xt = sorted({round(a.x, 3) for a, b in segs if abs(a.x - b.x) < 1e-6 and abs(max(a.y, b.y) - y1) < 0.35 and x0 - 0.5 < a.x < x1 + 0.5})
        xl = [((w[0] + w[2]) / 2, v) for w in words if y1 < (w[1] + w[3]) / 2 < y1 + 15 and x0 - 8 < (w[0] + w[2]) / 2 < x1 + 8
              and (v := _xval(w[4])) is not None]
        pairs = [(t, v) for xc, v in xl for t in [min(xt, key=lambda t: abs(t - xc))] if abs(t - xc) < 6] if xt else []
        pn["xmap"] = _linfit(pairs, (pg, "x", x0, y0))[0]
        seen = set()
        for d in dr:
            its = d["items"]
            if len(its) < 5 or any(it[0] != "l" for it in its): continue
            pts = np.array([(its[0][1].x, its[0][1].y)] + [(it[2].x, it[2].y) for it in its])
            if not (pts[:, 0].min() > x0 - 0.6 and pts[:, 0].max() < x1 + 0.6 and pts[:, 1].min() > y0 - 0.6 and pts[:, 1].max() < y1 + 0.6):
                continue
            if d["type"] == "f":
                pn["fills"].append(pts); continue
            key = (tuple(round(c, 2) for c in d["color"]), (d.get("dashes") or "").strip())
            sig = (key, tuple(np.round(pts.ravel(), 2)))
            if sig in seen: continue
            seen.add(sig)
            pn["lines"].setdefault(key, []).append(pts)
        for k, v in pn["lines"].items():                    # a line split into pieces: join them left to right
            pn["lines"][k] = v if len(v) > 1 and len({round(p[0, 0], 1) for p in v}) == 1 else [np.vstack(sorted(v, key=lambda p: p[0, 0]))]
        out.append(pn)
    return out


def yrange(pn, side="L"):
    f = pn["ymap"][side][0]; return float(f(pn["frame"][1]) - f(pn["frame"][3]))


def at(series, f):
    """Series value at fractional index f: exact at whole months (within 0.02), linear in between (clipped line ends)."""
    s = np.asarray(series, float); out = np.full(len(f), NAN)
    for k, v in enumerate(f):
        r = int(round(v))
        if abs(v - r) < 0.02:
            out[k] = s[r] if 0 <= r < len(s) else NAN
        else:
            j = int(np.floor(v)); w = v - j
            out[k] = (1 - w) * s[j] + w * s[j + 1] if 0 <= j < len(s) - 1 else NAN
    return out


def read_line(pn, pts, side="L", month=True, yscale=1.0, ab=None):
    """Published points of one line: fractional month index (or horizon), value, and a flag for points on the box edge.
    ab = (alpha, beta): undo a vertical stretch of the panel's line art, page_y = alpha + beta * true_page_y."""
    v = pn["xmap"](pts[:, 0]); f = (v - 1959) * 12 if month else v
    py = pts[:, 1] if ab is None else (pts[:, 1] - ab[0]) / ab[1]
    y = pn["ymap"][side][0](py) * yscale
    edge = (np.abs(pts[:, 1] - pn["frame"][1]) < 0.05) | (np.abs(pts[:, 1] - pn["frame"][3]) < 0.05)
    return f, y, edge


def line_art_stretch(pn, pts, series):
    """Diagnostic for panels with a model-free data line: fit page_y(published) = alpha + beta * page_y(rebuilt data) on that
    line; beta != 1 means the published line art is stretched relative to its axes. Returns alpha, beta, fixed point."""
    fmap = pn["ymap"]["L"][0]; s = float(fmap(1.0) - fmap(0.0)); c = float(fmap(0.0))
    f, _, edge = read_line(pn, pts)
    mine = at(series, f); m = ~edge & np.isfinite(mine)
    beta, alpha = np.polyfit((mine[m] - c) / s, pts[m, 1], 1)
    return float(alpha), float(beta), float(alpha / (1 - beta)) if abs(1 - beta) > 1e-9 else None


def cmp_line(pub, series, tol):
    f, y, edge = pub
    mine = at(series, f); m = ~edge & np.isfinite(mine) & np.isfinite(y)
    gap = float(np.abs(mine[m] - y[m]).max()) if m.any() else None
    return dict(n=int(m.sum()), max_gap=gap, tol=float(tol), pass_=bool(gap is not None and gap <= tol))


def pub_on_dates(pub, a, b, month=True):
    """Published values at whole months a..b (None where the box clips the line or no point sits on the month)."""
    f, y, edge = pub; lo = ix(a) if month else a; n = (ix(b) - ix(a) + 1) if month else (b - a + 1)
    out = [None] * n
    for v, yy, e in zip(f, y, edge):
        r = int(round(v))
        if abs(v - r) < 0.02 and not e and 0 <= r - lo < n:
            out[r - lo] = float(yy)
    return out


def style_of(key):
    col, dash = key
    m = re.findall(r"[\d.]+", dash.split("]")[0]) if "[" in dash else []
    kind = "solid" if not m else ("dotted" if float(m[0]) <= 2 else "dashed")
    name = {(0.0, 0.0, 0.0): "black"}.get(col)
    if name is None:
        r, g_, b = col
        name = "blue" if b > 0.6 and r < 0.3 else "green" if g_ > 0.6 and r < 0.5 else "orange" if r > 0.9 and g_ > 0.5 else "red" if r > 0.9 else str(col)
    return name, kind


def lines_by_style(pn):
    out = {}
    for k, v in pn["lines"].items():
        out.setdefault(style_of(k), []).extend(v)
    return out


def grid_panels(pg, ncol):
    """Axes boxes in reading order: rows top to bottom, columns left to right."""
    ps = page_panels(pg)
    ps = sorted(ps, key=lambda p: (round(p["frame"][1] / 20), p["frame"][0]))
    return [ps[i:i + ncol] for i in range(0, len(ps), ncol)]


def bands_to_quantiles(pn, a, b, tol=0.02):
    """Figure 7: three filled bands (5-25, 25-75, 75-95) -> published quantiles at whole months a..b (NaN where clipped)."""
    lo, n = ix(a), ix(b) - ix(a) + 1
    fills = sorted(pn["fills"], key=lambda p: -p[:, 1].mean())     # lowest band first
    assert len(fills) == 3, len(fills)
    ymap = pn["ymap"]["L"][0]; out = np.full((n, 4), NAN); inner = []
    edges = []
    for pts in fills:
        f = (pn["xmap"](pts[:, 0]) - 1959) * 12; y = ymap(pts[:, 1])
        onedge = (np.abs(pts[:, 1] - pn["frame"][1]) < 0.05) | (np.abs(pts[:, 1] - pn["frame"][3]) < 0.05)
        e = np.full((n, 2), NAN)
        for k in range(n):
            m = np.abs(f - (lo + k)) < tol
            if m.sum() == 2 and not onedge[m].any():
                e[k] = np.sort(y[m])
        edges.append(e)
    out[:, 0], out[:, 1], out[:, 2], out[:, 3] = edges[0][:, 0], edges[1][:, 0], edges[1][:, 1], edges[2][:, 1]
    inner = np.nanmax(np.abs(np.r_[edges[0][:, 1] - edges[1][:, 0], edges[2][:, 0] - edges[1][:, 1]]))
    return out, float(inner)


# =============================================================== 3. helpers for the results file
def entry(spec, values, validation, notes):
    return dict(spec=spec, values=values, validation=validation, notes=notes)


def line_entry(dts, versions, pdf=None, model_free=False):
    """Plot-ready arrays for one plotted line plus as-read vs corrected comparison statistics."""
    e = dict(dates=dts, pdf=pdf)
    if model_free:
        e["as_read"], e["corrected"] = arr(versions["as_read"]), arr(versions["corrected"])
        e["compare"] = dict(as_read_vs_corrected=corr_gap(versions["as_read"], versions["corrected"]))
    else:
        for k in VERS:
            e[k] = arr(versions[k])
        e["compare"] = dict(as_read_vs_corrected_3F=corr_gap(versions["as_read"], versions["corrected_3F"]),
                            as_read_vs_corrected_2F=corr_gap(versions["as_read"], versions["corrected_2F"]))
    return e


def summarize_validation(checks, tol_text):
    """Status from the checks that count (info_only checks are reported and excluded): 'pass'; 'pass after undoing a line-art
    stretch' when every failing line passes once the stretch diagnosed on its panel's data line is undone; else 'fail'."""
    use = {k: c for k, c in checks.items() if not c.get("info_only")}
    gaps = [(c["max_gap"] / c["tol"], k, c) for k, c in use.items() if c.get("max_gap") is not None]
    worst = max(gaps, key=lambda t: t[0]) if gaps else (None, None, {})
    if all(c["pass_"] for c in use.values()):
        status = "pass"
    elif all(c["pass_"] or c.get("pass_after_stretch") for c in use.values()):
        status = "pass after undoing a line-art stretch"
    else:
        status = "fail"
    out = dict(tolerance=tol_text, status=status,
               largest_gap=dict(line=worst[1], gap=worst[2].get("max_gap"), tol=worst[2].get("tol"), ratio_to_tol=fl(worst[0])), by_line=checks)
    st = [(c["max_gap_after_stretch"] / c["tol"], k, c) for k, c in use.items() if c.get("max_gap_after_stretch") is not None]
    if st:
        w = max(st, key=lambda t: t[0])
        out["largest_gap_after_undoing_stretch"] = dict(line=w[1], gap=w[2]["max_gap_after_stretch"], tol=w[2]["tol"], ratio_to_tol=fl(w[0]))
    return out


# =============================================================== 4. run
def main():
    R = {}
    pan = {m: sw.monthly_panel(m) for m in ("code", "fixed")}
    g = openpyxl.load_workbook(sw.DATA / "Covid/Covid_Deaths_Monthly.xlsx", read_only=True, data_only=True)
    rows = [r for r in g[g.sheetnames[0]].iter_rows(min_row=2, max_row=61, min_col=10, max_col=10, values_only=True)]
    g.close()
    deaths = np.zeros(len(CAL)); deaths[win("2020-01", "2024-12")] = [float(r[0]) for r in rows]   # Covid_Death_Data_Monthly.m:4-8
    cell = {c: build_cell(pan[c[0]], c[1], c[2], deaths) for c in CELLS}
    V = {k: cell[c] for k, c in VERS.items()}

    # ---------------------------------------------------------------- A3: Figure 3 and the p. 307 extremes
    pubf3 = sw.published_fig3()
    q3 = {m: {"A": quant(pan[m]["std"], pan[m]["sign"], "1970-01", "2019-12"),
              "B": quant(pan[m]["std"], pan[m]["sign"], "2019-01", "2024-09")} for m in ("code", "fixed")}
    chk = {}
    for p, tol in (("A", 0.001), ("B", 0.003)):
        gap = np.abs(q3["code"][p][:, [0, 1, 3, 4]] - pubf3[p])
        chk[f"panel_{p}"] = dict(n=int(gap.size), max_gap=float(gap.max()), tol=tol, pass_=bool(gap.max() <= tol))
    lines3 = {}
    for p, (a, b) in (("A", ("1970-01", "2019-12")), ("B", ("2019-01", "2024-09"))):
        for j, qn in enumerate(QN):
            pdfv = arr(pubf3[p][:, [0, 1, None, 2, 3][j]]) if qn != "q50" else None
            lines3[f"panel_{p}_{qn}"] = line_entry(dates(a, b), dict(as_read=q3["code"][p][:, j], corrected=q3["fixed"][p][:, j]),
                                                   pdf=pdfv, model_free=True)
    ext = {}
    for m in ("code", "fixed"):
        e = {}
        for lab, a, b in (("GFC_2007m12_2009m6", "2007-12", "2009-06"), ("GFC_2007m1_2009m12", "2007-01", "2009-12"),
                          ("COVID_2020m2_2020m4", "2020-02", "2020-04"), ("COVID_2020m3_2021m12", "2020-03", "2021-12")):
            q = quant(pan[m]["std"], pan[m]["sign"], a, b); dd = dates(a, b)
            e[lab] = {qn: dict(min=float(np.nanmin(q[:, j])), month=dd[int(np.nanargmin(q[:, j]))]) for j, qn in ((2, "q50"), (1, "q25"), (0, "q05"))}
        q = quant(pan[m]["std"], pan[m]["sign"], "2020-04", "2020-04")[0]
        e["April_2020"] = dict(zip(QN, arr(q)))
        ext["as_read" if m == "code" else "corrected"] = e
    wA = win("2007-12", "2009-06"); offA = ix("1970-01")
    pdf_gfc = dict(q05_min=float(pubf3["A"][wA.start - offA:wA.stop - offA, 0].min()), q25_min=float(pubf3["A"][wA.start - offA:wA.stop - offA, 1].min()))
    printed = dict(GFC=dict(q50=-1.2, q25=-2.4, q05=-3.6), COVID=dict(q50=-3.9, q25=-19.0, q05=-62.7))
    ar = ext["as_read"]
    rnd = {f"{w}_{qn}": dict(printed=printed[w][qn], as_read=ar[k][qn]["min"], rounds_to_print=bool(abs(round(ar[k][qn]["min"], 1) - printed[w][qn]) < 1e-9),
                               gap=float(ar[k][qn]["min"] - printed[w][qn]))
           for w, k in (("GFC", "GFC_2007m12_2009m6"), ("COVID", "COVID_2020m2_2020m4")) for qn in ("q50", "q25", "q05")}
    chk["p307_minima_one_decimal"] = dict(n=6, max_gap=float(max(abs(v["gap"]) for v in rnd.values())), tol=0.05,
                                         pass_=all(v["rounds_to_print"] for v in rnd.values()), info_only=True,
                                         n_round_to_print=int(sum(v["rounds_to_print"] for v in rnd.values())),
                                         note="text check, excluded from the status: the GFC 5th-percentile low is -3.70 in the rebuild and in the "
                                              "published Fig 3A path (pdf_GFC_2007m12_2009m6_minima) against -3.6 in the text; the GFC 25th-percentile low is "
                                              "-2.34995 in both, -2.35 at two decimals, printed -2.4")
    R["A3_fig3"] = entry(
        "Fig 3 (p. 306): cross-section quantiles (5, 25, 50, 75, 95) of the 128 sign-adjusted standardized monthly series, Panel A 1970m1-2019m12, "
        "Panel B 2019m1-2024m9; p. 307 minima of the median, 25th and 5th percentiles in the GFC and COVID recessions "
        "(QQ_Plot_Data_monthly.m:8-11; ts_qplot.m:8-15; signs Read_and_transform_data_m.m:118-140)",
        dict(lines=lines3, extremes=ext, p307_printed_vs_as_read=rnd, pdf_GFC_2007m12_2009m6_minima=pdf_gfc,
             q05_GFC_gap_as_read_minus_printed=float(ar["GFC_2007m12_2009m6"]["q05"]["min"] - (-3.6)),
             q05_GFC_gap_pdf_path_minus_printed=float(pdf_gfc["q05_min"] - (-3.6))),
        summarize_validation(chk, "Panel A 0.001 SD and Panel B 0.003 SD against the PDF bands (5th, 25th, 75th, 95th; the median is not drawn in the "
                                  "published figure); p. 307 minima must round to the printed one-decimal values (GFC = NBER 2007m12-2009m6; COVID = 2020m2-2020m4)"),
        "Model-free: depends on the dating only, so the corrected curves are the same for 3 and 2 factors. The published Figure 3 carries no median line; "
        "the p. 307 medians are checked against the text only. GFC window = NBER recession 2007m12-2009m6; the alternative windows give the same minima "
        "when the minimum month lies inside both.")

    # ---------------------------------------------------------------- A6: Figure 6 and the p. 319 marginal R2 claims
    ps = page_panels(22); pn = ps[0]; L = lines_by_style(pn); tol = 0.01 * yrange(pn)
    pubF, pubFC = read_line(pn, L[("blue", "dashed")][0]), read_line(pn, L[("green", "solid")][0])
    chk = {"F": cmp_line(pubF, V["as_read"]["r2f"], tol), "F_and_C": cmp_line(pubFC, V["as_read"]["r2fg"], tol)}
    claims = {}
    for c in CELLS:
        o = cell[c]; mg = o["r2fg"] - o["r2f"]
        claims[cname(c)] = dict(marginal_Mar_Jul_2020=dict(zip(dates("2020-03", "2020-07"), arr(mg[win("2020-03", "2020-07")]))),
                                months_Mar_Jul_2020_above_0p60=int((mg[win("2020-03", "2020-07")] > 0.60).sum()),
                                max_marginal_from_2022m1=fl(np.nanmax(mg[win("2022-01", "2024-09")])),
                                month_of_max_from_2022m1=dates("2022-01", "2024-09")[int(np.nanargmax(mg[win("2022-01", "2024-09")]))],
                                mean_marginal_2023=fl(np.nanmean(mg[win("2023-01", "2023-12")])), max_marginal_2023=fl(np.nanmax(mg[win("2023-01", "2023-12")])),
                                mean_marginal_Mar_Jul_2020=fl(np.nanmean(mg[win("2020-03", "2020-07")])),
                                pooled_marginal_Mar_Jul_2020=o["pooled_marginal_Mar_Jul_2020"],
                                r2_F_overall=fl(o["fm"]["r2_f"]), r2_FC_overall=fl(o["fm"]["r2_fg"]))
    w6 = win("2020-03", "2024-09")
    lines6 = {"F": line_entry(dates("2020-03", "2024-09"), {k: V[k]["r2f"][w6] for k in VERS}, pub_on_dates(pubF, "2020-03", "2024-09")),
              "F_and_C": line_entry(dates("2020-03", "2024-09"), {k: V[k]["r2fg"][w6] for k in VERS}, pub_on_dates(pubFC, "2020-03", "2024-09")),
              "marginal_C": line_entry(dates("2020-03", "2024-09"), {k: (V[k]["r2fg"] - V[k]["r2f"])[w6] for k in VERS})}
    R["A6_fig6"] = entry(
        "Fig 6 (p. 319): cross-sectional R2 by month 2020m3-2024m9 over all 128 series, F only and F and C; marginal R2 of C = difference "
        "(OOS_Sample_Rslt.m:57-99; Plot_R2.m:10-12; p. 319 fn 15)", dict(lines=lines6, p319_claims_by_cell=claims),
        summarize_validation(chk, f"1 percent of the axis range ({tol:.4f}) on the PDF paths; points on the box edge excluded"),
        "p. 319 claims: marginal R2 above 60 percent March-July 2020; below 10 percent from 2022 on; essentially zero in 2023. The 'marginal_C' line is not "
        "drawn in the paper (difference of the two plotted lines).")

    # ---------------------------------------------------------------- A7: Figure 7
    ps = sorted(page_panels(23), key=lambda p: p["frame"][1]); chk = {}; lines7 = {}; inner = {}
    for pn, p, (a, b) in zip(ps, "ABC", (("1970-01", "2019-12"), ("2019-01", "2024-09"), ("2019-01", "2024-08"))):
        pubq, inner[p] = bands_to_quantiles(pn, a, b); tol = 0.01 * yrange(pn)
        mine = V["as_read"]["q7"][p][:, [0, 1, 3, 4]]; gap = np.abs(mine - pubq)
        chk[f"panel_{p}"] = dict(n=int(np.isfinite(gap).sum()), max_gap=float(np.nanmax(gap)), tol=tol, pass_=bool(np.nanmax(gap) <= tol))
        for j, qn in enumerate(QN):
            pdfv = arr(pubq[:, [0, 1, None, 2, 3][j]]) if qn != "q50" else None
            lines7[f"panel_{p}_{qn}"] = line_entry(dates(a, b), {k: V[k]["q7"][p][:, j] for k in VERS}, pdfv)
    apr = {cname(c): dict(B=dict(zip(QN, arr(cell[c]["q7"]["B"][dates("2019-01", "2024-09").index("2020-04")]))),
                          C=dict(zip(QN, arr(cell[c]["q7"]["C"][dates("2019-01", "2024-08").index("2020-04")])))) for c in CELLS}
    R["A7_fig7"] = entry(
        "Fig 7 (p. 320): cross-section quantiles of residuals; A, B: residuals on F (1970m1-2019m12; 2019m1-2024m9); C: residuals on F, C(t+1), C(t), "
        "C(t-1) estimated 1970m1-2024m9, plotted 2019m1-2024m8 (Factor_Model_monthly.m:31-46, 63-68; ts_qplot.m)",
        dict(lines=lines7, April_2020_by_cell=apr, pdf_band_inner_edge_gap=inner),
        summarize_validation(chk, "1 percent of each panel's axis range on the PDF band edges (5th, 25th, 75th, 95th); months where the box clips a band excluded"),
        "The published Figure 7 draws no median; q50 is stored for completeness.")

    # ---------------------------------------------------------------- A8: Figure 8
    names8 = ["CES: Total Nonfarm", "PCE: Q Personal consumption expenditures (PCE)", "PCE: Q Goods", "PCE: Q Services",
              "PCE: Q     Furnishings and durable household equipment", "PCE: Q     Food services and accommodations",
              "Gov Transfers to Persons real", "Personal Income real"]
    G8 = grid_panels(24, 2); flat = [p for row in G8 for p in row]; chk = {}; lines8 = {}
    w8, d8 = win("2019-10", "2022-01"), dates("2019-10", "2022-01")
    for k8, (pn, nm) in enumerate(zip(flat, names8)):
        lab = "ABCDEFGH"[k8]; i = didx(V["as_read"]["meta"], nm); L = lines_by_style(pn); tol = 0.01 * yrange(pn)
        for ln, st, key in (("data", ("black", "solid"), "S"), ("F_fit", ("blue", "dashed"), "fitF"), ("F_and_C_fit", ("orange", "dotted"), "fitFC")):
            pub = read_line(pn, L[st][0])
            chk[f"{lab}_{ln}"] = cmp_line(pub, V["as_read"][key][:, i], tol)
            lines8[f"panel_{lab}_{ln}"] = line_entry(d8, {k: V[k][key][w8, i] for k in VERS}, pub_on_dates(pub, "2019-10", "2022-01"))
        lines8[f"panel_{lab}_{'data'}"]["series"] = nm.strip()
    R["A8_fig8"] = entry(
        "Fig 8 (p. 321): standardized data, F fit and F-and-C fit for 8 aggregates, 2019m10-2022m1 (Factor_Fits.m:20-50; Factor_Model_monthly.m:19-26)",
        dict(lines=lines8, panels=dict(zip("ABCDEFGH", [n.strip() for n in names8]))),
        summarize_validation(chk, "1 percent of each panel's axis range on the PDF paths; points on the box edge excluded"),
        "The figure note mentions quarterly GDP although no panel shows GDP.")

    # ---------------------------------------------------------------- A9: Figure 9, the regression fit and the Gamma-ratio spread
    ps = sorted(page_panels(26), key=lambda p: p["frame"][0]); chk = {}; lines9 = {}
    for pn, p, (a, b) in zip(ps, "AB", (("1970-01", "2020-02"), ("2020-01", "2024-09"))):
        L = lines_by_style(pn); tol = 0.01 * yrange(pn); w = win(a, b)
        for ln, st, key in (("regression_fit", ("black", "solid"), "fit9"), ("C", ("blue", "dashed"), "C9")):
            pub = read_line(pn, L[st][0]); chk[f"{p}_{ln}"] = cmp_line(pub, V["as_read"][key], tol)
            lines9[f"panel_{p}_{ln}"] = line_entry(dates(a, b), {k: V[k][key][w] for k in VERS}, pub_on_dates(pub, a, b))
        for key in ("gapp_scaled", "spread_gam", "spread_135"):
            lines9[f"panel_{p}_{key}"] = line_entry(dates(a, b), {k: V[k][key][w] for k in VERS})
    f9 = {cname(c): cell[c]["fig9"] for c in CELLS}
    wgap = f9[cname(PUB)]["weight_gamma_growth_units"] - 13.5
    chk["weight_13p5"] = dict(n=1, max_gap=abs(wgap), tol=0.2, pass_=abs(wgap) <= 0.2)
    R["A9_fig9"] = entry(
        "Fig 9 (p. 323): plotted line = OLS fit of C on standardized PCE goods and services growth and a constant, estimated 2020m3-2024m9 "
        "(C_Factor_PCE_Spread_Approximation.m:12-16; Figure_9_Plots.m:13-15); the Gamma-ratio spread of the text (p. 323) with weight "
        "-(Gamma_services/Gamma_goods)(sd_goods/sd_services) in growth units; correlations with C",
        dict(lines=lines9, by_cell=f9),
        summarize_validation(chk, "1 percent of each panel's axis range on the PDF paths; growth-unit weight 13.5 within 0.2"),
        "The plotted 'weighted goods-services spread' is the regression fit; the Gamma-weighted spread g_app (C_Factor_PCE_Spread_Approximation.m:12) is "
        "computed and never used. gapp_scaled = OLS projection of C on [g_app, 1] over 2020m3-2024m9 (on C's scale, for plotting); spread_gam = "
        "dln(goods) - w_gamma dln(services) in growth units; spread_135 = the same with the printed 13.5. Correlations use the months where both are defined. "
        "Weights are stated in the convention dln(goods) - w dln(services); the regression puts negative coefficients on both standardized growth rates, "
        "so weight_regression_growth_units is negative: the plotted line is proportional to -(dln goods + |w| dln services) plus a constant.")

    # ---------------------------------------------------------------- A11: Figure 10 and the shock-on-deaths coefficients
    ps = sorted(page_panels(28), key=lambda p: p["frame"][0]); chk = {}; lines10 = {}
    for pn, p, (a, b) in zip(ps, "AB", (("2020-01", "2024-09"), ("2020-07", "2024-09"))):
        L = lines_by_style(pn); w = win(a, b)
        pubD = read_line(pn, L[("black", "solid")][0], "L", yscale=1e4)
        pubE = read_line(pn, L[("red", "dashed")][0], "R")
        chk[f"{p}_deaths"] = cmp_line(pubD, deaths, 0.01 * yrange(pn, "L") * 1e4)
        chk[f"{p}_shock"] = cmp_line(pubE, V["as_read"]["eta"], 0.01 * yrange(pn, "R"))
        lines10[f"panel_{p}_shock"] = line_entry(dates(a, b), {k: V[k]["eta"][w] for k in VERS}, pub_on_dates(pubE, a, b))
        lines10[f"panel_{p}_deaths"] = dict(dates=dates(a, b), data=arr(deaths[w]), pdf=pub_on_dates(pubD, a, b))
    target = np.array([0.083, 0.027, 0.025, 0.013]); specs = []
    for dep in ("eta", "C"):
        for start in ("2020-01", "2020-02", "2020-03", "2020-04"):
            for const in (True, False):
                for lagd in (0, 1, -1):
                    for unit in (1.0, 1e3, 1e4, 1e5):
                        specs.append(dict(dependent=dep, start=start, constant=const, deaths_lag=lagd, unit=unit))
    def coefs(o, sp):
        out = []; t0 = ix(sp["start"]); dep = o["eta"] if sp["dependent"] == "eta" else o["fm"]["g"]
        for k in range(4):
            w = slice(t0 + 8 * k, t0 + 8 * k + 8)
            x = sw.lag(deaths, sp["deaths_lag"])[w] / sp["unit"]; y = dep[w]
            X = np.column_stack([x, np.ones(8)]) if sp["constant"] else x[:, None]
            out.append(float(sw.ols(y, X)[0]))
        return out
    allc = [np.array(coefs(V["as_read"], sp)) for sp in specs]
    res = sorted((float(np.abs(c - target).max()), i) for i, c in enumerate(allc))
    rat = sorted((float(np.abs(c / c[0] - target / target[0]).max()), i) for i, c in enumerate(allc))   # unit-free: ratios to window 1
    best = specs[res[0][1]]; reproducible = res[0][0] <= 0.002
    nominal = dict(dependent="eta", start="2020-03", constant=True, deaths_lag=0, unit=1e4)
    coef_tab = {cname(c): dict(best_spec=coefs(cell[c], best), nominal_spec=coefs(cell[c], nominal)) for c in CELLS}
    top = [dict(spec=specs[i], max_gap=g_, coefs=allc[i].tolist()) for g_, i in res[:5]]
    topr = [dict(spec=specs[i], max_ratio_gap=g_, ratios=(allc[i] / allc[i][0]).tolist()) for g_, i in rat[:3]]
    chk["p324_coefficients"] = dict(n=4, max_gap=res[0][0], tol=0.002, pass_=bool(reproducible), info_only=True,
                                    note="text check, excluded from the status of Fig 10; label: " +
                                         ("reproduced" if reproducible else "not reproducible from the package"))
    eta_corr = {f"{k}_vs_as_read": corr_gap(V["as_read"]["eta"][win("2020-03", "2023-02")], V[k]["eta"][win("2020-03", "2023-02")])
                for k in ("corrected_3F", "corrected_2F")}
    R["A11_shocks"] = entry(
        "eps^C = residual of C on one lag of (C, F) fitted 2020m7-2023m2, zero outside 2020m3-2023m2 (Figure_10_CShocks_Deaths.m:34-44; "
        "decompose_f_and_g.m:1-13); Fig 10 (p. 325) with CDC monthly deaths (Covid_Deaths_Monthly.xlsx J2:J61); p. 324 coefficients of the shock "
        "on deaths over four 8-month windows, searched over window start, constant, deaths timing and units",
        dict(lines=lines10, eps_C_corr_2020m3_2023m2=eta_corr, p324_printed=target.tolist(), p324_search_size=len(specs),
             p324_best_spec=best, p324_best_max_gap=res[0][0], p324_top5=top, p324_coefficients_by_cell=coef_tab,
             p324_printed_ratios_to_window1=(target / target[0]).tolist(), p324_best_ratio_match_top3=topr,
             p324_status="reproduced within 0.002" if reproducible else "not reproducible from the package",
             nominal_spec=nominal),
        summarize_validation(chk, "Fig 10: 1 percent of each axis range on the PDF paths (deaths on the left axis, x1e4; shock on the right axis); "
                                  "p. 324 coefficients within 0.002 of the print for some specification in the search"),
        "The p. 324 regressions are in no script of the package. Search: dependent variable eps^C (the text) or C (alternative reading); window start "
        "2020m1-2020m4 (four consecutive 8-month windows); with and without a constant; deaths in the same month, lagged or led one month; deaths in "
        "units, thousands, ten-thousands, hundred-thousands. The ratio test (coefficients relative to the first window) does not depend on units. "
        "'nominal_spec' = the text's reading (eps^C, windows from March 2020, constant, deaths in ten-thousands as on the Fig 10 axis). The "
        "p324_coefficients check is a text check and does not enter the status of Fig 10.")

    # ---------------------------------------------------------------- A12: Figures 11, 12, 13 and the p. 324 "about 2.5 times"
    chk = {}; lines11 = {}; w11, d11 = win("2020-01", "2022-12"), dates("2020-01", "2022-12")
    G11 = grid_panels(29, 2)
    pnames = ["C", "F1", "F2", "F3"]
    for row, pnm in zip(G11, pnames):
        for col, (pn, (a, b)) in enumerate(zip(row, (("2020-01", "2022-12"), ("2020-07", "2022-12")))):
            L = lines_by_style(pn); tol = 0.01 * yrange(pn)
            for ln, st in (("factor", ("black", "solid")), ("C_shock_component", ("orange", "dotted")), ("F_shock_component", ("blue", "dashed"))):
                k = pnames.index(pnm)
                ser = {"factor": V["as_read"]["gz"] if k == 0 else V["as_read"]["fm"]["F"][:, k - 1],
                       "C_shock_component": V["as_read"]["g1"] if k == 0 else V["as_read"]["f1"][:, k - 1],
                       "F_shock_component": V["as_read"]["g2"] if k == 0 else V["as_read"]["f2"][:, k - 1]}[ln]
                pub = read_line(pn, L[st][0]); chk[f"{pnm}_{'left' if col == 0 else 'right'}_{ln}"] = cmp_line(pub, ser, tol)
                if col == 0:
                    def pick(o):
                        if k == 0: return {"factor": o["gz"], "C_shock_component": o["g1"], "F_shock_component": o["g2"]}[ln][w11]
                        if k - 1 >= o["fm"]["F"].shape[1]: return np.full(len(d11), NAN)
                        return {"factor": o["fm"]["F"], "C_shock_component": o["f1"], "F_shock_component": o["f2"]}[ln][w11, k - 1]
                    lines11[f"panel_{'ABCD'[k]}_{pnm}_{ln}"] = line_entry(d11, {kk: pick(V[kk]) for kk in VERS}, pub_on_dates(pub, "2020-01", "2022-12"))
    # p. 324: F2, F2^F, C-shock part, VAR(6) residual in January and March 2021; largest values after summer 2020
    def top3(x, a="2020-09", b="2024-09"):
        s = x[win(a, b)]; o = np.argsort(-s)[:3]; dd = dates(a, b); return [[dd[i], float(s[i])] for i in o]
    r25 = {}
    for c in CELLS:
        o = cell[c]; e = {}
        for nm_, x in (("F2", o["fm"]["F"][:, 1]), ("F2_F_shock_part", o["f2"][:, 1]), ("F2_C_shock_part", o["f1"][:, 1]), ("VAR6_residual_F2", o["res6"][:, 1])):
            jan, mar = float(x[ix("2021-01")]), float(x[ix("2021-03")])
            e[nm_] = dict(jan_2021=jan, mar_2021=mar, ratio_mar_jan=mar / jan, top3_after_2020m8=top3(x))
        e["C_feedback_max_abs_g2_over_max_abs_C_2020m3_2022m12"] = float(np.abs(o["g2"][win("2020-03", "2022-12")]).max()
                                                                         / np.abs(o["fm"]["g"][win("2020-03", "2022-12")]).max())
        r25[cname(c)] = e
    rr = r25[cname(PUB)]["F2"]["ratio_mar_jan"]
    chk["p324_ratio_2p5_F2"] = dict(n=1, max_gap=abs(rr - 2.5), tol=0.05, pass_=abs(rr - 2.5) <= 0.05)
    # Figure 12: the six series the code draws and the six labels printed
    cand = {"PCE": "PCE: Q Personal consumption expenditures (PCE)", "services": "PCE: Q Services", "goods": "PCE: Q Goods",
            "durable_goods": "PCE: Q   Durable goods", "nondurable_goods": "PCE: Q   Nondurable goods",
            "food_services_accommodations": "PCE: Q     Food services and accommodations", "transportation_services": "PCE: Q     Transportation services"}
    code_panels = ["PCE", "services", "durable_goods", "nondurable_goods", "food_services_accommodations", "transportation_services"]
    label_panels = ["PCE", "services", "goods", "durable_goods", "nondurable_goods", "food_services_accommodations"]
    G12 = grid_panels(30, 2) + grid_panels(31, 2); lines12 = {}; match12 = {}; stretch12 = {}
    for kp, row in enumerate(G12):
        lab = "ABCDEF"[kp]
        for col, (pn, (a, b)) in enumerate(zip(row, (("2020-01", "2022-12"), ("2020-07", "2022-12")))):
            L = lines_by_style(pn); tol = 0.01 * yrange(pn)
            pubs = {ln: read_line(pn, L[st][0]) for ln, st in (("data", ("black", "solid")), ("F_plus_C", ("green", "dashed")),
                                                               ("C_shock", ("orange", "dotted")), ("F_shock", ("blue", "dashed")))}
            keys = {"data": "S", "F_plus_C": "fitFCz", "C_shock": "fit1", "F_shock": "fit2"}
            i = didx(V["as_read"]["meta"], cand[code_panels[kp]]); side = "left" if col == 0 else "right"
            al, be, fx = line_art_stretch(pn, L[("black", "solid")][0], V["as_read"]["S"][:, i])
            stretch12[f"{lab}_{side}"] = dict(alpha=al, beta=be, fixed_point_page_y=fx, frame_top_page_y=pn["frame"][1], frame_bottom_page_y=pn["frame"][3])
            for ln, pub in pubs.items():
                c_ = cmp_line(pub, V["as_read"][keys[ln]][:, i], tol)
                st = {"data": ("black", "solid"), "F_plus_C": ("green", "dashed"), "C_shock": ("orange", "dotted"), "F_shock": ("blue", "dashed")}[ln]
                c2 = cmp_line(read_line(pn, L[st][0], ab=(al, be)), V["as_read"][keys[ln]][:, i], tol)
                c_.update(max_gap_after_stretch=c2["max_gap"], pass_after_stretch=c2["pass_"])
                chk[f"{lab}_{side}_{ln}"] = c_
            if col == 0:
                dist = {nm_: max(cmp_line(pubs[ln], V["as_read"][keys[ln]][:, didx(V["as_read"]["meta"], d_)], tol)["max_gap"] for ln in pubs)
                        for nm_, d_ in cand.items()}
                match12[lab] = dict(label_printed=label_panels[kp], code_draws=code_panels[kp], best_match=min(dist, key=dist.get),
                                    max_gap_by_candidate=dist, pdf_data=pub_on_dates(pubs["data"], "2020-01", "2022-12"))
    for nm_, d_ in cand.items():
        for ln, key in (("data", "S"), ("F_plus_C", "fitFCz"), ("C_shock", "fit1"), ("F_shock", "fit2")):
            lines12[f"{nm_}_{ln}"] = line_entry(d11, {kk: V[kk][key][w11, didx(V[kk]["meta"], d_)] for kk in VERS})
    # Figure 13: cumulated levels, 2020m1-2024m9
    G13 = sorted(page_panels(32), key=lambda p: p["frame"][0]); lines13 = {}; w13, d13 = win("2020-01", "2024-09"), dates("2020-01", "2024-09")
    for pn, (lab, nm_) in zip(G13, (("A_employment", "CES: Total Nonfarm"), ("B_unemployment_rate", "CPS: Unemployment Rate"))):
        L = lines_by_style(pn); tol = 0.01 * yrange(pn)
        for ln, st, key in (("data", ("black", "solid"), "S"), ("F_plus_C", ("green", "dashed"), "fitFCz"), ("C_shock", ("red", "dotted"), "fit1"),
                            ("F_shock", ("blue", "dashed"), "fit2")):
            def lev13(o):
                i = didx(o["meta"], nm_); full = np.full(len(CAL), NAN); full[w13] = np.cumsum(o[key][w13, i] * o["sd"][i]); return full
            pub = read_line(pn, L[st][0]); chk[f"13{lab[0]}_{ln}"] = cmp_line(pub, lev13(V["as_read"]), tol)
            lines13[f"panel_{lab}_{ln}"] = line_entry(d13, {kk: lev13(V[kk])[w13] for kk in VERS}, pub_on_dates(pub, "2020-01", "2024-09"))
    R["A12_fig11_13"] = entry(
        "Figs 11-13 (pp. 326-329): decomposition of C and F into C-shock and F-shock parts (decompose_f_and_g.m; C zeroed after 2023m2, "
        "Factor_Shock_Decomp.m:24, Variable_Shock_Decomp_Figure_12.m:26, ..._Figure_13.m:26); Fig 12 monthly growth of PCE series in SD units "
        "(..._Figure_12.m:37-42, 50-68); Fig 13 cumulated Std x SD from 2020m1 (..._Figure_13.m:69-82); p. 324 January and March 2021 values",
        dict(fig11=lines11, fig12=dict(series=lines12, code_panels=code_panels, label_panels=label_panels, pdf_panel_match=match12,
                                        line_art_stretch_by_panel=stretch12),
             fig13=lines13, p324_2p5_by_cell=r25),
        summarize_validation(chk, "1 percent of each panel's axis range on the PDF paths (Fig 12 checked against the series the code draws in each "
                                  "panel); F2 March/January 2021 ratio within 0.05 of 2.5. Diagnostic for Fig 12 (model-free data line in every panel): "
                                  "page_y(published) = alpha + beta * page_y(rebuilt data) fitted on the data line; where beta differs from 1 the "
                                  "published line art is stretched against its axes, and max_gap_after_stretch recomputes every line with the stretch undone"),
        "Fig 12 rows C and E (one column each) and F (both columns) have line art stretched by 0.76 and 1.30 percent from the top of the frame "
        "(line_art_stretch_by_panel: beta 1.0076, 1.0076, 1.0130, fixed point at the frame top); with the stretch undone every line matches. "
        "Fig 11 and Fig 12 right-hand panels (2020m7-2022m12) plot the same arrays from 2020m7. With 2 factors Fig 11 has no Panel D (stored as nulls). "
        "Fig 12 series are stored for all seven candidates; code_panels lists what the code draws in panels A-F, label_panels what the paper prints. "
        "VAR6_residual_F2 = residual of the F2^F equation of the VAR(6) in F^F estimated 1985m1-2020m2 (VAR_Ftilde_CounterFactual.m:32-59), the shock "
        "the counterfactual removes.")

    # ---------------------------------------------------------------- A14: Figure 14 shock SDs and impulse responses
    G14 = grid_panels(34, 2); chk = {}; lines14 = {}
    smp = {"solid": "1985m1-2020m2", "dotted": "2020m3-2024m9", "dashed": "2021m7-2024m9"}
    for i, row in enumerate(G14):
        for j, pn in enumerate(row):
            L = lines_by_style(pn); tol = 0.01 * yrange(pn)
            for (colr, kind), pl in L.items():
                pub = read_line(pn, pl[0], month=False)
                ser = V["as_read"]["irf"][smp[kind]][:, i, j]
                chk[f"F{i + 1}_shock{j + 1}_{smp[kind]}"] = cmp_line(pub, ser, tol)
                lines14[f"F{i + 1}_to_shock{j + 1}_{smp[kind]}"] = dict(
                    horizons=list(range(7)), pdf=pub_on_dates(pub, 0, 6, month=False),
                    **{kk: arr(V[kk]["irf"][smp[kind]][:, i, j]) for kk in VERS},
                    compare=dict(as_read_vs_corrected_3F=corr_gap(V["as_read"]["irf"][smp[kind]][:, i, j], V["corrected_3F"]["irf"][smp[kind]][:, i, j]),
                                 as_read_vs_corrected_2F=corr_gap(V["as_read"]["irf"][smp[kind]][:, i, j], V["corrected_2F"]["irf"][smp[kind]][:, i, j])))
    sds = {cname(c): {k: dict(shock1=float(cell[c]["G"][k][0, 0]), shock2=float(cell[c]["G"][k][1, 1])) for k in cell[c]["G"]} for c in CELLS}
    sdsT = {cname(c): cell[c]["var14"] for c in CELLS}
    printed14 = dict(shock1=[0.33, 0.43, 0.34], shock2=[0.42, 1.24, 0.42])
    pr = sds[cname(PUB)]; ks = list(pr)
    ok = all(abs(round(pr[ks[t]][s], 2) - printed14[s][t]) < 1e-9 for s in printed14 for t in range(3))
    gmax = max(abs(pr[ks[t]][s] - printed14[s][t]) for s in printed14 for t in range(3))
    chk["shock_SDs_two_decimals"] = dict(n=6, max_gap=float(gmax), tol=0.005, pass_=bool(ok))
    stata = {"1985m1-2020m2": stata_oirf(sw.PKG / "STATA/VAR_F1F2.log"),
             "2021m7-2024m9": stata_oirf(sw.PKG / "STATA/VAR_F1F2_2.log")}
    for k, so in stata.items():
        gap = np.abs(V["as_read"]["oirfT"][k] - so)
        chk[f"stata_log_oirf_{k}"] = dict(n=int(np.isfinite(gap).sum()), max_gap=float(np.nanmax(gap)), tol=1e-5, pass_=bool(np.nanmax(gap) <= 1e-5))
    irf_tab = {cname(c): {k: {f"F{i + 1}_to_shock{j + 1}": arr(cell[c]["irf"][k][:, i, j]) for i in range(2) for j in range(2)} for k in cell[c]["irf"]} for c in CELLS}
    R["A14_fig14"] = entry(
        "Fig 14 (p. 331): VAR(2), no constant, in the first two factors cleaned of eps^C lags 0-4 (cleaning 2020m3-2023m2); samples 1985m1-2020m2, "
        "2020m3-2024m9, 2021m7-2024m9; Cholesky of Sigma/(T-k), k = 4; responses at horizons 0-6 to a shock with unit own impact scaled by the "
        "1985m1-2020m2 shock SD; no bands (F1F2_VAR_Split_Sample.m:26-96, 201-203, 261-273)",
        dict(lines=lines14, shock_SD_Sigma_over_T_minus_k=sds, shock_SD_both_dof_from_sw_check_var14=sdsT, printed_SD=printed14, irf_by_cell=irf_tab),
        summarize_validation(chk, "six SDs round to the printed two decimals; IRF lines within 1 percent of each panel's axis range on the PDF paths; "
                                  "one-SD (Sigma/T) responses within 1e-5 of the oirf point estimates printed in STATA/VAR_F1F2.log and VAR_F1F2_2.log"),
        "Line keys: F{i}_to_shock{j} = response of factor i to shock j (row i, column j of the figure). The Stata bands (Sigma/T) are not rebuilt.")

    R["_meta"] = dict(driver="code/sw_figures.py", library="code/swlib.py (imported unchanged)",
                      pdf=str(sw.PDF.relative_to(ROOT)), pdf_page_index=dict(fig3=9, fig6=22, fig7=23, fig8=24, fig9=26, fig10=28, fig11=29, fig12=[30, 31], fig13=32, fig14=34),
                      journal_page="PDF page index + 297", grid=[cname(c) for c in CELLS], versions={k: cname(v) for k, v in VERS.items()},
                      conventions="code = data as read by the package (First_Obs = [1939 1] in IP_Markets_Data.m:11, IP_Industries_Data.m:11); fixed = [1919 1]; "
                                  "theirs = SSR change <= 1e-6*nt*ns (fac_est_ols.m:3, 29); full = SSR change <= 1e-12*SSR. Dates 'YYYY-MM'. pass_ = within tolerance.",
                      validation_status={k: v["validation"]["status"] for k, v in R.items() if isinstance(v, dict) and "validation" in v})
    return R


def clean(x):
    if isinstance(x, dict): return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)): return fl(float(x))
    if isinstance(x, (np.integer,)): return int(x)
    if isinstance(x, np.bool_): return bool(x)
    return x


if __name__ == "__main__":
    R = clean(main())
    OUTDIR.mkdir(parents=True, exist_ok=True)
    with open(OUTDIR / "sw_figures.json", "w") as f:
        json.dump(R, f, indent=1, allow_nan=False)
    print(json.dumps(R["_meta"]["validation_status"]))
    print(f"runtime_seconds {time.time() - T0:.1f}")
