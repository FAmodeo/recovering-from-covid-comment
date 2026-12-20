"""How much of Stock and Watson's COVID factor C, and of its loadings Gamma, is April 2020.

Run from the package root:  python3.13 -I code/april2020.py   ->  output/results/april2020.json
code/swlib.py is imported unchanged; the factor model, C and Gamma are its factor_model(), which mirrors
OOS_Sample_Rslt.m: F in the COVID sample by cross-section regression on the 77 loadings (:23-31), C = first eigenvector of
the part of the panel orthogonal to the loadings (:33-42), Gamma_i = OLS of x~_it = x_it - F_t'lambda_i on C_t over
2020m3-2024m9 (:43-51), C normalized to 1 in 2020m4 (2020Q2 quarterly; :101-116). Hence, with C_anchor = 1,
    Gamma_i = sum_t C_t x~_it / sum_t C_t^2 = sum_t w_t (x~_it / C_t),  w_t = C_t^2 / sum_s C_s^2,
and the April 2020 term is w_Apr x~_i,Apr / C_Apr = x~_i,Apr / sum C^2. Cells: as read 3F (published), corrected 3F,
corrected 2F, all with their convergence rule (fac_est_ols.m:3). Stock and Watson's package is read as data only.
"""
import sys, json, time
from pathlib import Path

T0 = time.time()
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "output/results/april2020.json"
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "code"))
import warnings
warnings.filterwarnings("ignore", message="Workbook contains no default style")
import numpy as np
import swlib as sw

P, CAL_M, CAL_Q = sw.P, sw.CAL_M, sw.CAL_Q
MSET = (P("1970-01"), P("2020-02")), (P("2020-03"), P("2024-09")), P("2020-04")
QSET = (P("1970Q1"), P("2019Q4")), (P("2020Q1"), P("2024Q3")), P("2020Q2")
CELLS = {"as_read_3F": ("code", 3), "corrected_3F": ("fixed", 3), "corrected_2F": ("fixed", 2)}
ROWS2A = ["Qpceall", "Qpcegoods", "Qpcegdsdur", "Qpcegdsdurmotorveh", "Qpcegdsdurfurn", "Qpcegdsdurrecgoods", "Qpcegdsdurother",
          "Qpcegdsnd", "Qpcegdsndfood", "Qpcegdsndclothes", "Qpcegdsndenergy", "Qpcegdsndother", "Qpceservices", "Qpceserhealth",
          "Qpcesertrans", "Qpceserrec", "Qpceserfoodacc", "Qpceserfin", "Qpceserhousxenergy", "Qpceserhousenergy", "Qpceserother", "Qpcenpish"]
ROWS2B = ["Gross domestic product", "CES: Total Nonfarm", "Nonfarm Business Sector: Labor Productivity (Output per Hour) for All Workers",
          "CPS: Unemployment Rate", "CPS: LFPR"]
SHOW_M = {"goods": "Qpcegoods", "total_pce": "Qpceall", "services": "Qpceservices"}
SHOW_Q = {"gdp": "Gross domestic product", "unemployment": "CPS: Unemployment Rate", "employment": "CES: Total Nonfarm"}
# ledger ids cfx.pce_gap_2022m12.* (Figure 16 PCE gap at 2022m12)
LEDGER_GAP = {"as_read_3F": 5.332440023160956, "corrected_3F": 1.8700186887187442, "corrected_2F": 2.5815980735639954}


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def pieces(pan, f, anchor):
    """C, x~ and Gamma over the COVID sample, rebuilt from factor_model's output; checks Gamma = sum C x~ / sum C^2."""
    post, cal = f["post"], pan["cal"]
    C = f["g"][post]
    xt = pan["std"][post] - f["F"][post] @ f["lam"].T                    # x~_it, OOS_Sample_Rslt.m:46
    sc2 = float((C ** 2).sum())
    gam = C @ xt / sc2
    a = int(np.flatnonzero(cal[post] == anchor)[0])
    fit_a = f["F"][post][a] @ f["lam"].T                                  # conventional factors' fit at the anchor date
    return dict(C=C, xt=xt, sc2=sc2, gam=gam, a=a, cal=cal[post], fit_a=fit_a, S_a=pan["std"][post][a],
                gap_to_factor_model=float(np.abs(gam - f["Gam"]).max()))


def concentration(p, window):
    C, cal = p["C"], p["cal"]
    w = C ** 2 / p["sc2"]
    m = np.asarray((cal >= P(window[0])) & (cal <= P(window[1])))
    return dict(share_anchor=float(w[p["a"]]), share_window=float(w[m].sum()), window=list(window),
                n_effective=float(p["sc2"] ** 2 / (C ** 4).sum()), sum_C2=p["sc2"], C_anchor=float(C[p["a"]]),
                first_values={str(cal[i]): float(C[i]) for i in range(min(8, len(C)))})


def apr_term(p):
    return p["C"][p["a"]] * p["xt"][p["a"]] / p["sc2"]                     # w_a x~_a / C_a


def cross_section(p, sel):
    """April term as a share of Gamma, and how much of the cross-series pattern of Gamma the April term carries."""
    g, A, xa = p["gam"][sel], apr_term(p)[sel], p["xt"][p["a"]][sel]
    sh = A / g
    X = np.column_stack([np.ones(len(g)), xa])
    b = np.linalg.lstsq(X, g, rcond=None)[0]
    e = g - X @ b
    return dict(n=int(len(g)), share_quantiles={q: float(np.quantile(sh, q)) for q in (0.1, 0.25, 0.5, 0.75, 0.9)},
                frac_share_in_0p5_1p5=float(np.mean((sh >= 0.5) & (sh <= 1.5))),
                corr_gamma_xtilde_anchor=float(np.corrcoef(g, xa)[0, 1]), slope_gamma_on_xtilde_anchor=float(b[1]),
                r2_gamma_on_xtilde_anchor=float(1 - (e ** 2).sum() / ((g - g.mean()) ** 2).sum()),
                frac_sum_sq_gamma_left_after_april_term=float(((g - A) ** 2).sum() / (g ** 2).sum()))


def gam_weighted(p, v_anchor):
    """Gamma with C held fixed and the anchor date's observation weight set to v_anchor (0 = dropped) in the OLS."""
    v = np.ones(len(p["C"])); v[p["a"]] = v_anchor
    return (v * p["C"]) @ p["xt"] / (v * p["C"] ** 2).sum(), float(v[p["a"]] * p["C"][p["a"]] ** 2 / (v * p["C"] ** 2).sum())


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


t = time.time()
pan, panq, fm, fq = {}, {}, {}, {}
for d in ("code", "fixed"):
    meta_m, data_m = sw.monthly_dataset(d)
    pan[d] = sw.transform(meta_m, data_m, CAL_M, MSET[0], MSET[1], 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
    panq[d] = sw.quarterly_panel(d, meta_m, data_m)
for c, (d, k) in CELLS.items():
    fm[c] = sw.factor_model(pan[d], k, *MSET)
    fq[c] = sw.factor_model(panq[d], k, *QSET, monthly=False)
meta, metaq = pan["code"]["meta"], panq["code"]["meta"]
ia = [int(np.flatnonzero(meta["name"] == r)[0]) for r in ROWS2A]
ib = [int(np.flatnonzero(metaq["desc"].str.strip() == r)[0]) for r in ROWS2B]
im = {k: int(np.flatnonzero(meta["name"] == v)[0]) for k, v in SHOW_M.items()}
iq = {k: int(np.flatnonzero(metaq["desc"].str.strip() == v)[0]) for k, v in SHOW_Q.items()}
pm = {c: pieces(pan[CELLS[c][0]], fm[c], MSET[2]) for c in CELLS}
pq = {c: pieces(panq[CELLS[c][0]], fq[c], QSET[2]) for c in CELLS}
t_build = time.time() - t
R = {}

# ---------------------------------------------------------------- 6 (validation first): Figure 16 PCE gap, baseline
t = time.time()
cf_base = {c: sw.counterfactual(pan[CELLS[c][0]], fm[c], CAL_M) for c in CELLS}
val = dict(goods_gamma={c: float(fm[c]["Gam"][im["goods"]]) for c in CELLS},
           pce_gap_2022m12={c: float(cf_base[c]["pce_gap_2022m12_pct"]) for c in CELLS},
           pce_gap_minus_ledger={c: float(cf_base[c]["pce_gap_2022m12_pct"] - LEDGER_GAP[c]) for c in CELLS},
           gamma_rebuilt_minus_factor_model=dict(monthly={c: pm[c]["gap_to_factor_model"] for c in CELLS},
                                                 quarterly={c: pq[c]["gap_to_factor_model"] for c in CELLS}),
           n_monthly_series=int(len(meta)), n_quarterly_series=int(len(metaq)))
val["passed"] = bool(abs(val["goods_gamma"]["as_read_3F"] - 7.86) < 0.005 and abs(val["goods_gamma"]["corrected_3F"] - 15.04) < 0.005
                     and abs(val["goods_gamma"]["corrected_2F"] - 13.79) < 0.005
                     and max(abs(v) for v in val["pce_gap_minus_ledger"].values()) < 1e-9
                     and max(max(v.values()) for v in val["gamma_rebuilt_minus_factor_model"].values()) < 1e-9)
R["validation"] = val

# ---------------------------------------------------------------- 1. concentration of C
R["1_concentration"] = {c: dict(monthly=concentration(pm[c], ("2020-03", "2020-06")),
                                quarterly=concentration(pq[c], ("2020Q1", "2020Q2")),
                                quarterly_2020Q1_Q3=concentration(pq[c], ("2020Q1", "2020Q3"))["share_window"]) for c in CELLS}

# ---------------------------------------------------------------- 2. April term in each loading
R["2_april_term"] = {}
for c in CELLS:
    A, Aq = apr_term(pm[c]), apr_term(pq[c])
    R["2_april_term"][c] = dict(
        all_monthly=cross_section(pm[c], np.arange(len(meta))), table2A=cross_section(pm[c], np.array(ia)),
        table2A_rows=dict(name=ROWS2A, gamma=pm[c]["gam"][ia], april_term=A[ia], share=A[ia] / pm[c]["gam"][ia],
                          xtilde_apr=pm[c]["xt"][pm[c]["a"]][ia]),
        table2B_rows=dict(name=ROWS2B, gamma=pq[c]["gam"][ib], q2_term=Aq[ib], share=Aq[ib] / pq[c]["gam"][ib],
                          xtilde_q2=pq[c]["xt"][pq[c]["a"]][ib]),
        all_quarterly=cross_section(pq[c], np.arange(len(metaq))))

# ---------------------------------------------------------------- 3. what moves Gamma from as read to corrected
R["3_change_decomposition"] = {}
for tgt in ("corrected_3F", "corrected_2F"):
    out = {}
    for lab, pp, sel, names in (("table2A", pm, ia, ROWS2A), ("table2B", pq, ib, ROWS2B)):
        p0, p1 = pp["as_read_3F"], pp[tgt]
        A0, A1 = apr_term(p0)[sel], apr_term(p1)[sel]
        d_gam = p1["gam"][sel] - p0["gam"][sel]
        dA, dRest = A1 - A0, (p1["gam"][sel] - A1) - (p0["gam"][sel] - A0)
        x0 = p0["xt"][p0["a"]][sel]                                     # C_anchor = 1 in both cells
        fit_part = -(p1["fit_a"][sel] - p0["fit_a"][sel]) / p1["sc2"]
        data_part = (p1["S_a"][sel] - p0["S_a"][sel]) / p1["sc2"]
        norm_part = x0 * (1 / p1["sc2"] - 1 / p0["sc2"])
        out[lab] = dict(name=names, d_gamma=d_gam, d_april_term=dA, d_rest=dRest, april_term_from_fit_change=fit_part,
                        april_term_from_data_change=data_part, april_term_from_sum_C2_change=norm_part,
                        check_split_max_abs=float(np.abs(fit_part + data_part + norm_part - dA).max()),
                        fit_anchor_as_read=p0["fit_a"][sel], fit_anchor_target=p1["fit_a"][sel],
                        share_of_d_gamma_from_april_term=dA / d_gam, share_of_d_gamma_from_fit_change=fit_part / d_gam)
    out["F_anchor"] = dict(as_read=fm["as_read_3F"]["F"][pm["as_read_3F"]["a"] + np.flatnonzero(fm["as_read_3F"]["post"])[0]],
                           target=fm[tgt]["F"][pm[tgt]["a"] + np.flatnonzero(fm[tgt]["post"])[0]])
    out["sum_C2"] = dict(as_read=pm["as_read_3F"]["sc2"], target=pm[tgt]["sc2"])
    R["3_change_decomposition"][f"as_read_3F_to_{tgt}"] = out

# ---------------------------------------------------------------- 4 and 5. loadings without April 2020; sampling yardstick
R["4_robustness"], R["5_sampling_se"] = {}, {}
for c in CELLS:
    o = {}
    for vlab, v in (("drop_anchor", 0.0), ("quarter_weight_anchor", 0.25)):
        gm, wm = gam_weighted(pm[c], v)
        gq, wq = gam_weighted(pq[c], v)
        o[vlab] = dict(effective_anchor_weight_monthly=wm, effective_anchor_weight_quarterly=wq,
                       table2A=gm[ia], table2B=gq[ib],
                       corr_with_baseline=dict(all_monthly=corr(gm, pm[c]["gam"]), table2A=corr(gm[ia], pm[c]["gam"][ia]),
                                               all_quarterly=corr(gq, pq[c]["gam"]), table2B=corr(gq[ib], pq[c]["gam"][ib])),
                       shown={**{k: float(gm[i]) for k, i in im.items()}, **{k: float(gq[i]) for k, i in iq.items()}},
                       full_monthly=gm, full_quarterly=gq)
    o["baseline_shown"] = {**{k: float(pm[c]["gam"][i]) for k, i in im.items()}, **{k: float(pq[c]["gam"][i]) for k, i in iq.items()}}
    R["4_robustness"][c] = o
    se = {}
    for lab, p, sel in (("table2A", pm[c], ia), ("table2B", pq[c], ib)):
        e = p["xt"] - np.outer(p["C"], p["gam"])
        keep = np.arange(len(p["C"])) != p["a"]
        sig = e[keep].std(0, ddof=1)
        s = sig / np.sqrt(p["sc2"])
        gd = gam_weighted(p, 0.0)[0]
        se[lab] = dict(sigma_e=sig[sel], se_gamma=s[sel], gamma=p["gam"][sel], t_ratio=p["gam"][sel] / s[sel],
                       drop_anchor_shift_in_se=(gd[sel] - p["gam"][sel]) / s[sel])
    R["5_sampling_se"][c] = se
for lab, sel in (("table2A", ia), ("table2B", ib)):                      # dating change measured in sampling se
    for tgt in ("corrected_3F", "corrected_2F"):
        pp = pm if lab == "table2A" else pq
        R["5_sampling_se"][f"{lab}_dating_change_in_se_as_read_3F_to_{tgt}"] = \
            (pp[tgt]["gam"][sel] - pp["as_read_3F"]["gam"][sel]) / R["5_sampling_se"]["as_read_3F"][lab]["se_gamma"]

# ---------------------------------------------------------------- 6. counterfactual: April 2020 through Gamma and through the C part removed
apr_row = int(np.flatnonzero(CAL_M == MSET[2])[0])
fmc_orig = sw.f_minus_c


def fmc_weighted(v):
    def f(F, eta, cal, a, b, nl=4):
        X = sw.lagmatrix(eta, range(nl + 1)); s = sw.smpl(cal, a, b)
        w = np.ones(len(cal)); w[apr_row] = v; r = np.sqrt(w[s])
        fit = np.column_stack([X @ sw.ols(F[s, i] * r, X[s] * r[:, None]) for i in range(F.shape[1])])
        return F - fit, fit
    return f


cf = {}
for c, (d, k) in CELLS.items():
    eta, _ = sw.c_shock(fm[c], CAL_M)
    sp = sw.smpl(CAL_M, "2020-03", "2024-09")
    e2 = eta[sp] ** 2
    o = dict(baseline=float(cf_base[c]["pce_gap_2022m12_pct"]),
             eta_share_2020m4=float(e2[CAL_M[sp] == MSET[2]].sum() / e2.sum()),
             eta_share_2020m3_m6=float(e2[(CAL_M[sp] >= P("2020-03")) & (CAL_M[sp] <= P("2020-06"))].sum() / e2.sum()))
    for vlab, v in (("drop", 0.0), ("quarter", 0.25)):
        f2 = dict(fm[c]); f2["Gam"] = gam_weighted(pm[c], v)[0]
        o[f"gamma_{vlab}_april"] = float(sw.counterfactual(pan[d], f2, CAL_M)["pce_gap_2022m12_pct"])
        sw.f_minus_c = fmc_weighted(v)
        o[f"c_removal_{vlab}_april_row"] = float(sw.counterfactual(pan[d], fm[c], CAL_M)["pce_gap_2022m12_pct"])
        o[f"both_{vlab}_april"] = float(sw.counterfactual(pan[d], f2, CAL_M)["pce_gap_2022m12_pct"])
        sw.f_minus_c = fmc_orig
    cf[c] = o
R["6_counterfactual_pce_gap_2022m12"] = cf

R["spec"] = ("Monthly: 128 series, C over 2020m3-2024m9 normalized to 1 in 2020m4; quarterly (Table 2B): C over 2020Q1-2024Q3 normalized "
             "to 1 in 2020Q2. x~_it = x_it - F_t'lambda_i (OOS_Sample_Rslt.m:46). April term = x~_i,anchor / sum C^2 (C_anchor = 1). "
             "Robustness: OLS of x~_i on C with the anchor's observation weight 0 or 1/4, C fixed. se = sigma_e/sqrt(sum C^2), sigma_e "
             "the SD (ddof 1) of x~_it - C_t Gamma_i over the COVID sample without the anchor. Counterfactual (Figure 16): swlib."
             "counterfactual with Gamma replaced (C fixed), or with the 2020m4 row weighted in the regression of F on eta lags 0-4 "
             "(decompose_f_and_g.m, the C part removed before the VAR), or both.")
RES.parent.mkdir(parents=True, exist_ok=True)
json.dump(clean(R), open(RES, "w"), indent=1)
print(json.dumps(clean(dict(validation=val, conc={c: {k: R["1_concentration"][c]["monthly"][k] for k in ("share_anchor", "share_window", "n_effective")}
                                                  for c in CELLS}, cf=cf)), indent=1))
