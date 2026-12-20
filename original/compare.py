"""Match Stock and Watson's own MATLAB and Stata code (run as read and corrected, work/original) with the Python rebuild.

Run by original/run_original.sh:  python3.13 -I original/compare.py <package root>
after original/check_data.py (monthly data panel against the Python reader). Reads the MATLAB exports
(work/original/export/<cell>/*.mat), the run folders' out/*.csv, the Stata logs (work/original/stata/<cell>/var_*/), the Python
results (output/results/core.json, sw_figures.json) and output/ledger.json. Writes output/results/original_code_match.json.
Cells: as_read (published), corrected (3 factors), corrected_2F.
"""
import sys, json, re, math
from pathlib import Path
import numpy as np, scipy.io as sio, openpyxl

ROOT = Path(sys.argv[1]).resolve()
T = ROOT / "work/original"
RES = ROOT / "output/results"
PKG = ROOT / "data/ReplicationFiles James Stock"
RUN = {"as_read": T / "ReplicationFiles", "corrected": T / "ReplicationFiles_corrected", "corrected_2F": T / "ReplicationFiles_corrected_2F"}
PYC = {"as_read": "as_read_3F_theirs", "corrected": "corrected_3F_theirs", "corrected_2F": "corrected_2F_theirs"}   # core.json
PYF = {"as_read": "code_3F_theirs", "corrected": "fixed_3F_theirs", "corrected_2F": "fixed_2F_theirs"}            # sw_figures.json
THREE = {"as_read": "published (as_read, 3F, theirs)", "corrected": "primary corrected (corrected, 3F, theirs)",
         "corrected_2F": "second corrected (corrected, 2F, theirs)"}
CORE = json.load(open(RES / "core.json")); FIGS = json.load(open(RES / "sw_figures.json"))
LEDGER = json.load(open(ROOT / "output/ledger.json"))["entries"]
mi = lambda y, m: (y - 1959) * 12 + m - 1            # MATLAB monthly row (0-based), calendar 1959m1-2024m12
qi = lambda y, q: (y - 1959) * 4 + q - 1             # quarterly row, 1959Q1-2024Q4
F_ROWS, C_ROWS, CQ_ROWS = slice(mi(1970, 1), mi(2024, 9) + 1), slice(mi(2020, 3), mi(2024, 9) + 1), slice(qi(2020, 1), qi(2024, 3) + 1)


def load(cell, step):
    f = T / "export" / cell / f"{step}.mat"
    return sio.loadmat(f, simplify_cells=True) if f.exists() else None


def strs(x): return [str(s) for s in np.atleast_1d(x)]
def A(x): return np.asarray(x, float)
def gap(a, b):
    a, b = A(a), A(b)
    m = np.isfinite(a) & np.isfinite(b)
    if a.shape != b.shape or not np.array_equal(np.isfinite(a), np.isfinite(b)):
        return dict(max_abs=None, n=int(m.sum()), note=f"shape or NaN pattern differs {a.shape} vs {b.shape}")
    return dict(max_abs=float(np.abs(a[m] - b[m]).max()) if m.any() else 0.0, n=int(m.sum()))
def r_away(x, d):                                       # round half away from zero (the comment's rounding rule)
    q = 10 ** d; return math.copysign(math.floor(abs(x) * q + 0.5) / q, x)
def first_at_or_below(path, lev=5.0):                   # code/core.py
    i = next((i for i, v in enumerate(path) if v <= lev), None)
    if i is None: return None, None
    return i, (i - 1 + (path[i - 1] - lev) / (path[i - 1] - path[i]) if i > 0 else float(i))


# ============================================================= 1. MATLAB objects, in the Python results' layout (mirror)
ML, mirror = {}, {"A5_model_m": {"values": {"cells": {}, "table2A_three_cells": {}, "correlations_across_datings": {"3F_theirs": {}}}},
                  "A10_table2B": {"values": {"cells": {}, "three_cells": {}}}, "A13_fig16": {"values": {"cells": {}, "three_cells": {}}},
                  "A14_fig14": {"values": {"shock_SD_Sigma_over_T_minus_k": {}, "irf_by_cell": {}}},
                  "A15_andrews": {"values": {"cells": {}, "three_cells": {}}},
                  "A16_table3_fig15": {"values": {"table3": [], "fig15": {"A": {}, "B": {}, "C": {}}}},
                  "A4_nfac": {"values": {}}, "A6_fig6": {"values": {"p319_claims_by_cell": {}, "lines": {}}}}
v5 = CORE["A5_model_m"]["values"]; v10 = CORE["A10_table2B"]["values"]
for cell in RUN:
    m, q, cf, f14, an = (load(cell, s) for s in ("monthly", "quarterly", "counterfactual", "fig14", "andrews"))
    desc = strs(m["Sdesc"]); names = strs(m["Sname"]); assert desc == v5["series_desc"] and names == v5["series_names"]
    F, C, Lam, Gam = A(m["f_est_fs"]).reshape(792, -1), A(m["g_est_fs"]).ravel(), A(m["lambda_estimates"]).reshape(128, -1), A(m["gamma_estimates"]).ravel()
    S, sd = A(m["Data"]["Std"]), A(m["Data"]["Sdev"]).ravel()
    ig, isv = desc.index("PCE: Q Goods"), desc.index("PCE: Q Services")
    t2a = [Gam[names.index(r)] for r in v5["table2A_rows"]]
    o = ML[cell] = dict(F=F[F_ROWS], C=C[C_ROWS], Lambda=Lam, Gamma=Gam, table2A=t2a, r2_covid_F=float(m["r2_f"]), r2_covid_FC=float(m["r2_fg"]),
                        spread_weight=float(-(Gam[isv] / Gam[ig]) * (sd[ig] / sd[isv])))
    mirror["A5_model_m"]["values"]["cells"][PYC[cell]] = {k: o[k] for k in ("F", "C", "Lambda", "Gamma", "table2A", "r2_covid_F", "r2_covid_FC", "spread_weight")}
    mirror["A5_model_m"]["values"]["table2A_three_cells"][THREE[cell]] = t2a
    # Figure 6 and the p. 319 claims (OOS_Sample_Rslt.m:57-99)
    post = np.zeros(792, bool); post[C_ROWS] = True
    rf = S - F @ Lam.T; rfg = rf - np.outer(C, Gam)
    mg = A(m["r2_fg_by_date"]) - A(m["r2_f_by_date"]); w5 = slice(0, 5)
    tss5 = (S[mi(2020, 3):mi(2020, 7) + 1] ** 2).sum()
    o["fig6"] = dict(F=A(m["r2_f_by_date"]), F_and_C=A(m["r2_fg_by_date"]), marginal_C=mg)
    mirror["A6_fig6"]["values"]["p319_claims_by_cell"][PYF[cell]] = dict(
        marginal_Mar_Jul_2020={f"2020-0{k + 3}": float(mg[k]) for k in range(5)},
        months_Mar_Jul_2020_above_0p60=int((mg[w5] > 0.60).sum()), max_marginal_from_2022m1=float(mg[22:].max()),
        mean_marginal_2023=float(mg[34:46].mean()), r2_F_overall=float(m["r2_f"]), r2_FC_overall=float(m["r2_fg"]),
        pooled_marginal_Mar_Jul_2020=float(((rf[mi(2020, 3):mi(2020, 7) + 1] ** 2).sum() - (rfg[mi(2020, 3):mi(2020, 7) + 1] ** 2).sum()) / tss5))
    # Table 2B (Factor_Model_quarterly.m; C = 1 in 2020Q2, OOS_Sample_Rslt.m:110-116)
    qd, Gq, Cq = strs(q["Sdesc"]), A(q["gamma_estimates"]).ravel(), A(q["g_est_fs"]).ravel()
    t2b = [Gq[qd.index(r)] for r in v10["rows"]]; c1 = Cq[qi(2020, 1)]
    o.update(Gamma_q=Gq, C_q=Cq[CQ_ROWS], table2B_2020Q2=t2b, table2B_2020Q1=[g * c1 for g in t2b], C_2020Q1=float(c1))
    mirror["A10_table2B"]["values"]["cells"][PYC[cell]] = dict(table2B_2020Q2=t2b, table2B_2020Q1=o["table2B_2020Q1"], C=o["C_q"],
                                                                Gamma=Gq, C_2020Q1_when_2020Q2_is_1=float(c1))
    mirror["A10_table2B"]["values"]["three_cells"][THREE[cell]] = dict(q2=t2b, q1=o["table2B_2020Q1"])
    # Figure 16 and the counterfactual (VAR_Ftilde_CounterFactual.m:141-158 lines; gaps as in code/core.py)
    L = cf["lines"]; dat, cfl = A(L["data"]), A(L["cf"])
    paths = {k: dict(data=dat[:, j], cf=cfl[:, j]) for j, k in enumerate(("pce", "goods", "services", "ur"))}
    pg = 100 * (paths["pce"]["data"] - paths["pce"]["cf"]); ur, urc = paths["ur"]["data"], paths["ur"]["cf"]
    ia, fa = first_at_or_below(list(ur)); ic, fc = first_at_or_below(list(urc))
    dts = [f"{2021 + k // 12}-{k % 12 + 1:02d}" for k in range(24)]
    c13 = dict(paths=paths, pce_gap_pct=pg, goods_gap_pct=100 * (paths["goods"]["data"] - paths["goods"]["cf"]),
               services_gap_pct=100 * (paths["services"]["data"] - paths["services"]["cf"]), pce_gap_2021m12=float(pg[11]), pce_gap_2022m12=float(pg[23]),
               ur_decline_rate_data=float(-(12 / 9) * np.log(ur[11] / ur[2])), ur_decline_rate_cf=float(-(12 / 9) * np.log(urc[11] / urc[2])),
               ur_first_month_at_or_below_5=dict(data=dts[ia], cf=dts[ic]), months_sooner_to_5pct=ic - ia, months_sooner_to_5pct_interpolated=fc - fa,
               ur_gap_points=urc - ur, ur_gap_points_2021m12=float(urc[11] - ur[11]), ur_gap_points_2022m12=float(urc[23] - ur[23]),
               bvec=A(cf["b_vec"]).ravel())
    o["cf"] = c13
    mirror["A13_fig16"]["values"]["cells"][PYC[cell]] = c13
    mirror["A13_fig16"]["values"]["three_cells"][THREE[cell]] = {k: c13[k] for k in CORE["A13_fig16"]["values"]["three_cells"][THREE["as_read"]]}
    # Figure 14 (F1F2_VAR_Split_Sample.m): shock SDs diag(G), Sigma/(T-k); responses irf*scl
    sds, irfs = {}, {}
    for smp, g, ir in (("1985m1-2020m2", "G_1985m1_2020m2", "irf_1985m1_2020m2"), ("2020m3-2024m9", "G_2020m3_2024m9", "irf_2020m3_2024m9"),
                       ("2021m7-2024m9", "G_2021m7_2024m9", "irf_2021m7_2024m9")):
        G = A(f14[g]); I = A(f14[ir]); scl = A(f14["scl"]).ravel()
        sds[smp] = dict(shock1=float(G[0, 0]), shock2=float(G[1, 1]))
        irfs[smp] = {f"F{i + 1}_to_shock{j + 1}": I[i, j, :] * scl[j] for i in range(2) for j in range(2)}
    o["sd14"], o["irf14"], o["G14"] = sds, irfs, {k: A(f14[k]) for k in ("G_1985m1_2020m2", "G_2020m3_2024m9", "G_2021m7_2024m9")}
    mirror["A14_fig14"]["values"]["shock_SD_Sigma_over_T_minus_k"][PYF[cell]] = sds
    mirror["A14_fig14"]["values"]["irf_by_cell"][PYF[cell]] = irfs
    # Andrews (lambda_eos_andrews_test.m; prctile)
    p = A(an["pvalue_mat"]).ravel(); assert strs(an["Sdesc"]) == desc
    c15 = dict(p=p, rej05=int((p < 0.05).sum()), rej10=int((p < 0.10).sum()), pct_5_25_50_75_95=A(an["pct_pvalue"]).ravel())
    o["andrews"] = c15
    mirror["A15_andrews"]["values"]["cells"][PYC[cell]] = c15
    mirror["A15_andrews"]["values"]["three_cells"][THREE[cell]] = {k: c15[k] for k in ("rej05", "rej10", "pct_5_25_50_75_95")}
# correlations across datings, 3 factors and 2F against published
a, c = ML["as_read"], ML["corrected"]
corr = lambda x, y: float(np.corrcoef(x, y)[0, 1])
pre = slice(0, mi(2020, 2) - mi(1970, 1) + 1); po = slice(mi(2020, 3) - mi(1970, 1), None)
mirror["A5_model_m"]["values"]["correlations_across_datings"]["3F_theirs"] = dict(
    C=corr(a["C"], c["C"]), F_pre=[corr(a["F"][pre, k], c["F"][pre, k]) for k in range(3)], F_post=[corr(a["F"][po, k], c["F"][po, k]) for k in range(3)])
mirror["A5_model_m"]["values"]["correlations_across_datings"]["C_published_vs_corrected_2F"] = corr(a["C"], ML["corrected_2F"]["C"])
for cell in ("as_read", "corrected"):
    dm = load(cell, "data")["Data_Set_m"]; mm = load(cell, "monthly")
    cat, ic = strs(dm["Category"]), A(dm["Code_Mat"])[:, 2]
    ip19 = [j for j in range(128) if cat[j] == "Industrial Production" and ic[j] == 1]
    S_, F3 = A(mm["Data"]["Std"]), A(mm["f_est_fs"])[:, 2]
    rows = np.zeros(792, bool); rows[mi(1970, 1):mi(2020, 2) + 1] = True
    X_ = np.column_stack([np.ones(792), S_[:, ip19]]); mk = rows & ~np.isnan(X_).any(1) & ~np.isnan(F3)
    e_ = F3[mk] - X_[mk] @ np.linalg.lstsq(X_[mk], F3[mk], rcond=None)[0]
    mirror["A5_model_m"]["values"]["cells"][PYC[cell]]["F3_on_19_shifted"] = dict(r2=float(1 - (e_ ** 2).sum() / ((F3[mk] - F3[mk].mean()) ** 2).sum()), n=int(mk.sum()))
mirror["A13_fig16"]["values"]["plot_lines"] = {f"{k}_{d}": {f"compare_as_read_vs_{lab}": dict(max_abs_gap=float(np.abs(ML["as_read"]["cf"]["paths"][k][d] - ML[c2]["cf"]["paths"][k][d]).max()))
                                                           for lab, c2 in (("corrected_3F", "corrected"), ("corrected_2F", "corrected_2F"))}
                                               for k in ("pce", "goods", "services", "ur") for d in ("data", "cf")}
mirror["A10_table2B"]["values"]["corr_C_quarterly_across_datings"] = {"3F_theirs": corr(a["C_q"], c["C_q"])}
# Table 3 and Figure 15 (Trend_Change_AndScatter.m), number of factors (factor_estimation_ls via est_nfac_bn.m)
for cell in ("as_read", "corrected"):
    tr = load(cell, "trend"); qd = strs(tr["Sdesc"]); Av, Pt = A(tr["Avg_growth_mat"]), A(tr["pt_growth_mat"])
    ML[cell]["table3"] = {r["series"]: [*Av[qd.index(r["series"])], *Pt[qd.index(r["series"])]] for r in CORE["A16_table3_fig15"]["values"]["table3"]}
    for pan, key in (("A", "a_pce"), ("B", "a_ces"), ("C", "a_ip")):
        pts = A(tr[key]); s_, i_ = np.polyfit(pts[:, 0], pts[:, 1], 1)
        mirror["A16_table3_fig15"]["values"]["fig15"][pan][cell] = dict(slope=float(s_), intercept=float(i_), corr=corr(pts[:, 0], pts[:, 1]), n=len(pts),
                                                                        x_2019Q4=pts[:, 0], y_2024Q3=pts[:, 1])
    nf = load(cell, "nfac"); tr2, bn = A(nf["trace_r2"]).ravel(), A(nf["nfac_out"]["st"]["bn"]).ravel()
    ML[cell]["nfac"] = dict(trace_r2=tr2, bai_ng=bn, argmin=int(np.argmin(bn)) + 1)
    mirror["A4_nfac"]["values"][cell] = {"als_tol_1e-8": dict(rows=[dict(k=k + 1, trace_r2=tr2[k], bai_ng=bn[k]) for k in range(10)], argmin=int(np.argmin(bn)) + 1)}
mirror["A16_table3_fig15"]["values"]["table3"] = [dict(series=r["series"], as_read=ML["as_read"]["table3"][r["series"]], corrected=ML["corrected"]["table3"][r["series"]])
                                                  for r in CORE["A16_table3_fig15"]["values"]["table3"]]

# ============================================================= 2. as read: does their code reproduce the published numbers?
def csv_gamma(path):
    rows = {}
    for line in open(path):
        p = line.rstrip("\n").split(",")
        if len(p) == 4 and p[0] != "Series Description":
            rows[p[0]] = float(p[1])
    return rows
gm, gq = csv_gamma(RUN["as_read"] / "Matlab/out/Gamma_Rslts_Monthly.csv"), csv_gamma(RUN["as_read"] / "Matlab/out/Gamma_Rslts_Quarterly.csv")
d2a = dict(zip(v5["series_names"], v5["series_desc"]))
t2a_ok = [r_away(gm[d2a[r]], 1) == p for r, p in zip(v5["table2A_rows"], v5["table2A_printed"])]
t2b_ok = [r_away(gq[r], 1) == p for r, p in zip(v10["rows"], v10["printed"])]
t3 = {}
for line in open(RUN["as_read"] / "Matlab/out/Table_3_Trend_Change_95.csv"):
    p = [x.strip() for x in line.split(",")]; t3[p[0]] = [float(p[1]), float(p[2]), float(p[4]), float(p[5])]
t3_ok = [t3[r["series"]] == r["printed"] for r in CORE["A16_table3_fig15"]["values"]["table3"]]
wb = openpyxl.load_workbook(PKG / "STATA/data/Factors_Monthly.xlsx", read_only=True, data_only=True)
xl = np.array([[float(v) if isinstance(v, (int, float)) else np.nan for v in r[2:6]] for r in list(wb[wb.sheetnames[0]].iter_rows(values_only=True))[1:]], float)
fc = np.loadtxt(RUN["as_read"] / "Matlab/out/Factors_Monthly.csv", delimiter=",", skiprows=1)[:, 2:6]
mfull = np.column_stack([ML["as_read"]["F"], np.r_[np.zeros(po.start), ML["as_read"]["C"]]])
sd_csv = [l.strip().split(",") for l in open(RUN["as_read"] / "Matlab/out/F1F2_VAR_Table.csv")]
pr14 = FIGS["A14_fig14"]["values"]["printed_SD"]
sd_ok = [float(sd_csv[1][1 + k]) == pr14["shock1"][k] for k in range(3)] + [float(sd_csv[2][1 + k]) == pr14["shock2"][k] for k in range(3)]
an_pr = CORE["A15_andrews"]["values"]["printed"]; an_a = ML["as_read"]["andrews"]
pdf_lines = FIGS["A14_fig14"]["values"]["lines"]
irf_pdf_gap = max(float(np.abs(A(ML["as_read"]["irf14"][k.rsplit("_", 1)[1]][k.rsplit("_", 1)[0]]) - A(v["pdf"])).max()) for k, v in pdf_lines.items())
p16 = CORE["A13_fig16"]["values"]
as_read = dict(
    table2A=dict(n=22, round_to_print=int(sum(t2a_ok)), rule="CSV two decimals (Factor_Rslts_to_Spreadsheet.m:97) then one decimal, half away from zero"),
    table2B=dict(n=5, round_to_print=int(sum(t2b_ok))),
    stimulus_pce_gap_2022m12=dict(value=ML["as_read"]["cf"]["pce_gap_2022m12"], printed=5.3, rounds_to_print=r_away(ML["as_read"]["cf"]["pce_gap_2022m12"], 1) == 5.3,
                                  pdf_path_value=p16["published_pce_gap_2022m12_from_pdf"]),
    ur_decline=dict(cf=ML["as_read"]["cf"]["ur_decline_rate_cf"], data=ML["as_read"]["cf"]["ur_decline_rate_data"], printed=[0.37, 0.53],
                    months_sooner=ML["as_read"]["cf"]["months_sooner_to_5pct"]),
    table3=dict(rows=len(t3_ok), rows_equal_to_print=int(sum(t3_ok)), source="out/Table_3_Trend_Change_95.csv, two decimals"),
    saved_factors_xlsx=dict(months=int(len(xl)), max_abs_full_precision=float(np.nanmax(np.abs(mfull - xl))),
                            max_abs_their_csv=float(np.nanmax(np.abs(fc - xl))), tol=5e-6),
    andrews=dict(rej05=an_a["rej05"], rej10=an_a["rej10"], printed=[an_pr["rej05"], an_pr["rej10"]],
                 pct=list(an_a["pct_5_25_50_75_95"]), pct_printed=an_pr["pct"],
                 pct_round_to_print=[f"{x:.2f}" == s for x, s in zip(an_a["pct_5_25_50_75_95"], an_pr["pct"])],
                 rejected05=[[desc_, float(p_)] for desc_, p_ in zip(v5["series_desc"], an_a["p"]) if p_ < 0.05]),
    fig14_shock_sd=dict(their_csv=[[float(x) for x in sd_csv[1][1:]], [float(x) for x in sd_csv[2][1:]]], printed=[pr14["shock1"], pr14["shock2"]],
                        equal_to_print=int(sum(sd_ok)), n=6),
    fig14_irf_vs_pdf_paths_max_abs=irf_pdf_gap,
    nfac=dict(trace_r2_k1=float(ML["as_read"]["nfac"]["trace_r2"][0]), trace_r2_k3=float(ML["as_read"]["nfac"]["trace_r2"][2]), printed=[0.13, 0.25],
              bai_ng_argmin=ML["as_read"]["nfac"]["argmin"]))

# ============================================================= 3. match with the Python results, object by object
def pyget(tree, path):
    for k in path:
        tree = tree[int(k)] if isinstance(tree, (list, np.ndarray)) else tree[k]
    return tree
match = {}
def add(obj, cell, mat, py):
    match.setdefault(obj, {})[cell] = gap(mat, py)
for cell in RUN:
    o, pc, pf = ML[cell], v5["cells"][PYC[cell]], PYF[cell]
    add("factors F (1970m1-2024m9)", cell, o["F"], pc["F"]); add("COVID factor C (2020m3-2024m9)", cell, o["C"], pc["C"])
    add("loadings Lambda (128 series)", cell, o["Lambda"], pc["Lambda"]); add("loadings Gamma (128 series)", cell, o["Gamma"], pc["Gamma"])
    add("Table 2A (22)", cell, o["table2A"], pc["table2A"])
    add("R2 of F and of F+C, COVID period", cell, [o["r2_covid_F"], o["r2_covid_FC"]], [pc["r2_covid_F"], pc["r2_covid_FC"]])
    add("spread weight (Gamma ratio)", cell, [o["spread_weight"]], [pc["spread_weight"]])
    py6 = FIGS["A6_fig6"]["values"]["lines"]; lab = {"as_read": "as_read", "corrected": "corrected_3F", "corrected_2F": "corrected_2F"}[cell]
    add("Fig 6 R2 by date (F, F+C, marginal)", cell, np.r_[o["fig6"]["F"], o["fig6"]["F_and_C"], o["fig6"]["marginal_C"]],
        np.r_[A(py6["F"][lab]), A(py6["F_and_C"][lab]), A(py6["marginal_C"][lab])])
    p10 = v10["cells"][PYC[cell]]
    add("Table 2B (5, both normalizations)", cell, o["table2B_2020Q2"] + o["table2B_2020Q1"], p10["table2B_2020Q2"] + p10["table2B_2020Q1"])
    add("quarterly C and Gamma (151)", cell, np.r_[o["C_q"], o["Gamma_q"]], np.r_[A(p10["C"]), A(p10["Gamma"])])
    p13 = CORE["A13_fig16"]["values"]["cells"][PYC[cell]]
    add("Fig 16 paths (4 series x data, cf x 24 months)", cell, np.r_[[o["cf"]["paths"][k][d] for k in ("pce", "goods", "services", "ur") for d in ("data", "cf")]],
        np.r_[[p13["paths"][k][d] for k in ("pce", "goods", "services", "ur") for d in ("data", "cf")]])
    add("PCE gap 2021m12 and 2022m12 (percent)", cell, [o["cf"]["pce_gap_2021m12"], o["cf"]["pce_gap_2022m12"]], [p13["pce_gap_2021m12"], p13["pce_gap_2022m12"]])
    add("unemployment counterfactual (decline rates, gaps 2021m12, 2022m12, months sooner)", cell,
        [o["cf"][k] for k in ("ur_decline_rate_data", "ur_decline_rate_cf", "ur_gap_points_2021m12", "ur_gap_points_2022m12", "months_sooner_to_5pct", "months_sooner_to_5pct_interpolated")],
        [p13[k] for k in ("ur_decline_rate_data", "ur_decline_rate_cf", "ur_gap_points_2021m12", "ur_gap_points_2022m12", "months_sooner_to_5pct", "months_sooner_to_5pct_interpolated")])
    add("b_vec (Sigma ratio on the PCE-factor residual)", cell, o["cf"]["bvec"], p13["bvec"])
    p14 = FIGS["A14_fig14"]["values"]
    add("Fig 14 shock SDs (6)", cell, [o["sd14"][s][k] for s in o["sd14"] for k in ("shock1", "shock2")],
        [p14["shock_SD_Sigma_over_T_minus_k"][pf][s][k] for s in o["sd14"] for k in ("shock1", "shock2")])
    add("Fig 14 responses (12 lines x 7 horizons)", cell, np.r_[[o["irf14"][s][k] for s in o["irf14"] for k in o["irf14"][s]]],
        np.r_[[p14["irf_by_cell"][pf][s][k] for s in o["irf14"] for k in o["irf14"][s]]])
    p15 = CORE["A15_andrews"]["values"]["cells"][PYC[cell]]
    add("Andrews p-values (128)", cell, o["andrews"]["p"], p15["p"])
    add("Andrews counts (5%, 10%) and percentiles", cell, [o["andrews"]["rej05"], o["andrews"]["rej10"], *o["andrews"]["pct_5_25_50_75_95"]],
        [p15["rej05"], p15["rej10"], *p15["pct_5_25_50_75_95"]])
for cell in ("as_read", "corrected"):
    add("Table 3 (23 rows x 4)", cell, [ML[cell]["table3"][r["series"]] for r in CORE["A16_table3_fig15"]["values"]["table3"]],
        [r[cell] for r in CORE["A16_table3_fig15"]["values"]["table3"]])
    f15 = CORE["A16_table3_fig15"]["values"]["fig15"]; mf = mirror["A16_table3_fig15"]["values"]["fig15"]
    add("Fig 15 slopes and correlations (A, B, C)", cell, [mf[p][cell][k] for p in "ABC" for k in ("slope", "corr")],
        [f15[p][cell][k] for p in "ABC" for k in ("slope", "corr")] if all(cell in f15[p] for p in "ABC") else [np.nan] * 6)
    add("Fig 15C points (19 IP series)", cell, np.c_[mf["C"][cell]["x_2019Q4"], mf["C"][cell]["y_2024Q3"]], np.c_[f15["C"][cell]["x_2019Q4"], f15["C"][cell]["y_2024Q3"]])
    pn = CORE["A4_nfac"]["values"][cell]["als_tol_1e-8"]["rows"]
    add("trace R2, k = 1..10", cell, ML[cell]["nfac"]["trace_r2"], [r["trace_r2"] for r in pn])
    add("Bai-Ng ICp, k = 1..10", cell, ML[cell]["nfac"]["bai_ng"], [r["bai_ng"] for r in pn])
    add("Bai-Ng argmin", cell, [ML[cell]["nfac"]["argmin"]], [CORE["A4_nfac"]["values"][cell]["als_tol_1e-8"]["argmin"]])
match["corr(C as read, C corrected)"] = {"3F": gap([mirror["A5_model_m"]["values"]["correlations_across_datings"]["3F_theirs"]["C"]], [v5["correlations_across_datings"]["3F_theirs"]["C"]])}

# ============================================================= 4. against the ledger (every printed number whose source is one of these objects)
led, missing = [], {}
SRC = {"core.json": CORE, "sw_figures.json": FIGS}
for e in LEDGER:
    s = e.get("source") or {}; f = str(s.get("file") or "").split("/")[-1]; path = s.get("path")
    if f == "original_code_match.json" and isinstance(path, list) and path[:2] == ["matlab_values", "nfac"] and len(path) == 5:
        f, path = "core.json", ["A4_nfac", "values", path[2], "als_tol_1e-8", "rows", path[4], path[3]]   # the rebuild's value of a number the ledger takes from this run
    if f not in SRC or not isinstance(path, list):
        continue
    k = "/".join(map(str, path))
    try:
        mv = pyget(mirror, path)
    except (KeyError, IndexError, TypeError):
        missing[path[0]] = missing.get(path[0], 0) + 1; continue
    lv = pyget(SRC[f], path)                                      # the rebuild's own value at the ledger's path
    if isinstance(mv, np.generic): mv = mv.item()
    if isinstance(mv, (np.ndarray, list, dict)) or isinstance(lv, (list, dict)) or lv is None:
        missing[path[0]] = missing.get(path[0], 0) + 1; continue
    if isinstance(mv, str) or isinstance(lv, str):
        led.append(dict(id=e["id"], ledger=lv, matlab=mv, abs_diff=0.0 if mv == lv else None, display=e.get("display"))); continue
    led.append(dict(id=e["id"], key=k, ledger=float(lv), matlab=float(mv), abs_diff=abs(float(mv) - float(lv)), display=e.get("display"),
                    display_holds=all(r_away(float(mv), len(d.split(".")[1]) if "." in d else 0) == r_away(float(lv), len(d.split(".")[1]) if "." in d else 0)
                                      for d in (e.get("display") or []) if re.fullmatch(r"-?\d+(\.\d+)?", d))))
num = [x for x in led if x["abs_diff"] is not None]
nf_ids = [x for x in num if x["id"].startswith("nf.")]
rest = [x for x in num if not x["id"].startswith("nf.")]
ledger = dict(n_compared=len(led), n_numeric=len(num), max_abs_diff_excluding_nfac=max(x["abs_diff"] for x in rest),
              worst_excluding_nfac=max(rest, key=lambda x: x["abs_diff"]), nfac_max_abs_diff=max(x["abs_diff"] for x in nf_ids) if nf_ids else None,
              displays_that_change=[x for x in num if x.get("display_holds") is False], not_covered_by_matlab_by_package=missing, entries=led)

# ============================================================= 5. Stata (VAR_F1F2_Stability.do, VAR_F1F2_Stability_2.do), run in their own folders
def stata_tab(path):
    """oirf point, lower, upper from 'irf table oirf' (out[h, i, j, 0..2]: response of variable i to impulse j)."""
    out, j, h = np.full((7, 2, 2, 3), np.nan), -1, 0
    for line in open(path):
        if re.match(r"\. irf table oirf, impulse\(", line):
            j += 1; h = 0; continue
        mm = re.match(r"\s+(\d+)\s+\|\s+(.*)$", line)
        if mm and 0 <= j < 2 and h < 7 and int(mm[1]) == h:
            v = [float(x) for x in mm[2].split()]; out[h, 0, j], out[h, 1, j] = v[0:3], v[3:6]; h += 1
    return out
stata = {}
for cell in ("as_read", "corrected"):
    st = {}
    for smp, sub, log, T_, Gk in (("1985m1-2020m2", "var_1985", "VAR_F1F2.log", 422, "G_1985m1_2020m2"), ("2021m7-2024m9", "var_2021", "VAR_F1F2_2.log", 39, "G_2021m7_2024m9")):
        tab = stata_tab(T / "stata" / cell / sub / log)
        # one-SD (Sigma/T) responses of the same VAR, from MATLAB's and Python's unit-impact responses: resp*diag(G)/scl*sqrt((T-k)/T)
        cfac = np.sqrt((T_ - 4) / T_)
        def oirf_from(resp, G, scl):
            return np.array([[[resp[f"F{i + 1}_to_shock{j + 1}"][h] * G[j] / scl[j] * cfac for j in range(2)] for i in range(2)] for h in range(7)])
        Gm = np.diag(ML[cell]["G14"][Gk]); sclm = np.diag(ML[cell]["G14"]["G_1985m1_2020m2"])
        Gp = [FIGS["A14_fig14"]["values"]["shock_SD_Sigma_over_T_minus_k"][PYF[cell]][smp][k] for k in ("shock1", "shock2")]
        sclp = [FIGS["A14_fig14"]["values"]["shock_SD_Sigma_over_T_minus_k"][PYF[cell]]["1985m1-2020m2"][k] for k in ("shock1", "shock2")]
        om = oirf_from(ML[cell]["irf14"][smp], Gm, sclm); op = oirf_from(FIGS["A14_fig14"]["values"]["irf_by_cell"][PYF[cell]][smp], Gp, sclp)
        e = dict(oirf_point=tab[..., 0], lower=tab[..., 1], upper=tab[..., 2],
                 point_vs_matlab_max_abs=float(np.abs(tab[..., 0] - om).max()), point_vs_python_max_abs=float(np.abs(tab[..., 0] - op).max()))
        if cell == "as_read":
            pub = stata_tab(PKG / "STATA" / log)
            e["vs_shipped_log_max_abs"] = float(np.abs(tab - pub).max())
        st[smp] = e
    stata[cell] = st
stata["inputs"] = ("Factors_Monthly.csv (MATLAB, %8.5f) and CShocks_FxCShocks.csv (MATLAB, %f) from the same run folder; "
                   "no Stata file reads the G.17 workbooks")

# ============================================================= 6. write
def clean(x):
    if isinstance(x, dict): return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [clean(v) for v in x]
    if isinstance(x, np.ndarray): return clean(x.tolist())
    if isinstance(x, (np.floating, float)): return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)): return int(x)
    if isinstance(x, (np.bool_,)): return bool(x)
    return x
worst = {o: max((v["max_abs"] for v in d.values() if v.get("max_abs") is not None), default=None) for o, d in match.items()}
out = dict(
    _meta=dict(driver="original/compare.py", matlab="R2026a Update 3", stata="StataNow 19.5 SE",
               run_folders={k: str(v.relative_to(ROOT)) for k, v in RUN.items()},
               cells=dict(as_read="their code with paths only (published cell)", corrected="First_Obs = [1919 1] in IP_Markets_Data.m:11 and IP_Industries_Data.m:11",
                          corrected_2F="corrected plus n_fac = 2 at line 10 of the five model scripts; lambda_eos_andrews_test.m:54 regressors 1:3 -> 1:n_fac"),
               python=dict(core="output/results/core.json", figs="output/results/sw_figures.json", ledger="output/ledger.json"),
               scan=(T / "scan.txt").read_text() if (T / "scan.txt").exists() else None,
               helpers=dict(msw2021_utilities=["calendar_make", "smpl", "smpl_HO", "transx", "adjout", "bw_trend", "pctile", "packr", "lag", "fixed_to_aa", "varest",
                                               "figure_to_png", "rgb"], msw2021_matlab=["factor_estimation_ls"], sw2016_handbook=["mtoq"],
                            new_minimal=["xlsColNum2Str", "rows", "cols", "var_to_svar", "var_irf"], not_needed=["NBER_Peak_Trough_Dates (Peak_Plots.m, Fig 2, not run)"]),
               edits=["paths: /Users/mwatson/Dropbox/BPEA_2025/ReplicationFiles_Final/ -> run folder in CreateDataSet_Raw.m:15, Covid_Death_Data_Monthly.m:1, 6, "
                      "Data_Appendix_1.m:15, 16, VAR_F1F2_Stability.do:11, VAR_F1F2_Stability_2.do:11", "created Matlab/mat, Matlab/out, Matlab/fig",
                      "corrected: First_Obs = [1919 1] at IP_Markets_Data.m:11 and IP_Industries_Data.m:11",
                      "corrected_2F: n_fac = 2 at line 10 of Factor_Model_monthly.m, Factor_Model_quarterly.m, VAR_Ftilde_CounterFactual.m, F1F2_VAR_Split_Sample.m, "
                      "lambda_eos_andrews_test.m; lambda_eos_andrews_test.m:54 f_eta_resid(:,1:3) -> f_eta_resid(:,1:n_fac)",
                      "Stata: each VAR do-file run in its own empty folder (both create irf1 in irf1.irf; a second run in one folder stops at r(498))"]),
    monthly_data_panel_vs_python_reader=json.load(open(T / "py_work/data_check.json")) if (T / "py_work/data_check.json").exists() else None,
    as_read_reproduction=as_read, match_max_abs_by_object=worst, match=match, ledger=ledger, stata=stata,
    matlab_values=dict(mirror=mirror, nfac={c: ML[c]["nfac"] for c in ("as_read", "corrected")}))
json.dump(clean(out), open(RES / "original_code_match.json", "w"), indent=1)
for o, w in worst.items():
    print(f"{w if w is None else f'{w:9.2e}'}  {o}")
print("as read:", json.dumps(clean({k: v for k, v in as_read.items() if k != 'andrews'}))[:1500])
print("ledger: n", ledger["n_compared"], "max excl nfac", ledger["max_abs_diff_excluding_nfac"], ledger["worst_excluding_nfac"]["id"], "nfac max", ledger["nfac_max_abs_diff"],
      "display changes", len(ledger["displays_that_change"]), "missing", missing)
print("stata:", {c: {s: {k: v for k, v in e.items() if not isinstance(v, np.ndarray)} for s, e in d.items()} for c, d in stata.items() if c != "inputs"})
