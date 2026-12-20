"""The ledger numbers that are counts, settings, dates or simple functions of the results files, and the few that need a
small computation of their own. Each entry is keyed by its ledger id and holds a value, the strings the comment prints
(for dates and labels), or a pass statement, with a short note on how it is obtained.

Run from the package root:  python3.13 -I code/facts.py   ->  output/results/facts.json
Reads output/results/{dating_check,core,sw_figures,mechanism,april2020}.json, Stock and Watson's package (workbooks as data, reader
scripts as text), output/results/original_code_match.json (the run of their own MATLAB code, shipped with the package and rewritten by
original/run_original.sh; six entries) and, when present, the Maroz-Stock-Watson (2021) package in data/msw2021/ (two facts about
its readers).
"""
import sys, json, re, warnings, importlib.util
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "code"))
warnings.filterwarnings("ignore", message="Workbook contains no default style")
import numpy as np, pandas as pd
import swlib as sw

RES = ROOT / "output/results"
DC, CORE, FIG, MECH, APR = (json.loads((RES / f"{k}.json").read_text()) for k in ("dating_check", "core", "sw_figures", "mechanism", "april2020"))
IP = sw.DATA / "IndustrialProduction"
MSW = ROOT / "data/msw2021/ReplicationFiles/data/FRED/IndustrialProduction"
F = {}


def put(i, how, value=None, display=None, statement=None):
    e = dict(how=how)
    if value is not None: e["value"] = value.item() if isinstance(value, np.generic) else value
    if display is not None: e["display"] = list(display)
    if statement is not None: e["statement"] = statement
    F[i] = e


def r(x, nd):
    """Rounded half up from the shortest decimal representation (the comment's rule)."""
    return str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


def sci(x):
    """Two significant digits in the form the comment prints them: 8.6e-6."""
    m, e = f"{x:.1e}".split("e")
    return f"{m}e{int(e)}"


def first_obs(mfile):
    """First_Obs = [YYYY M]; on line 11 of a reader script."""
    line = mfile.read_text(errors="replace").splitlines()[10]
    m = re.fullmatch(r"First_Obs = \[(\d{4}) (\d{1,2})\];\s*", line)
    assert m, (mfile, line)
    return pd.Period(year=int(m[1]), month=int(m[2]), freq="M")


def last_obs(mfile):
    m = re.fullmatch(r"Last_Obs = \[(\d{4}) (\d{1,2})\];\s*", mfile.read_text(errors="replace").splitlines()[11])
    return pd.Period(year=int(m[1]), month=int(m[2]), freq="M")


def sheet(xlsx, name):
    import openpyxl
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    rows = [list(x) for x in wb[name].iter_rows(values_only=True)]
    wb.close()
    return rows


def monthly_sheet(xlsx):
    """First date and number of series columns of a G.17 workbook's Monthly sheet."""
    g = sheet(xlsx, "Monthly")
    return pd.Timestamp(g[1][0]).to_period("M"), sum(1 for c in g[0][1:] if c not in (None, ""))


def updated(xlsx):
    txt = " ".join(str(c) for row in sheet(xlsx, "README") for c in row if c is not None)
    return re.search(r"Data Updated: (\d{4}-\d{2}-\d{2})", txt)[1]


ym = lambda p: f"{p.year}m{p.month}"
ym_colon = lambda s: "{}:M{}".format(*map(int, s.split("-")))          # '1992-01' -> '1992:M1'

# ===================================================================================================== the readers
mk, ind, smy = first_obs(IP / "IP_Markets_Data.m"), first_obs(IP / "IP_Industries_Data.m"), first_obs(IP / "IP_Summary_Data.m")
s_mk, n_mk = monthly_sheet(IP / "G17_Markets.xlsx"); s_ind, _ = monthly_sheet(IP / "G17_Industries.xlsx"); s_smy, _ = monthly_sheet(IP / "G17_Summary.xlsx")
assert s_mk == s_ind == s_smy
shift = (mk - s_mk).n
assert shift == (ind - s_ind).n
put("fact.first_obs_markets", "IP_Markets_Data.m:11", display=[ym(mk), f"[{mk.year} {mk.month}]"])
put("fact.first_obs_industries", "IP_Industries_Data.m:11", display=[ym(ind), f"[{ind.year} {ind.month}]"])
put("fact.first_obs_summary", "IP_Summary_Data.m:11", display=[ym(smy)])
put("fact.workbook_first_date", "first date of the Monthly sheet of G17_Markets.xlsx, G17_Industries.xlsx and G17_Summary.xlsx",
    display=[ym(s_mk), s_mk.strftime("%B %Y")])
put("fact.shift_months", "First_Obs of the two readers minus the first sheet date, in months", value=shift)
n_rows = (last_obs(IP / "IP_Markets_Data.m") - mk).n + 1
put("fact.last_sheet_date_read_asread", "sheet date of the last row the Markets reader reads: first sheet date + rows read - 1",
    display=[ym(s_mk + n_rows - 1)])
put("fact.covid_sample_asread", "sheet dates that the readers place at 2020m3 and 2024m9", display=[ym(pd.Period("2020-03", "M") - shift), ym(pd.Period("2024-09", "M") - shift)])
put("fact.current_markets_n_series", "series columns of the Monthly sheet of G17_Markets.xlsx", value=n_mk)
put("fact.current_markets_updated", "README sheet of G17_Markets.xlsx", display=[updated(IP / "G17_Markets.xlsx")])
s_arch, n_arch = monthly_sheet(IP / "archive/G17_Markets.xlsx")
assert ym(s_arch) == "1939m1"
put("fact.archive_markets_first_date", "series columns of the Monthly sheet of archive/G17_Markets.xlsx, whose first date is " + ym(s_arch), value=n_arch)
put("fact.archive_markets_updated", "README sheet of archive/G17_Markets.xlsx", display=[updated(IP / "archive/G17_Markets.xlsx")])
if MSW.exists():
    for i, f in (("fact.msw2021_markets_first_obs", "IP_Markets_Data.m"), ("fact.msw2021_industries_first_obs", "IP_Industries_Data.m")):
        p = first_obs(MSW / f); s0, _ = monthly_sheet(MSW / f.replace("IP_", "G17_").replace("_Data.m", ".xlsx"))
        put(i, f"Maroz-Stock-Watson (2021) package, {f}:11; its workbook starts in {ym(s0)}" + (" (same date)" if p == s0 else " (different date)"),
            display=[ym(p), f"[{p.year} {p.month}]"])

A1 = CORE["A1_readers"]["values"]
put("fact.n_misdated_readers", "core.json A1_readers: reader scripts whose First_Obs differs from their sheet", value=len(A1["misdated_readers"]))
put("fact.n_nonfactor_misdated", "core.json A1_readers: series moved minus factor series moved", value=A1["n_series_moved"] - A1["n_factor_series_moved"])
ipman = next(s for s in A1["series"] if s["name"] == "IPMAN")
put("fact.ipman_start_asread", "core.json A1_readers: first observation of IPMAN in the data set as read", display=[ym_colon(ipman["first_in_panel_as_read"])])
put("fact.ipman_start_corrected", "core.json A1_readers: first observation of IPMAN correctly dated", display=[ym_colon(ipman["first_in_panel_corrected"])])
moved32 = {s["name"] for s in A1["series"]}
assert len(moved32) == 32
# cells read by the two readers for the series they keep, on their own calendar (First_Obs to Last_Obs)
cells = 0
for sf, df_, ns, nd in (("IndustrialProduction/G17_Markets_Series.xlsx", "IndustrialProduction/G17_Markets.xlsx", 32, 33),
                        ("IndustrialProduction/G17_Industries_Series.xlsx", "IndustrialProduction/G17_Industries.xlsx", 28, 28)):
    meta, data = sw.get_fred(sf, df_, "Monthly", ns, nd, 5, (mk.year, mk.month), (2024, 11), "M", "", "code")
    kept = meta["name"][meta["Code_3"].to_numpy() != 0]
    cells += int(data[list(kept)].notna().to_numpy().sum())
put("fact.cells_read_kept_1939_2024", "non-missing cells the two readers read for the series they keep (Code_3 not 0), 1939m1-2024m11", value=cells)

# ===================================================================================================== data set and appendix
A2 = CORE["A2_appendix1"]["values"]
n_m = len(CORE["A5_model_m"]["values"]["series_names"])
put("fact.n_monthly_series", "core.json A5_model_m: series in the monthly data set", value=n_m)
put("fact.n_quarterly_own", "core.json A2_appendix1: stored series minus the monthly ones", value=A2["as_read"]["n_stored"] - n_m)
put("fact.n_factor_series", "mechanism.json B3_block: N_A + N_B", value=MECH["B3_block"]["values"]["N_A"] + MECH["B3_block"]["values"]["N_B"])
put("fact.appendix1_match_asread", "core.json A2_appendix1: printed rows equal to the data as read", value=A2["as_read"]["n_compared"] - A2["as_read"]["n_mismatch"])
put("val.appendix1", "core.json A2_appendix1: printed rows equal to the data as read", value=A2["as_read"]["n_compared"] - A2["as_read"]["n_mismatch"])
for i, d in (("fact.appendix1_ip_eq_asread", "as_read"), ("fact.appendix1_ip_eq_corrected", "corrected")):
    put(i, f"core.json A2_appendix1: printed start dates of the 32 misdated series equal to the {d.replace('_', ' ')} first dates",
        value=len(moved32) - sum(1 for m in A2[d]["mismatches"] if m["name"] in moved32))
put("fact.balanced_window", "mechanism.json B3_block: months in the window where all 77 factor series are observed", value=MECH["B3_block"]["values"]["window"][2])
put("fact.fig15C_n_sectors", "core.json A16_table3_fig15: points in Figure 15C", value=len(CORE["A16_table3_fig15"]["values"]["fig15"]["C"]["as_read"]["names"]))

# ===================================================================================================== validation against the paper
v5, v10, v16 = (CORE[k]["validation"] for k in ("A5_model_m", "A10_table2B", "A16_table3_fig15"))
put("val.factors_vs_saved_file", "core.json A5_model_m validation", value=v5["largest_gap"]["saved_factors"])
put("val.table2_single_rounding", "core.json A5 + A10 validation: entries rounding directly", value=v5["largest_gap"]["entries_rounding_to_print_directly"] + v10["entries_rounding_to_print_directly"])
put("val.table2_two_step", "core.json A5 + A10 validation: entries rounding via the two-decimal CSV", value=v5["largest_gap"]["entries_rounding_to_print_via_csv"] + v10["entries_rounding_to_print_via_csv"])
put("val.table3_all_cells", "core.json A16 validation", value=v16["largest_gap"]["cells_rounding_to_print"])
ipr = [row for row in CORE["A16_table3_fig15"]["values"]["table3"] if row["name"] in ("INDPRO", "IPCONGD", "IPMAT", "IPMANSICS")]
assert len(ipr) == 4
put("val.table3_ip_cells", "core.json A16: IP cells of Table 3 (as read) that round to the print at two decimals",
    value=sum(r(a, 2) == r(p, 2) for row in ipr for a, p in zip(row["as_read"], row["printed"])))
pvp = CORE["A13_fig16"]["values"]["published_cell_vs_pdf_paths"]
put("val.fig16_max_gap_producer", "core.json A13_fig16: largest gap of the eight as-read lines to the PDF paths", value=max(v for s in pvp.values() for v in s.values()))
sds, pr = FIG["A14_fig14"]["values"]["shock_SD_Sigma_over_T_minus_k"]["code_3F_theirs"], FIG["A14_fig14"]["values"]["printed_SD"]
put("val.fig14_sd_match", "sw_figures.json A14: shock SDs that round to the printed two decimals",
    value=sum(r(sds[w][s], 2) == r(pr[s][k], 2) for s in ("shock1", "shock2") for k, w in enumerate(("1985m1-2020m2", "2020m3-2024m9", "2021m7-2024m9"))))
put("val.p307_minima_rounding", "sw_figures.json A3: p. 307 minima that the as-read Figure 3 rounds to",
    value=sum(bool(x["rounds_to_print"]) for x in FIG["A3_fig3"]["values"]["p307_printed_vs_as_read"].values()))
V = {k: FIG[k]["validation"] for k in ("A6_fig6", "A7_fig7", "A8_fig8", "A9_fig9", "A12_fig11_13", "A14_fig14")}
put("val.A6_fig6", "sw_figures.json A6 validation: largest gap", display=[sci(V["A6_fig6"]["largest_gap"]["gap"])])
put("val.A9_fig9", "sw_figures.json A9 validation: largest gap of the plotted lines (the 13.5 weight aside)",
    display=[sci(max(b["max_gap"] for k, b in V["A9_fig9"]["by_line"].items() if k != "weight_13p5"))])
put("val.A14_fig14", "sw_figures.json A14 validation: largest gap of the response lines",
    display=[sci(max(b["max_gap"] for k, b in V["A14_fig14"]["by_line"].items() if k.startswith("F")))])
put("val.A8_fig8", "sw_figures.json A8 validation: largest gap", display=[r(V["A8_fig8"]["largest_gap"]["gap"], 2)])
put("val.A7_fig7", "sw_figures.json A7 validation status", statement=V["A7_fig7"]["status"])
put("val.A12_fig11_13", "sw_figures.json A12 validation status", statement=V["A12_fig11_13"]["status"])

# ===================================================================================================== number of factors, toy example
# The Bai-Ng values the comment prints come from Watson's own routine (factor_estimation_ls), as run by original/run_original.sh;
# the package ships that run's results file. core.json holds the rebuild's replica of the routine, for the comparison.
A4 = CORE["A4_nfac"]["values"]
OC = RES / "original_code_match.json"
if OC.exists():
    O = json.loads(OC.read_text())
    bn = {d: O["matlab_values"]["nfac"][d]["bai_ng"] for d in ("as_read", "corrected")}
    put("nf.gap_k3_minus_k2.as_read", "original_code_match.json (their routine): Bai-Ng at k = 3 minus k = 2, as read", value=bn["as_read"][2] - bn["as_read"][1])
    put("nf.gap_k2_minus_k1.corrected", "original_code_match.json (their routine): Bai-Ng at k = 2 minus k = 1, corrected", value=bn["corrected"][1] - bn["corrected"][0])
    put("nf.gap_k3_minus_k1.corrected", "original_code_match.json (their routine): Bai-Ng at k = 3 minus k = 1, corrected", value=bn["corrected"][2] - bn["corrected"][0])
    shift = [m - q["bai_ng"] for d in bn for m, q in zip(bn[d], A4[d]["als_tol_1e-8"]["rows"])]
    put("val.matlab.bai_ng_shift_min", "their routine minus the rebuild's replica, Bai-Ng for k = 1..10 in both datings: smallest", value=min(shift))
    put("val.matlab.bai_ng_shift_max", "their routine minus the rebuild's replica, Bai-Ng for k = 1..10 in both datings: largest", value=max(shift))
    put("val.matlab.max_gap", "original_code_match.json: largest gap between their MATLAB run and the rebuild over the ledger's numbers, Bai-Ng aside",
        value=O["ledger"]["max_abs_diff_excluding_nfac"])
th = {d: {x["k_to_kplus1"]: x for x in MECH["B3_block"]["values"]["by_dating"][d]["unbalanced_bai_ng"]["thresholds"]} for d in ("code", "fixed")}
put("nf.thresholds_unbalanced", "mechanism.json B3_block: threshold and marginal trace R2, as read 2->3 and corrected 1->2",
    display=[r(th["code"]["2->3"]["threshold"], 4), r(th["code"]["2->3"]["marginal_trace_r2"], 4), r(th["fixed"]["1->2"]["threshold"], 4), r(th["fixed"]["1->2"]["marginal_trace_r2"], 4)])
toy = CORE["A17_toy"]["values"]
put("toy.apr2020_as_dated", "core.json A17_toy", display=[r(toy["april_2020_log_change_x100"]["as_dated"], 1), r(toy["april_2020_log_change_x100"]["as_dated"], 2)])
put("toy.apr2020_indpro", "core.json A17_toy", display=[r(toy["april_2020_log_change_x100"]["indpro"], 1), r(toy["april_2020_log_change_x100"]["indpro"], 2)])
put("toy.ipman_2019m1.as_dated", "core.json A17_toy", display=[r(toy["as_dated"][0], 2), r(toy["as_dated"][0], 1)])

# ===================================================================================================== loadings, weights, counterfactual
A9 = FIG["A9_fig9"]["values"]["by_cell"]
for lab, c in (("as_read", "code_3F_theirs"), ("corrected_3F", "fixed_3F_theirs"), ("corrected_2F", "fixed_2F_theirs")):
    put(f"sw.ratio_sd.{lab}", f"sw_figures.json A9 {c}: Gamma_services / Gamma_goods", value=A9[c]["Gamma_services"] / A9[c]["Gamma_goods"])
    put(f"sw.regression_weight.{lab}", f"sw_figures.json A9 {c}: |weight_regression_growth_units|", value=abs(A9[c]["weight_regression_growth_units"]))
c9 = A9["code_3F_theirs"]
put("sw.weight_from_printed_gammas.as_read", "sw_figures.json A9 code_3F_theirs: |(Gamma_s/sd_s)/(Gamma_g/sd_g)| with the loadings rounded to one decimal as printed",
    value=abs((round(c9["Gamma_services"], 1) / c9["sd_services"]) / (round(c9["Gamma_goods"], 1) / c9["sd_goods"])))
qn = CORE["A10_table2B"]["values"]["quarterly_series_names"]
put("t2B.cps_employment.as_read", "core.json A10_table2B as_read_3F_theirs: Gamma of CE16OV (2020Q2 normalization)",
    value=CORE["A10_table2B"]["values"]["cells"]["as_read_3F_theirs"]["Gamma"][qn.index("CE16OV")])
put("b1.impact_response", "mechanism.json B1_accounting: response of log PCE in the first month to a unit PCE-factor shock",
    value=MECH["B1_accounting"]["values"]["plot"]["asread_3F"]["cum_response_pct_per_unit_u2"][0])
gaps = {lab: CORE["A13_fig16"]["values"]["cells"][c]["pce_gap_pct"] for lab, c in (("as_read", "as_read_3F_theirs"), ("corrected_3F", "corrected_3F_theirs"), ("corrected_2F", "corrected_2F_theirs"))}
dts = CORE["A13_fig16"]["values"]["dates"]; i21, i22 = dts.index("2021-12"), dts.index("2022-12")
for lab, g in gaps.items():
    put(f"cfx.pce_gap_min2022.{lab}", "core.json A13_fig16: smallest monthly PCE gap in 2022", value=min(g[i21 + 1:i22 + 1]))
    put(f"cfx.pce_gap_max2022.{lab}", "core.json A13_fig16: largest monthly PCE gap in 2022", value=max(g[i21 + 1:i22 + 1]))
    put(f"cfx.pce_gap_slope2022.{lab}", "core.json A13_fig16: (gap 2022m12 - gap 2021m12) / 12", value=(g[i22] - g[i21]) / 12)
ur = MECH["B6_side"]["values"]["ur_decline"]["actual_rate"]
put("cfx.ur_decline_raw", "mechanism.json B6_side: decline of the CPS unemployment rate 2021m3-2021m12, log points a year", display=[r(ur, 2), r(ur, 3)])
put("and.expected_10pct", "10 percent of the series tested (core.json A15_andrews)", value=round(0.10 * len(CORE["A15_andrews"]["values"]["cells"]["as_read_3F_theirs"]["p"]), 10))
t3c = MECH["B6_side"]["values"]["table3_column_date"]["code"]
put("t3.last_column_2024Q3", "mechanism.json B6_side: Table 3 rows whose last column matches 2024Q3", value=t3c["n_last_match_2024Q3"])
for lab, c in (("as_read", "code_3F_theirs"), ("corrected_3F", "fixed_3F_theirs"), ("corrected_2F", "fixed_2F_theirs")):
    top = FIG["A12_fig11_13"]["values"]["p324_2p5_by_cell"][c]["F2"]["top3_after_2020m8"]
    put(f"f11.F2_top3.{lab}", f"sw_figures.json A12 {c}: three largest F2 after 2020m8 ({', '.join(d for d, _ in top)})", display=[r(v, 2) for _, v in top])
st = FIG["A12_fig11_13"]["values"]["fig12"]["line_art_stretch_by_panel"]
assert abs(st["F_left"]["beta"] - st["F_right"]["beta"]) < 1e-3
put("f12.stretch_beta_rowF", "sw_figures.json A12: vertical stretch of the published line art in row F of Figure 12 (beta, three decimals)",
    value=float(r(st["F_left"]["beta"], 3)), display=[r(st["F_left"]["beta"], 3), r(100 * (st["F_left"]["beta"] - 1), 2)])
for p in MECH["B6_side"]["values"]["fig12"]["panels"]:
    if p["panel"] in "ABCDEF" and p["window"] == "2020m1-2022m12":
        put(f"f12.panel_{p['panel']}", f"mechanism.json B6_side: series that panel {p['panel']} of Figure 12 draws (label '{p['printed_label']}')", display=[p["best_match"]])
B4 = MECH["B4_scan"]["values"]
put("dg.scan_flagged.as_read", "mechanism.json B4_scan: workbooks flagged as read", value=sum(bool(b["flagged"]) for b in B4["code"]["blocks"].values()))
put("dg.scan_flagged.corrected", "mechanism.json B4_scan: workbooks flagged, corrected", value=sum(bool(b["flagged"]) for b in B4["fixed"]["blocks"].values()))
rule = re.fullmatch(r"flag when \|k\*\| >= (\d+) months and R2\(k\*\) - R2\(0\) >= ([0-9.]+) .*", B4["rule"])
put("dg.scan_rule_min_shift_months", "mechanism.json B4_scan rule", value=int(rule[1]))
put("dg.scan_rule_min_r2_gain", "mechanism.json B4_scan rule", value=float(rule[2]))
B7 = MECH["B7_varshares"]["values"]
put("vs.closest_definition_miss", f"mechanism.json B7_varshares: largest miss of the closest definition ({B7['closest_definition']}), one decimal",
    value=float(r(B7["score_asread_vs_published"][B7["closest_definition"]]["max_abs_gap"], 1)))

for tgt in ("corrected_3F", "corrected_2F"):
    t2a = APR["3_change_decomposition"][f"as_read_3F_to_{tgt}"]["table2A"]
    put(f"apr.table2A_share_abs_change_april.as_read_to_{tgt}", f"april2020.json: sum of |change in the April 2020 terms| over sum of |change in the 22 Table 2A loadings|, as read 3F to {tgt}",
        value=sum(abs(x) for x in t2a["d_april_term"]) / sum(abs(x) for x in t2a["d_gamma"]))

# ===================================================================================================== computations of their own
CAL, EST, OOS, NORM = sw.CAL_M, (sw.P("1970-01"), sw.P("2020-02")), (sw.P("2020-03"), sw.P("2024-09")), sw.P("2020-04")
pan, fm = {}, {}
for d in ("code", "fixed"):
    mm, dm = sw.monthly_dataset(d)
    pan[d] = sw.transform(mm, dm, CAL, EST, OOS, 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
    fm[d] = sw.factor_model(pan[d], 3, EST, OOS, NORM)
meta = pan["code"]["meta"]
ip19 = np.flatnonzero(meta["name"].isin(moved32).to_numpy() & (meta["Code_3"].to_numpy() == 1))
assert len(ip19) == 19
pre = np.asarray((CAL >= EST[0]) & (CAL <= EST[1]))


def r2(y, X):
    X1 = np.column_stack([np.ones(len(y)), X]); e = y - X1 @ sw.ols(y, X1)
    return float(1 - e @ e / np.sum((y - y.mean()) ** 2))


Za = np.column_stack([fm["code"]["F"][:, 2], pan["code"]["std"][:, ip19]])[pre]
full = [j for j in range(19) if not np.isnan(Za[:, 1 + j]).any()]
put("tf.r2_F3_on19_8complete.as_read", f"R2 of F3 (as read) on the {len(full)} misdated factor series observed over all of 1970m1-2020m2, with a constant",
    value=r2(Za[:, 0], Za[:, 1:][:, full]))
ok = ~np.isnan(Za).any(1)
Zc = np.column_stack([fm["fixed"]["F"][:, 2], pan["fixed"]["std"][:, ip19]])[pre]
put("tf.r2_F3_on19_asreadsample.corrected", "R2 of F3 (corrected) on the 19 misdated factor series over the months where all 19 are observed as read, with a constant",
    value=r2(Zc[ok, 0], Zc[ok, 1:]))
spec = importlib.util.spec_from_file_location("mechanism", ROOT / "code/mechanism.py")
mech = importlib.util.module_from_spec(spec); spec.loader.exec_module(mech)
panq = sw.quarterly_panel("code", *sw.monthly_dataset("code"))
put("t3.IPMAN_naics.as_read.2019Q4", "smoothed growth of IPMAN at 2019Q4 as read, computed as Table 3 (Trend_Change_AndScatter.m:57-79)",
    value=mech.smooth_at(panq, int(np.flatnonzero(panq["meta"]["name"] == "IPMAN")[0]), "2019Q4"))
C = {c: np.asarray(CORE["A5_model_m"]["values"]["cells"][c]["C"], float) for c in ("as_read_3F_theirs", "corrected_3F_theirs")}
cd = CORE["A5_model_m"]["values"]["C_dates"]
keep = np.array([d != "2020-04" for d in cd]); late = np.array([d >= "2020-07" for d in cd])
put("apr.corr_C_as_read_vs_corrected_3F.without_2020m4", "core.json A5_model_m: correlation of C as read and corrected (3F) without 2020m4",
    value=float(np.corrcoef(C["as_read_3F_theirs"][keep], C["corrected_3F_theirs"][keep])[0, 1]))
put("apr.corr_C_as_read_vs_corrected_3F.from_2020m7", "core.json A5_model_m: correlation of C as read and corrected (3F), 2020m7-2024m9",
    value=float(np.corrcoef(C["as_read_3F_theirs"][late], C["corrected_3F_theirs"][late])[0, 1]))

RES.mkdir(parents=True, exist_ok=True)
(RES / "facts.json").write_text(json.dumps(dict(sorted(F.items())), indent=1) + "\n")
print(f"wrote {len(F)} entries to output/results/facts.json")
