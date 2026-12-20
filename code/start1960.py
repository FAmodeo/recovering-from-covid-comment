"""The stimulus counterfactual with the pre-COVID sample started in 1960, the first alternative start Stock and Watson
name (p. 318: "in 1960 (using missing data methods) or in 1984").

Run from the package root:  python3.13 -I code/start1960.py   ->  output/results/start1960.json
The run sets First_Obs_est = [1960 1] (Read_and_transform_data_m.m:21), the switch already used for the 1984 start, so
transformations, standardization, outlier adjustment, factors and the C recursion start in 1960m1; the factor estimator
is their fac_est_ols, which handles missing observations; the counterfactual VAR keeps 1985m1-2020m2
(VAR_Ftilde_CounterFactual.m:42-43). It reuses code/mechanism.py (panels, fmx, cfx) unchanged. The same calls with the
1970 and 1984 starts must return the ledger's cells for those starts (output/ledger.json), which validates the wrapper.
No file of Stock and Watson's package is executed.
"""
import sys, json, importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("mechanism", ROOT / "code/mechanism.py")
sm = importlib.util.module_from_spec(spec); spec.loader.exec_module(sm)
import numpy as np

P = sm.P
STARTS = {"1970": (sm.M70, "1970-01"), "1984": (sm.M84, "1984-01"), "1960": ((P("1960-01"), P("2020-02")), "1960-01")}
LED = {e["id"]: e for e in json.loads((ROOT / "output/ledger.json").read_text())["entries"]}
CHECK = {  # ledger ids of the 1970 and 1984 cells the wrapper must reproduce
    ("code", 3, "1970"): "cfx.pce_gap_2022m12.as_read", ("code", 2, "1970"): "cfx.pce_gap_2022m12.as_read_2F",
    ("fixed", 3, "1970"): "cfx.pce_gap_2022m12.corrected_3F", ("fixed", 2, "1970"): "cfx.pce_gap_2022m12.corrected_2F",
    ("code", 3, "1984"): "b2.pce_gap_2022m12_pct.as_read_3F_1984", ("code", 2, "1984"): "b2.pce_gap_2022m12_pct.as_read_2F_1984",
    ("fixed", 3, "1984"): "b2.pce_gap_2022m12_pct.corrected_3F_1984", ("fixed", 2, "1984"): "b2.pce_gap_2022m12_pct.corrected_2F_1984"}

res, worst = {}, 0.0
for mode in ("code", "fixed"):
    mm, dm = sm.sw.monthly_dataset(mode)
    for tag, (est, est0) in STARTS.items():
        pan = sm.sw.transform(mm, dm, sm.CAL_M, est, sm.OOS_M, 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
        meta = pan["meta"]
        inc = meta["Code_3"].to_numpy() == 1
        S = pan["std"][np.asarray((sm.CAL_M >= est[0]) & (sm.CAL_M <= est[1]))][:, inc]
        for nf in (3, 2):
            fm = sm.fmx(pan, nf, est, sm.OOS_M, sm.NORM_M)
            cf = sm.cfx(pan, fm, sm.CAL_M, est0)
            gam = {k: float(fm["Gam"][int(np.flatnonzero(meta["name"] == v)[0])]) for k, v in sm.ROWS2A.items()}
            cell = dict(pce_gap_2022m12_pct=cf["pce_gap_2022m12_pct"], ur_decline_rate_cf=cf["ur_decline_rate_cf"],
                        ur_gap_2022m12_pts=cf["ur_gap_2022m12_pts"], gam_pce=gam["pce"], gam_goods=gam["goods"],
                        gam_services=gam["services"], n_est_series=int(inc.sum()),
                        n_est_series_complete_on_sample=int((~np.isnan(S)).all(0).sum()), n_months=int(S.shape[0]),
                        u2=[float(x) for x in cf["pieces"]["u2"]], largest_root=cf["pieces"]["largest_root"])
            key = (mode, nf, tag)
            if key in CHECK:
                gap = abs(cell["pce_gap_2022m12_pct"] - LED[CHECK[key]]["value"])
                cell["ledger_id"], cell["gap_to_ledger"] = CHECK[key], gap
                worst = max(worst, gap)
            res[f"{'as_read' if mode == 'code' else 'corrected'}_{nf}F_{tag}"] = cell
            print(f"{mode:5s} {nf}F start {tag}: effect {cell['pce_gap_2022m12_pct']:8.4f}  UR decline cf {cell['ur_decline_rate_cf']:.4f}  "
                  f"UR gap {cell['ur_gap_2022m12_pts']:.4f}  gam total {gam['pce']:7.3f}  goods {gam['goods']:7.3f}  "
                  f"complete series {cell['n_est_series_complete_on_sample']}/{cell['n_est_series']}"
                  + (f"  gap to ledger {cell['gap_to_ledger']:.2e}" if key in CHECK else ""), flush=True)
assert worst < 1e-9, worst
# the stopping rule of fac_est_ols.m:3 (SSR change <= 1e-6*nt*ns) with the tolerance halved and doubled, as-read 3F cell from 1960
import functools
sens, ls0 = {}, sm.sw.ls_factors
mm, dm = sm.sw.monthly_dataset("code")
est, est0 = STARTS["1960"]
pan = sm.sw.transform(mm, dm, sm.CAL_M, est, sm.OOS_M, 300, 5.0, "IP: Total index", [-3, -2, -1, 0, 1, 2, 3])
for lab, ts in (("tol_half", 0.5e-6), ("tol_double", 2e-6)):
    sm.sw.ls_factors = functools.partial(ls0, tol_scale=ts)
    try:
        fm = sm.fmx(pan, 3, est, sm.OOS_M, sm.NORM_M)
        cf = sm.cfx(pan, fm, sm.CAL_M, est0)
    finally:
        sm.sw.ls_factors = ls0
    sens[lab] = dict(tol_scale=ts, pce_gap_2022m12_pct=cf["pce_gap_2022m12_pct"],
                     gam_pce=float(fm["Gam"][int(np.flatnonzero(pan["meta"]["name"] == sm.ROWS2A["pce"])[0])]))
    print(f"as read 3F from 1960, tolerance x{ts / 1e-6:g}: effect {sens[lab]['pce_gap_2022m12_pct']:.4f}  gam total {sens[lab]['gam_pce']:.3f}", flush=True)
out = dict(note="First_Obs_est = [1960 1]; code/mechanism.py: panels, fmx, cfx",
           validation=dict(largest_gap_to_ledger_cells_1970_1984=worst, n_cells_checked=len(CHECK)), cells=res,
           stopping_rule_as_read_3F_1960=sens)
(ROOT / "output/results/start1960.json").write_text(json.dumps(out, indent=1) + "\n")
print("largest gap to the ledger's 1970 and 1984 cells:", worst)
