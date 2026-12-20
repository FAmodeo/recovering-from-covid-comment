"""The monthly data panel built by their CreateDataSet_Raw.m (MATLAB export) against the Python reader (code/swlib.py).
Run by original/run_original.sh:  python3.13 -I original/check_data.py <package root>   ->  work/original/py_work/data_check.json"""
import sys, json, warnings
from pathlib import Path
ROOT = Path(sys.argv[1]).resolve(); T = ROOT / "work/original"
sys.dont_write_bytecode = True; sys.path.insert(0, str(ROOT / "code")); warnings.filterwarnings("ignore")
import numpy as np, scipy.io as sio
import swlib as sw
out = {}
for mode, run in (("code", "as_read"), ("fixed", "corrected"), ("fixed", "corrected_2F")):
    meta, data = sw.monthly_dataset(mode)
    m = sio.loadmat(T / f"export/{run}/data.mat", simplify_cells=True)["Data_Set_m"]
    D, P = np.asarray(m["Data_Mat"], float), data.to_numpy(float); ok = ~np.isnan(D) & ~np.isnan(P)
    codes = np.nan_to_num(np.asarray(m["Code_Mat"], float), nan=-9)
    out[run] = dict(shape=list(D.shape), names_equal=[str(x) for x in m["Sname"]] == list(meta["name"]),
                    desc_equal=[str(x) for x in m["Sdesc"]] == list(meta["desc"]), nan_pattern_equal=bool((np.isnan(D) == np.isnan(P)).all()),
                    max_abs=float(np.abs(D[ok] - P[ok]).max()), max_rel=float((np.abs(D[ok] - P[ok]) / np.abs(P[ok]).clip(1e-300)).max()),
                    codes_equal=all(np.array_equal(codes[:, j], np.nan_to_num(meta[c].to_numpy(float), nan=-9)) for j, c in enumerate(["Code_1", "Code_2", "Code_3"])) and
                                np.array_equal(codes[:, 4], np.nan_to_num(meta["Code_5"].to_numpy(float), nan=-9)))
json.dump(out, open(T / "py_work/data_check.json", "w"), indent=1); print(json.dumps(out, indent=1))
