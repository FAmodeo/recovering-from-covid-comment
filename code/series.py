"""The 32 industrial production series that Stock and Watson's reading scripts misdate, correctly dated: each workbook row
at the date printed in its own sheet, on the monthly calendar of their data set (1959:M1-2024:M11), in the units of the
G.17 workbooks (index levels). With the published dating the same values sit 240 months later.

Run from the package root:  python3.13 -I code/series.py   ->  output/series/ip_correctly_dated.csv (the values, one
column per series) and output/series/ip_correctly_dated_list.csv (name, description, workbook, and whether the series
enters the estimation of the factors).
"""
import sys, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import pandas as pd
import swlib as sw

meta_c, data_c = sw.monthly_dataset("code")
meta_f, data_f = sw.monthly_dataset("fixed")
assert meta_c["name"].tolist() == meta_f["name"].tolist()
win = slice(pd.Period("1959-01", "M"), pd.Period("2024-11", "M"))
moved = [j for j in range(data_f.shape[1]) if not data_c[j].loc[win].equals(data_f[j].loc[win])]
names = meta_f.loc[moved, "name"].tolist()
check = json.loads((ROOT / "output/results/dating_check.json").read_text())["moved"]["names"]
assert len(moved) == 32 and names == check, (len(moved), names)

out = ROOT / "output/series"
out.mkdir(parents=True, exist_ok=True)
vals = data_f.loc[win, moved]
vals.columns = names
vals.index = [str(p) for p in vals.index]
vals.index.name = "month"
vals.to_csv(out / "ip_correctly_dated.csv")
desc = meta_f.loc[moved, "desc"].tolist()
pd.DataFrame({"name": names, "description": desc,
              "workbook": ["G17_Markets.xlsx" if d.startswith("IP:Mk") else "G17_Industries.xlsx" for d in desc],
              "factor_series": ["yes" if c == 1 else "no" for c in meta_f.loc[moved, "Code_3"]]}
             ).to_csv(out / "ip_correctly_dated_list.csv", index=False)
print(f"{len(names)} series, {int(vals.notna().sum().sum())} values, "
      f"{sum(1 for c in meta_f.loc[moved, 'Code_3'] if c == 1)} of them used to estimate the factors")
