# Replication package for "Recovering from COVID: Comment"

Francesco Amodeo, Johns Hopkins University. Package version of 2026-12-20.

## Overview

The comment shows that the reading scripts of Stock and Watson (2025) place 32 industrial production series from the Federal Reserve's G.17 workbooks 240 months late (`IP_Markets_Data.m:11` and `IP_Industries_Data.m:11` set `First_Obs = [1939 1]` for workbooks that start in January 1919), and rebuilds every affected result correctly dated. This package reproduces every table, figure and number of the comment and of its online appendix: 4 exhibits in the main text, 12 in the appendix, 8 that only this package holds (Stock and Watson's Figures 6–14 redrawn, whose numbers Appendix C of the comment reports in its text, and the misdating of the 19 series by other lengths), and the 904 numbers listed in `output/ledger.json`. It also writes the 32 misdated series correctly dated, with their list, to `output/series/`.

The Python code reads Stock and Watson's replication files as data, rebuilds their results with the 32 series as their code reads them (the published dating, called "as read" in the code and the results files) and correctly dated ("corrected": `First_Obs = [1919 1]` in those two readers and nothing else), and writes everything to `output/`. One command runs it all and checks the result against the reference (`./run_all.sh`, about 20 minutes). An optional check runs Stock and Watson's own MATLAB and Stata code, as shipped and with the two-line fix, and matches it with the Python results (`original/run_original.sh`). The number-of-factors statistics the comment prints (Bai and Ng criterion, trace R²) are those of the authors' own routine in that run; the package ships the run's results file, so the Python run needs no MATLAB.

## Data availability and provenance

All inputs are public. The package redistributes none of them: none of the sources below grants permission to redistribute (checked in each package's ReadMe; the Stock and Watson package and the 2021 package carry no license or terms of use, and the 2016 package permits modification and use in other projects without mentioning redistribution). The user downloads them and places them in `data/` as follows; `data/inputs.sha256` and `data/inputs_optional.sha256` list the SHA-256 of every file the code reads.

| Input | Where to get it | Place it as | Needed for |
|---|---|---|---|
| Stock and Watson (2025) replication package (ReadMe dated May 7, 2025) | Brookings, "Data and codes" folder of the BPEA Spring 2025 papers, linked from the paper's page (https://www.brookings.edu/articles/recovering-from-covid/): file `1_Paper_Stock & Watson/ReplicationFiles.zip` (21,939,569 bytes; SHA-256 `6205a0ebed529bc90b177b8b838cd9f314d6a16e7f707bb204bb9796a59b1d47`) | unzipped in `data/`, giving `data/ReplicationFiles James Stock/` | everything |
| The paper, Stock and Watson (2025), with the comments, the general discussion and the online appendix (216 PDF pages) | https://www.brookings.edu/wp-content/uploads/2025/03/BPEA-SP25_WEB_Stock_Watson.pdf (36,156,236 bytes; SHA-256 `5079c619276d3fa4cef4257b3523e12b330ef5c295204f7483cbb34e1a219494`) | `data/BPEA-SP25_WEB_Stock_Watson.pdf` | published values, published figures (vector paths), online Appendix 1 |
| Maroz, Stock and Watson (2021) replication files (optional) | http://www.princeton.edu/~mwatson/ddisk/ReplicationFiles_ComovementDuringCovid.zip (4,352,115 bytes; SHA-256 `b342e5c35cff101d107b284e5304ac3199230e057f5ea30dc830ff2f722fcaa5`); the site refuses scripted downloads, use a browser | unzipped in `data/msw2021/`, giving `data/msw2021/ReplicationFiles/` | two facts about its readers; 14 MATLAB helper functions for the original-code check |
| Stock and Watson (2016) Handbook replication files (optional) | https://web.archive.org/web/20170525102259/http://www.princeton.edu/~mwatson/ddisk/Stock_Watson_DFM_HOM_replication_files_20160312.zip (1,354,724 bytes; SHA-256 `990e2ad024055d06e1eb492fd502f84b40fc200cb0e5e7c87edfa7dd603ed9b4`) | unzipped in `data/sw2016/`, giving `data/sw2016/ddisk/` | one MATLAB helper function (`mtoq.m`) for the original-code check |

The Stock and Watson package assembles public series from FRED (Federal Reserve Bank of St. Louis; the G.17 industrial production series among them), FRED-MD, the BEA's NIPA tables and the CDC; its own ReadMe and workbooks document them.

## Computational requirements

- Python 3.13 (3.13.16 used) with the packages in `requirements.txt` (exact versions): `python3.13 -m pip install -r requirements.txt`.
- `pdftotext` from Poppler (26.09.0 used), to read the paper's text.
- LaTeX with the Computer Modern fonts (TeX Live 2026 used): the figures set their text with matplotlib's `usetex`.
- Optional, for the original-code check: MATLAB (R2026a Update 3 used) and Stata (StataNow 19.5 SE used). The MATLAB installation used had, among others, the Statistics and Machine Learning, Econometrics and Optimization toolboxes; which toolboxes the scripts strictly require was not determined.
- Hardware and time of the reference run: Apple silicon laptop, macOS 27.3, one core; `./run_all.sh` took 19 minutes (1,114 s; steps 1 and 2 take 16 of them); `original/run_original.sh` took 2.5 minutes (151 s). Peak memory 0.3 GB.
- No random numbers are drawn. `code/mechanism.py` fixes linear algebra to one thread; elsewhere a different linear-algebra library can move the last digits, which the check below tolerates.

## Instructions

1. Place the inputs in `data/` as in the table above and check them: `python3.13 -I code/verify.py --inputs`.
2. Install the Python packages: `python3.13 -m pip install -r requirements.txt`.
3. From the package root: `./run_all.sh`. It runs the scripts below in order, writes logs to `work/`, rewrites `output/` (except the reference `output/ledger.json` and `output/CHECKSUMS.sha256`, and `output/results/original_code_match.json`, which only step 4 rewrites) and ends with the check, whose verdict it prints and saves in `output/reproduction_report.json`.
4. Optional: `MATLAB=/path/to/matlab STATA=stata-se ./original/run_original.sh` (about 3 minutes), after step 3. It rewrites `output/results/original_code_match.json` from its own run of the MATLAB code, then the ledger, the exhibits and the check.

## The code

| Step | Script | Writes | What it does |
|---|---|---|---|
| 0 | `code/verify.py --inputs` | | input files against their checksums |
| 1 | `code/swlib.py` | `output/results/dating_check.json` | shared library: reads the workbooks as the readers do (as read) and by their own dates (corrected), transforms the data, re-implements the factor model, the counterfactual VAR and the other estimators from the authors' MATLAB; its main program runs the first check of the dating and validates the as-read rebuild against the paper's Figure 3 |
| 2 | `code/core.py` | `output/results/core.json` | the readers, the online Appendix 1, the number of factors, Tables 2 and 3, Figures 15 and 16, the stability test, the toy example; every cell (dating × 3 or 2 factors × stopping rule) |
| 3 | `code/sw_figures.py` | `output/results/sw_figures.json` | Figures 3 and 6–14, as read and corrected, each line compared with the published figure's vector paths |
| 4 | `code/mechanism.py` | `output/results/mechanism.json` | why the stimulus effect moves, robustness of the corrected numbers, the misdated block as a factor, the shift scan, numbers others reuse, other differences between paper and code, a dose-response placebo |
| 5 | `code/start1960.py` | `output/results/start1960.json` | the counterfactual with the pre-COVID sample from 1960, and its stopping-rule sensitivity |
| 6 | `code/april2020.py` | `output/results/april2020.json` | how much of the COVID factor and its loadings is April 2020 |
| 7 | `code/facts.py` | `output/results/facts.json` | counts, settings, dates and simple functions of the results above and of `original_code_match.json` |
| 8 | `code/ledger.py` | `output/ledger_reproduced.json` | every ledger entry read again from the results just written |
| 9 | `code/exhibits.py` | `output/tables/*.tex`, `output/figures/*.pdf`, `output/exhibits_ids.json` | every table and figure, from `output/ledger_reproduced.json` and the results files; no number is typed by hand |
| 10 | `code/series.py` | `output/series/ip_correctly_dated.csv`, `output/series/ip_correctly_dated_list.csv` | the 32 industrial production series that the readers misdate, each value at the date printed in its own workbook, monthly 1959:M1–2024:M11 in the units of the G.17 workbooks (index levels), and their names, descriptions, workbooks and whether they enter the estimation of the factors |
| 11 | `code/verify.py` | `output/reproduction_report.json` | the check described under "How the number audit works" |

Two tools work on the comment's LaTeX sources, which are not part of the package: `code/audit_numbers.py` and `code/audit_whitelist_build.py` (see below). Some keys inside the results files contain `sw_check`, an earlier name of `swlib`.

## Tables, figures and numbers

Every exhibit is written by `code/exhibits.py`; the ledger ids each one prints are listed under its name in `output/exhibits_ids.json`.

| Exhibit (caption in the comment) | File in `output/` | Data drawn from |
|---|---|---|
| Main text: Figure I, Industrial production under the published dating and correctly dated | `figures/fig1_ip.pdf` | `core.json` (A17_toy), workbooks |
| Main text: Table I, Main results, published and correctly dated | `tables/tab1_claims.tex` | ledger |
| Main text: Figure II, The stimulus counterfactual | `figures/fig2_stimulus.pdf` | `core.json` (A13_fig16) |
| Main text: Table II, Loadings on the COVID factor (SW's Table 2) | `tables/tab2_loadings.tex` | ledger |
| Appendix: The twelve reader scripts | `tables/tabA2_readers.tex` | ledger, `core.json` (A1_readers) |
| Appendix: The 32 misdated series | `tables/tabA1_series.tex` | ledger, `core.json` (A1_readers) |
| Appendix: Validation of the rebuild under the published dating | `tables/tabB1_validation.tex` | ledger |
| Appendix: SW's Figure 3 | `figures/figC1_fig3.pdf` | `sw_figures.json` (A3_fig3) |
| Package only, numbers in Appendix C: SW's Figure 6 | `figures/figC2_fig6.pdf` | `sw_figures.json` (A6_fig6) |
| Package only, numbers in Appendix C: SW's Figure 7 | `figures/figC3_fig7.pdf` | `sw_figures.json` (A7_fig7) |
| Package only, numbers in Appendix C: SW's Figure 8 | `figures/figC4_fig8.pdf` | `sw_figures.json` (A8_fig8) |
| Package only, numbers in Appendix C: SW's Figures 9 and 10 | `figures/figC5_fig9_10.pdf` | `sw_figures.json` (A9_fig9, A11_shocks) |
| Package only, numbers in Appendix C: SW's Figure 11 | `figures/figC6_fig11.pdf` | `sw_figures.json` (A12_fig11_13) |
| Package only, numbers in Appendix C: SW's Figures 12 and 13 | `figures/figC7_fig12_13.pdf` | `sw_figures.json` (A12_fig11_13) |
| Package only, numbers in Appendix C: SW's Figure 14 | `figures/figC8_fig14.pdf` | `sw_figures.json` (A14_fig14) |
| Appendix: SW's Table 3, industrial production rows, published and correctly dated | `tables/tabC1_table3.tex` | ledger, `core.json` (A16_table3_fig15) |
| Appendix: SW's stability test of the loadings, published and correctly dated | `tables/tabC2_andrews.tex` | ledger |
| Appendix: Published, rebuilt and correctly dated results, full list | `tables/tabC3_full.tex` | ledger |
| Appendix: The counterfactual across datings, numbers of factors and samples | `tables/tabD1_grid.tex` | ledger |
| Appendix: Shocks and propagation behind the change in the effect on consumption | `tables/tabD2_accounting.tex` | ledger |
| Appendix: Loadings on the COVID factor with April 2020 down-weighted and removed | `tables/tabD3_april.tex` | ledger |
| Appendix: Eigenvalues of the correlation matrix of the 77 series that estimate the factors | `tables/tabE1_eigen.tex` | ledger |
| Appendix: Shift scan of the two industrial production workbooks | `figures/figE1_scan.pdf` | `mechanism.json` (B4_scan) |
| Package only: Misdating the 19 series by other lengths | `tables/tabE2_placebo.tex` | ledger |


### Exhibits that only this package holds

Since 2026-12-20 the online appendix reports in its text how Stock and Watson's Figures 6–14 change and leaves the redrawn figures to this package. Each figure shows the published dating, which reproduces the published lines, next to the correctly dated version:
- `figures/figC2_fig6.pdf`: cross-sectional R² by month over the 128 monthly series, March 2020 to September 2024, with the conventional factors, with the conventional and COVID factors, and their difference, the marginal R² of the COVID factor (their p. 319).
- `figures/figC3_fig7.pdf`: cross-section quantiles of the residuals of the 128 series on the conventional factors and on the conventional and COVID factors (p. 320); correctly dated with three factors.
- `figures/figC4_fig8.pdf`: monthly growth in pre-COVID standard deviations, October 2019 to January 2022, for the eight series of their Figure 8 (p. 321), with the fit of the conventional and COVID factors and of the conventional factors alone; correctly dated with three factors.
- `figures/figC5_fig9_10.pdf`: panel A, the COVID factor and the spread Δln(goods) − w·Δln(services), with the weight w implied by the loadings of each version, projected on the factor over March 2020 to September 2024 (their Figure 9, p. 323, plots a regression fit instead; Appendix F); panel B, the COVID shock of their Figure 10 (p. 325), without the deaths series.
- `figures/figC6_fig11.pdf`: the COVID factor and the three conventional factors, January 2020 to December 2022, with their parts due to the COVID shock (p. 326).
- `figures/figC7_fig12_13.pdf`: the parts due to the COVID shock of the six consumption series that the code of their Figure 12 draws (pp. 327–328; panels C–F differ from the printed labels, Appendix F) and of log employment and the unemployment rate (Figure 13, p. 329).
- `figures/figC8_fig14.pdf`: responses of the employment and consumption factors to the two shocks of a VAR(2) in the first two conventional factors, in the three samples of their Figure 14 (p. 331), scaled by the 1985–2020:M2 shock standard deviations; no error bands.
- `tables/tabE2_placebo.tex`: the first observation of the two industrial production workbooks set later than January 1919 by one to twenty years, which moves all 32 series, 19 of them in factor estimation (single computation). A one-year shift already makes the Bai–Ng criterion select two factors. With three factors the effect on consumption in December 2022 lies between 5.18% and 5.86% at every shift; with two it is 1.38% at one year and negative from five years on. At twenty years the table returns the cells of the published dating.

In-text numbers: `output/number_map.csv` has one row per ledger entry, with where the comment uses it, its value and printed forms, the results file and the path inside it, and the script that writes that file. Published values (numbers read in Stock and Watson's paper) point to the PDF page instead.

## Stock and Watson's own code, with the fix (`original/`)

- `original/fix_first_obs.patch`: the fix, two lines, `First_Obs = [1939 1]` to `[1919 1]` in `Data/IndustrialProduction/IP_Markets_Data.m:11` and `IP_Industries_Data.m:11`. Apply it to a copy of the package: `patch -p1 -d "<copy of ReplicationFiles James Stock>" < original/fix_first_obs.patch`.
- `original/two_factors.patch`: the two-factor cell, `n_fac = 2` at line 10 of `Factor_Model_monthly.m`, `Factor_Model_quarterly.m`, `VAR_Ftilde_CounterFactual.m`, `F1F2_VAR_Split_Sample.m` and `lambda_eos_andrews_test.m` (each re-estimates the model), and `f_eta_resid(:,1:3)` to `(:,1:n_fac)` at `lambda_eos_andrews_test.m:54`, without which that script stops with two factors.
- Helper functions. The package calls 20 functions it does not ship. Fifteen come from Mark Watson's other replication packages and are copied at run time from the user's downloads, after a checksum check (`original/helpers_from_watson.tsv`: file, package, path, SHA-256): `calendar_make`, `smpl`, `smpl_HO`, `transx`, `adjout`, `bw_trend`, `pctile`, `packr`, `lag`, `fixed_to_aa`, `varest`, `figure_to_png`, `rgb` and `factor_estimation_ls` from Maroz, Stock and Watson (2021), and `mtoq` from Stock and Watson (2016). Five are found in no package and were written for this check (`original/helpers/`): `xlsColNum2Str` (Excel column letters; a MATLAB internal of older releases, called by `PCE_Data_RealQuantity_m.m`), `rows` and `cols` (GAUSS-style sizes, called by `andrews_eos.m`), and `var_to_svar` and `var_irf` (recursive identification with unit own impact and the impulse responses, called by `F1F2_VAR_Split_Sample.m`). They were validated through published output: with `xlsColNum2Str` the monthly panel (792 × 128) equals the Python reader's to 6e-15 relative; with `rows` and `cols` the stability test gives the published 5 and 11 rejections and the five named series; with `var_to_svar` and `var_irf` the 84 points of the Figure 14 lines lie within 8.9e-6 of the published paths.
- `original/run_original.sh` builds three copies of the package in `work/original/` (as read; corrected; corrected with two factors), replaces the authors' root folder `/Users/mwatson/Dropbox/BPEA_2025/ReplicationFiles_Final/` by the copy's own path (5 files), creates the output folders the scripts expect, applies the patches, scans every `.m` and `.do` file for system calls, file deletion and network access (`original/scan.py`; it stops on any hit beyond the two known ones below), runs the MATLAB scripts through `original/run_package.m` (one MATLAB process per copy; the scripts run unchanged and their workspace objects are exported at full precision) and the two Stata VAR do-files of Figure 14 (each in its own empty folder, since both write `irf1.irf`), and matches everything with the Python results (`original/check_data.py`, `original/compare.py`). It writes `output/results/original_code_match.json`.
- Not run: `STATA/covid_setup_v1_replication.do`, which deletes files (`erase tmp1.dta`, `erase tmp2.dta`), and `BPEA2025_Figs_1_4_5_v2.do`, which calls it (Table 1 and Figures 1, 4 and 5); and `Peak_Plots.m` (Figure 2), which needs `NBER_Peak_Trough_Dates`, found in no package. The dating slip does not affect these exhibits.
- Result of the reference run, in `output/results/original_code_match.json`: run as shipped, their code reproduces every published number checked (Tables 2 and 3, the stimulus effect of 5.3 percent, the stability test, the Figure 14 shock SDs, the trace R² values, the posted factors), and the Stata logs equal the shipped ones line by line apart from paths and dates. In all three cells, MATLAB and Python agree to 1.0e-12 or better on every object the comment uses. The one exception is the number-of-factors statistics: the Python (`core.json`, A4_nfac) replicates an estimator the package does not ship, and Watson's own `factor_estimation_ls` first re-standardizes the panel, which shifts every Bai and Ng value by 0.0015–0.0016 and the trace R² by at most 5.7e-5, and leaves the selected number of factors (2 as read, 1 corrected) and every printed trace R² unchanged. The comment prints the values of the authors' routine: 24 ledger entries (marked `from_original_code`) are read from this file, among them the eight Bai and Ng values, the three gaps between them and the eight trace R² values. Stata's impulse responses agree with MATLAB and Python to 7e-7, the rounding of the CSV files Stata reads.

## How the number audit works

1. **Ledger.** `output/ledger.json` lists every number the comment prints, once: its value, the forms in which it is printed, where it is used, and its source, a path inside one of the results files above (or, for a value read in Stock and Watson's paper, the PDF page). It is the reference and the code never rewrites it.
2. **Recomputation.** `code/ledger.py` reads every entry again from the results files that steps 1–7 have just written, into `output/ledger_reproduced.json`. The tables are built from this file and the figures from the results files, so every exhibit comes from the code.
3. **Check.** `code/verify.py` compares the two ledgers entry by entry: integers, dates and labels exactly; other numbers within 1e-9 relative; readings of the published figures' vector paths within 1e-5 (see the note below); and, for published values, that one of the printed forms appears on the cited page of the paper. It then compares every table, figure and results file with `output/CHECKSUMS.sha256` from the reference run. The verdict is PASS when every ledger entry passes and every table is identical; figures and results files can differ in bytes on another platform and are reported as such.
4. **The manuscript.** `code/audit_numbers.py paper.tex online_appendix.tex tables/*.tex` reads the comment's LaTeX and matches every number in the text and tables to a ledger entry (rounded half up to the printed decimals), skipping years, page references and dates; labels and settings that are not results (equation numbers, lag lengths, significance levels) sit in a whitelist that `code/audit_whitelist_build.py` builds from explicit rules and prints for review. A number with no ledger entry is reported with its file and line.

One entry is not recomputed: `val.fig16_max_gap_verifier`, a gap measured by a second, independent reading of the PDF during the work, whose code is not part of this package. The two facts about the 2021 package are recomputed only when `data/msw2021/` is present. The 24 entries marked `from_original_code` are read from `output/results/original_code_match.json`: the shipped reference run of the MATLAB code, or the user's own after step 4.

**Note on the paper's PDF.** The reference values of the readings of the published figures were measured on a re-saved copy of the Brookings PDF: same pages, same drawings, with path coordinates that differ from the Brookings file in the last digits of single precision on a few pages. With the Brookings file the path readings in the results files move by at most 2.6e-5 (on the lower panel of Figure 3, whose axis spans 80 units), three ledger entries move by at most 1.1e-6, and no printed number or exhibit changes. `code/sw_figures.py` pairs axis labels with tick marks by the label's vertical centre, which gives identical axis maps in both files.

## Reference run

On 2026-12-20, a fresh copy of this package, with the inputs placed as above (Brookings' `ReplicationFiles.zip` unzipped, the Brookings PDF, both optional packages) and every output that `./run_all.sh` writes deleted first, gave the following. `./run_all.sh` ran its steps in 1,094 s; `original/run_original.sh` was last run on 2026-12-19 (151 s), and its results file is unchanged. `code/verify.py` then reported 903 of the 904 ledger entries reproduced: 817 recomputed (708 within 1e-9, 101 exactly, and 8 readings of the published figures within 1e-5, of which 3 moved, by at most 1.1e-6; 24 of the 817 read from the run of the MATLAB code) and 86 published values found on their cited pages; the one entry not recomputed is `val.fig16_max_gap_verifier`. The 11 figures, 8 results files, 2 series files, nine of the 13 tables and every other file listed in `output/CHECKSUMS.sha256` (38 files) were byte-identical to the reference of the package's earlier version. The other four tables, which the online appendix of 2026-12-20 shortens (`tabB1_validation.tex`, `tabC3_full.tex`, `tabD1_grid.tex`, `tabD2_accounting.tex`), and `output/exhibits_ids.json` were checked against the appendix's tables and enter the reference from this run; with them, `code/verify.py` reports PASS (`output/reproduction_report.json`). The tables and figures are those of the comment and its online appendix, with the eight exhibits that only this package holds; the tables differ from the comment's only in their first line, which names this package's driver.

## License

The code (`code/`, `original/` and `run_all.sh`) is released under the MIT License (`LICENSE`). Everything else written for this package (this README and `output/`) is released under the Creative Commons Attribution 4.0 International License (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/. The inputs are not part of the package and keep their providers' terms (see "Data availability and provenance").

## References

Maroz, Danila, James H. Stock, and Mark W. Watson. 2021. "Comovement of Economic Activity During the Covid Recession." Working paper, December 2021.

Stock, James H., and Mark W. Watson. 2016. "Dynamic Factor Models, Factor-Augmented Vector Autoregressions, and Structural Vector Autoregressions in Macroeconomics." In *Handbook of Macroeconomics*, vol. 2A, edited by John B. Taylor and Harald Uhlig, 415–525. Elsevier.

Stock, James H., and Mark W. Watson. 2025. "Recovering from COVID." *Brookings Papers on Economic Activity*, Spring 2025: 297–346.
