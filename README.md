# Who Pays First? Tenure Choice, Lease Repricing, and the Price–Rent Disconnect in Australia

Replication package for the paper *Who Pays First? Tenure Choice, Lease
Repricing, and the Price–Rent Disconnect in Australia* (December 2026 version,
v47).

The paper asks where the gap between dwelling prices and CPI rents opens after
investor loan commitments grow faster than controls predict. It builds indices
of rents on new leases from rental-bond records for Sydney, Melbourne, Brisbane
and Adelaide, and traces dwelling prices, new-lease rents and CPI rents with
panel local projections. It estimates a model of a city housing market, with
collateral-constrained investors, gradual price adjustment, tenure switching,
construction lags and staggered leases, by matching its impulse responses to
five-city projections. It then refits the model on the four cities and tests
its prediction for new-lease rents, which the fit does not use.

## v59 (22 December 2026): baseline repricing rate 0.14

The paper submitted to Real Estate Economics (v59, "New-Lease Rent Indices and
the Price–Rent Gap in Australia") fixes the model's lease-repricing rate at
ω = 0.14, the midpoint of the 12 to 15 percent a quarter implied by tenancy
data. The R pipeline still fits the model at ω = 0.35, the rate from the
dynamic CPI-rent equation, which the paper reports for comparison. The v59
results at 0.14 come from three Python scripts, run after
`Rscript run_all.R --bootstrap`:

```sh
export OPENBLAS_NUM_THREADS=1
python analysis/five_city_omega.py . results/omega014 --omega 0.14 --workers 4   # Table 4, Figure 4
python analysis/run_omega_variants.py . results/omega014 --omega 0.14 --draws 399 --workers 4  # Table 6, 0.14 row
python analysis/s9_checks.py . results/omega014 --omega 0.14 --workers 4         # Online Appendix S9, Figure S9.1
```

| v59 | File in `results/omega014/` |
|---|---|
| Table 4 (estimates, distances) | `five_city_fit_omega_0.14.csv`; intervals from `five_city_bootstrap_omega014.csv` (the 399 stored bootstrap targets refitted at 0.14) |
| Figure 4 | `fig_model_fit.png` |
| Table 6, row 0.14 | `matched_prediction_omega_0.14.csv`, `fit_four_city_omega_0.14.csv`, `benchmark_bootstrap_omega_0.14.csv` |
| Online Appendix S9.1, construction lag and stock decay | `construction_omega_0.14.csv` |
| Online Appendix S9.2, purchase volumes | `purchase_sensitivity_omega_0.14.csv` |
| Online Appendix S9.3, Figure S9.1 | `model_profile_omega_0.14.csv`, `model_profile_over_omega.csv`, `fig_model_profile.png`; Monte Carlo in `small_sample_omega_0.14.csv` |

`s9_checks.py` ports the checks of `04_model_matching.R`, `04d_purchase_volumes.R`,
`04b_identification.R` and `05c_small_sample.R` to Python. Run with
`--omega 0.35258101181179535`, it reproduces the R results at the old baseline;
its Monte Carlo holds ω fixed rather than using each draw's estimate. The rest
of this README describes the v47 layout and its table numbers.

## Quick start

From the repository root:

```sh
Rscript run_all.R               # every R stage except the bootstrap (about 20 minutes)
Rscript run_all.R --bootstrap   # also the bootstrap and the Monte Carlo (about an hour)
Rscript analysis/run_rent_forecasts.R . results  # v54 Table 1
pip install -r analysis/requirements.txt
sh analysis/run_all.sh          # every Python script (about five minutes on four cores)
```

The R stages produce the five-city results and most of Online Appendix S2. The
Python scripts in `analysis/` produce the four-city results of Section 5,
Section 6.4 and Online Appendices S2, S3 and S5, the APRA instruments, and the
growth figures in the Introduction; they read the outputs of the R stages, so
run them afterwards. [`analysis/README.md`](analysis/README.md) describes them.

From the R console, with the repository root as the working directory:

```r
system2(file.path(R.home("bin"), "Rscript"), c("run_all.R", "--bootstrap"))
```

`run_all.R` first checks the raw inputs (`verify_raw.R`), then runs the stages
below in order. It writes a log of the run to `logs/`, with `sessionInfo()`, a
checksum for every script, and each stage's output and warnings.

The bootstrap saves each chunk of 30 draws as it finishes, so an interrupted run
resumes where it stopped. Each draw sets its own seed, so the number of cores
does not change the results. On Windows, six chunks run side by side, each in
its own R process. On macOS and Linux, each chunk forks across all cores. The
times above are for a six-core laptop.

`output/` is not in the repository; a full run rebuilds it.

The rents on new leases in `clean_rev/new_lease_rents.csv` are in the
repository, so `run_all.R` runs `02f_new_lease_tests.R`, and the Python scripts
run, with no further downloads. Rebuilding that file with
`01b_new_lease_rents.R` needs the state bond reports in `raw_rev/`, which the
repository does not hold (see "Rents on new leases" under Data). Without them,
`run_all.R` skips `01b`.

The dependency-tracked alternative, `targets::tar_make()`, runs stages 01 to 04b
except `01b`, `02f` and `03g`. It does not run `04d`, the bootstrap, the Monte
Carlo, `04c`, `06` or the Python scripts.

## Pipeline

Several stages also write results that the November 2026 version reported and
the December version does not. Script headers and `STRUCTURE.md` still use the
November numbering; the tables here use the December numbering.

| Stage | Script | What it produces |
|---|---|---|
| 1 | `01_build_panel.R` | Analysis panel `clean/panel_combined.{rds,csv}` |
| 1b | `01b_new_lease_rents.R` | Indices of rents on new leases for Sydney, Melbourne, Brisbane and Adelaide, `clean_rev/new_lease_rents.csv` (needs `raw_rev/`) |
| 2 | `02_estimate.R` | Table 2, columns 1–2; Table S4.1; most checks in Online Appendix S6 |
| 2a | `02a_migration_granularity.R` | Migration-disaggregation checks (Online Appendix S6) |
| 2c | `02c_sa_additions.R` | Table 3 (price momentum), the dynamic rent equation (Table 2, column 3, and ω), five-city local projections (Figure 2, Figure S6.1), the predictive tests in Online Appendix S4, owner-occupier credit and the pre-splice sample (Online Appendix S6) |
| 2d | `02d_sa_tables.R` | Tables S1.1–S1.2, Table S6.1 and the autocorrelations in Section 4.3, stacked slope tests, seasonal-adjustment checks, Sydney and city-by-city changes, cash-rate interaction |
| 2f | `02f_new_lease_tests.R` | Rents on new leases against the model: Tables S2.2–S2.3 and Figure S2.1 (Online Appendix S2) |
| 3 | `03_figures.R` | Figure A.1 (`fig_transmission.pdf`) |
| 3f | `03f_missing_figures.R` | APRA-instrumented local projections and the correlation-restriction test: Table S5.1 |
| 3g | `03g_cr_endpoints.R` | MCUB valid-range endpoints, a check on Table S5.1 (needs `ivcrtest`) |
| 4 | `04_model_matching.R` | Model estimates (Table 4) and fit (Figure 3), construction lags (Online Appendix S7.1), state dependence (S7.4) |
| 4b | `04b_identification.R` | Profiles of the matching distance (Figure S7.1, Online Appendix S7.3) |
| 4d | `04d_purchase_volumes.R` | Investor purchase volumes: Table S7.1, and investor loan numbers against the non-price part of commitments, 2019–2025 (Online Appendix S7.2) |
| 5 | `05_bootstrap.R` | Block bootstrap of the model: 399 draws with blocks of eight quarters and 120 each with blocks of four and twelve, saved in 22 chunks |
| 5c | `05c_small_sample.R` | Recentred-bootstrap Monte Carlo of the estimator's small-sample behaviour (Online Appendix S7.3) |
| 5b | `05b_bootstrap_summary.R` | Block-bootstrap intervals for Table 4 and the bands in Figure 3 |
| 4c | `04c_inflation.R` | Credit conditions and measured inflation (not in the December version) |
| 6 | `06_paper_figures.R` | Redraws Figures 2, 3, S6.1 and S7.1 in one style, at the size each prints |
| Python | `analysis/run_matched_validation.py` | Four-city projections in the common-control design (Figure 1, Section 5, Online Appendix S3) and the held-out test (Section 6.4, Table 5) |
| Python | `analysis/run_sensitivity.py` | Subsets of innovations and controls over the projection window (Tables S3.1–S3.2), Sydney's hedonic index (Table S2.5) |
| Python | `analysis/plot_matched_validation.py` | Figure 1 |
| Python | `analysis/run_omega_variants.py`, `analysis/plot_omega_variants.py` | The held-out test with ω estimated or fixed at 0.35 or 0.16: Table S2.4, Figure S2.2, the bootstrap interval for ω in Online Appendix S2 |
| Python | `analysis/intro_growth_figures.py` | Growth of prices, CPI rents, wages and new-lease rents in the Introduction (printed) |
| Python | `analysis/apra/` | APRA-instrumented projections for the three reported instrument sets (three measures, national timing, exposure), with new-lease rents, the checks of the main set, the exposure event study and the pre-trend placebo: Tables S5.1–S5.2, Online Appendix S5, Section 4.3 |
| Python | `analysis/terminal_date_check.py` | The terminal-date check in Sections 6.2 and 6.4: responses with the model solved to quarter 400 instead of 200, at the point estimates and in the 399 five-city bootstrap draws, and all 399 draws re-estimated with each date |

These R scripts are not in `run_all.R`. Run each from the repository root after
`run_all.R --bootstrap`, in this order; each header lists what it reads and
writes.

| Stage | Script | What it produces |
|---|---|---|
| 1c | `01c_sydney_bond_index.R` | Mix-adjusted Sydney indices from individual NSW bond records: `clean_rev/new_lease_rents_syd_{strat,hedonic}.csv` and `output/sydney_bond/` (Table S2.5). Needs the records in `raw_rev/nsw/bonds/` |
| 1d | `01d_sydney_bond_plots.R` | Exploratory figures for the Sydney check (not in the paper) |
| 2g | `02g_pandemic_window_tests.R` | Rent responses for subsets of lending innovations around the pandemic (Table S3.1) |
| 2h | `02h_window_tightness.R` | Responses with controls for rental tightness over the projection window, four and five cities (Table S3.2) |
| 4e | `04e_window_matching.R` | The model estimated on targets with window controls (Table S3.3); `04_model_matching.R` takes `LP_FILE`, `OUT_TAG` and `FIX_CHI` for this |
| 4e | `04e_chi_check.R` | Refits the window versions with the supply response fixed at zero (Table S3.3) |

Stage 4d re-estimates the model under 13 assumptions about investor purchases,
which takes about five minutes.

Stages 5, 5c and 5b run only with `--bootstrap`. Stage 5c runs before 5b because
it sources `04_model_matching.R`, which redraws Figure 3 without bands. Stage
4c reads the block-8 bootstrap draws, so it runs after them, or in a later run
that finds a full set in `output/`. Stage 6 runs last, because earlier stages
write older versions of its figures.

Outputs of the R stages go to `output/`. Each script's header lists the files
it writes. The Python scripts write to the folder they are given; `results/`
holds the files the paper uses.

## Where each result comes from

| Paper | File |
|---|---|
| Table 1, Forecasting CPI Rents | `results/table1_panel_a.csv`, `results/table1_panel_b.csv` and `results/table1_pooled_forecasts.csv` |
| Figure 1, Four-City Results | `results/full_block8.csv`; figure drawn by `analysis/plot_matched_validation.py` |
| Table 2 | `output/est_rent.txt`, `output/est_rent_mg.txt` (columns 1–2); `output/sa_B_rent.txt`, `output/sa_B_omega.csv` (column 3 and Panel B) |
| Table 3 | `output/sa_A_price.txt` |
| Figure 2 | `output/sa_C_lp.csv`, `output/fig_lp_irf_adjusted.png` |
| Table 4, Figure 3 | `output/model_estimates.csv`, `output/model_fit.csv`, `output/boot_summary.csv`, `output/fig_model_fit.png` |
| Table 5, Predicting four-city new-lease rents | Reported repricing grid commands in [the analysis guide](analysis/README.md#table-5-in-v54) |
| Introduction, growth figures | printed by `analysis/intro_growth_figures.py` |
| Section 4.3, instrumented responses | `results/instrument_search/ext_lpiv.csv`, `results/instrument_search/common3.csv`, `results/apra/common_results.csv` |
| Figure A.1 | TikZ code in `manuscript/Rental_disconnect47.tex` (`03_figures.R` draws an earlier version, `output/fig_transmission.pdf`) |
| Tables S1.1–S1.2 | `output/sa2_S8_summary.txt` (`table1`, `table2`) |
| Tables S2.2–S2.3, Figure S2.1 | `output/new_lease_tests.txt`, `output/new_lease_lp.csv`, `output/new_lease_boot.csv`, `output/fig_new_lease_lp.png`; the index itself in `clean_rev/new_lease_rents.csv` |
| Table S2.4, Figure S2.2 | `results/matched_prediction_omega_{est,0.35,0.16}.csv`, `results/fit_four_city_omega_*.csv`; figure drawn by `analysis/plot_omega_variants.py` |
| ω and its bootstrap interval in Online Appendix S2 | `results/benchmark_bootstrap_omega_est.csv` |
| Table S2.5 | Upper panel: `output/sydney_bond/sydney_bond_checks.txt`, `sydney_bond_index.csv` (01c). Lower panel: `results/own_hedonic.csv`, `results/common_hedonic.csv` |
| Table S3.1 | `results/outcome_specific_pandemic.csv`; also `output/pandemic_tests.txt` (02g) |
| Table S3.2 | Upper panel: `results/own_window.csv`, `results/own_window_changes.csv`. Lower panel: `output/window_tightness_5city.csv` and `window_tightness.txt` (02h) |
| Online Appendix S3, common-control paragraph | `results/full_block8.csv`, `results/full_block12.csv`, `results/pre2020_block8.csv`, `results/common_window.csv` |
| Table S3.3 | `output/window_matching_summary.txt`, `output/window_matching_comparison.csv`, `output/window_chi_check.csv` (04e) |
| Table S4.1 and the tests in Online Appendix S4 | `output/est_price_divergence*.txt`, `output/est_rent_divergence*.txt`; stacked test in `output/sa2_S1_stacked.txt`; predictive tests in `output/sa_D_channel.txt` |
| Table S5.1, three APRA measures as instruments | `results/instrument_search/ext_lpiv.csv` (`Three APRA measures`) |
| Table S5.2, single instruments and the correlation-restriction test | `output/lpiv_apra.csv`, `output/cr_valid_ranges.csv`, `output/cr_mcub_endpoints.csv`; new-lease rows in `results/apra/lpiv_results.csv` |
| Online Appendix S5, exposure paired with the other measures | `results/instrument_search/ext_lpiv.csv` (specs starting `Exposure x`, except the interest-only cap) |
| Online Appendix S5, instrumented gap, checks, event study | `results/instrument_search/common3.csv`, `results/instrument_search/ext_variants.csv`, `results/apra/event_results.csv`; the pre-trend placebo is printed by `analysis/apra/placebo.py` |
| Sections 6.2 and 6.4, terminal-date check | `results/terminal_date_check.csv`, `results/terminal_date_intervals.csv` |
| Online Appendix S6 | `output/sa2_S4`–`sa2_S7`, `output/sa_F_oo.txt`, `output/sa_H_presplice.txt`, `output/robust_*.txt`, `output/alt_price_spline.txt`, `output/mech_*.txt`, `output/nlin_*.txt` |
| Figure S6.1 | `output/sa_C_lp.csv`, `output/fig_lp_postimpact.png` |
| Table S6.1, and the autocorrelations in Section 4.3 | `output/sa2_S9_unitroot.txt` |
| Online Appendix S7.1, construction lags | `output/model_profile_J.csv` |
| Table S7.1 (Online Appendix S7.2) | `output/table_purchase_volumes.tex`, `output/purchase_sensitivity.csv`, `output/purchase_paths.csv`, `output/purchase_volumes.txt` |
| Online Appendix S7.3, Figure S7.1 | `output/model_ident.txt`, `output/model_profile.csv`, `output/model_profile_omega.csv`, `output/fig_model_profile.png`; Monte Carlo in `output/model_small_sample.txt` |
| Online Appendix S7.4 | `output/model_state_dependence.csv` |

The files for Figures 2, 3, S6.1 and S7.1 are the versions that
`06_paper_figures.R` draws last.

Tables S5.1–S5.2 combine R and Python results and are typeset by hand. The
October 2026 pipeline drew the APRA table with `03e_cr_table_figure.R` (branch
`revision-pipeline-oct2026`), which this pipeline does not use.

## Requirements

R (≥ 4.1) with `dplyr`, `tidyr`, `readr`, `readxl`, `zoo`, `purrr`, `plm`,
`lmtest`, `sandwich`, `car`, `splines`, `ggplot2` and `parallel` (base R).
Python 3.10 or later with NumPy, SciPy, pandas and Matplotlib for `analysis/`,
and `pyreadr` for `analysis/terminal_date_check.py` (`analysis/requirements.txt`).

The November 2026 results came from R 4.5.2 on Windows 11. A full run with
R 4.5.3 on Linux (6 November 2026), bootstrap included, reproduced every table
that the December version keeps from the November version, with one small
exception. The data pin down κ and η only weakly (the ridge in Figure S7.1),
so a few Monte Carlo estimates stop at different points on the ridge on
different platforms. On Linux, 90 percent of the Monte Carlo estimates of κ
lie between 0.02 and 0.68, against 0.03 to 0.66 in Online Appendix S7.3.

On 10 December 2026, stages 01, 02c, 02f and 04 with R 4.3.3 on Linux, and the
Python scripts, reproduced Tables S2.2–S2.3 and the four-city results with the
version 7 index of rents on new leases. `analysis/README.md` lists what that
check covered. On 11 December 2026, `sh analysis/run_all.sh` with Python 3.13
reproduced every file in `results/` to rounding error, except that 12 to 18 of
the 399 bootstrap refits of the model stop at different points on the κ–η
ridge; the percentiles do not change.

Optional:
- `ivcrtest` for `03g_cr_endpoints.R`:
  `remotes::install_github("Ainura-tur/ivcrtest")`. Without it, `run_all.R`
  skips that stage; the endpoints it computes are already recorded in
  `03f_missing_figures.R`.
- `fixest` for the shift-share (Bartik) IV in section 5 of `02_estimate.R`. The
  paper no longer reports that IV, and the stage skips it when `fixest` is absent.
- `pco` for the panel cointegration checks in `02_estimate.R`. Without it, the
  stage falls back to group-mean residual ADF tests.
- `pdftools` for `01b_new_lease_rents.R` to read the DCJ report PDFs, which it
  uses only as a check on DCJ's time series.
- `jsonlite` and `curl` for `fetch_rent_reports.R`.
- `targets` for the dependency-tracked pipeline.

The panel titles of Figure S7.1 use Greek letters, which need R in a UTF-8
locale (Windows R 4.2 or later, and most macOS and Linux set-ups).

## Layout

```
00_setup.R                     shared constants, paths, helpers, Driscoll–Kraay SE
01_build_panel.R ... 06_paper_figures.R   R pipeline stages (table above)
run_all.R   / _targets.R       two entry points (see Quick start)
verify_raw.R                   pre-run check that raw/ holds the expected inputs
R/functions.R                  stage wrappers for the targets pipeline
R/fast_solver.R                faster model solver for 04d, checked against 04's
analysis/                      Python scripts for the four-city results (analysis/README.md)
results/                       the files those scripts write, as used in the paper
                               (results/apra/ and results/instrument_search/ for analysis/apra/)
fetch_rent_reports.R           downloads the SA bond workbooks and NSW report PDFs into raw_rev/
plot_migration_composition.R   standalone diagnostic (not in the master run)
check_integration_plots.R      standalone diagnostic (not in the master run)
manuscript/                    LaTeX source of the December 2026 version (v47: main paper and
                               online appendix), bibliography, cross-reference files and figures
raw/                           input data; see raw/README.md for sources and licences
raw_rev/                       state bond reports for 01b (not in the repository; see Data)
clean_rev/                     rents on new leases from 01b; only new_lease_rents.csv is
                               committed (sources and licences in clean_rev/README.md)
clean/  output/  logs/         regenerated by the pipeline (git-ignored)
```

## Data notes

- **Credit.** Every estimate in the paper uses seasonally adjusted investor
  loan commitments (`inv_commit_sa`, ABS Lending Indicators). The original
  series (`inv_commit`) is kept for the checks that compare the two.
- **Dating.** Net migration, dwelling completions and the wage price index are
  dated by the quarter they describe. The legacy file `raw/panel_main.csv` held
  all three one quarter early. `01_build_panel.R` replaces them with the ABS
  releases (3101.0, 8752.0 and 6345.0), matched by series ID.
- **Rents on new leases.** `01b_new_lease_rents.R` chains quarterly changes in
  median rents of new bonds within fixed cells of dwelling type and bedrooms,
  weighted by each cell's share of new bonds. It removes each city's mean
  change by quarter of the year. For Sydney it takes those means separately
  before and from September 2017, because DCJ's rent tables, used from then,
  are far more seasonal than its earlier time series (version 7, December
  2026). The indices enter Section 5, Section 6.4 and Online Appendices S2 and
  S3. Perth has no published bond medians.

## Data

Raw inputs come from the Australian Bureau of Statistics (ABS), the Reserve Bank
of Australia (RBA), and the Bank for International Settlements (BIS). All three
permit reproduction with attribution, so the files are included here under their
respective source terms. **The repository code is MIT-licensed
([`LICENSE`](LICENSE)); the raw data is not — each data file retains its source's
licence.** Full per-file sourcing, series IDs, and attribution are in
[`raw/README.md`](raw/README.md).

If you re-download fresher data, only a few constants change; see "Refreshing
data next quarter" in `STRUCTURE.md`.

### Rents on new leases

The four-city results and Online Appendix S2 use median rents of new bonds,
which four state agencies publish. The repository includes the index that
`01b_new_lease_rents.R` builds from them, `clean_rev/new_lease_rents.csv`;
[`clean_rev/README.md`](clean_rev/README.md) gives its sources, licences and
attribution. The reports themselves are not in the repository (about 180 MB).
To rebuild the index, save them under `raw_rev/` with the names as downloaded;
`01b_new_lease_rents.R` lists what it reads in its header.

| Folder | Source |
|---|---|
| `raw_rev/nsw/dcj_xlsx/` | NSW Department of Communities and Justice, [Rent and Sales Report](https://dcj.nsw.gov.au/about-us/families-and-communities-statistics/housing-rent-and-sales/rent-and-sales-report.html) and [previous reports](https://dcj.nsw.gov.au/about-us/families-and-communities-statistics/housing-rent-and-sales/previous-rent-and-sales-reports.html): the rent tables from June 2017 (issue 120) on, and the time series "Rents, Trend March 1990 - June 2017, Metropolitan LGAs" |
| `raw_rev/nsw/dcj_pdf/` | Optional: the DCJ report PDFs for March 2008 to March 2017, a check on the time series (`Rscript fetch_rent_reports.R nsw`) |
| `raw_rev/vic/` | Homes Victoria, [Rental Report - Quarterly: Quarterly Median Rents by LGA](https://discover.data.vic.gov.au/dataset/rental-report-quarterly-quarterly-median-rents-by-lga) (DataVic); optionally the Rental Report tables with the Metropolitan Rent Index, as a check |
| `raw_rev/qld/` | Queensland Residential Tenancies Authority, [median rents quarterly data](https://www.rta.qld.gov.au/forms-resources/rta-quarterly-data/median-rents-quarterly-data) |
| `raw_rev/sa/` | South Australian Housing Trust, [Private Rent Report](https://data.sa.gov.au/data/dataset/private-rent-report), one workbook per quarter (`Rscript fetch_rent_reports.R sa`) |

All four agencies publish these data under Creative Commons Attribution
licences: CC BY 4.0, except CC BY 3.0 Australia for the Queensland RTA.

The check of Sydney's index in Online Appendix S2 uses individual rental bond
lodgement records from NSW Fair Trading. Those from 2021 onward are published
under a Creative Commons Attribution licence; those for 2016 to 2020 were
released to the authors under the Government Information (Public Access) Act
2009 (application 26/52455). The repository holds the code
(`01c_sydney_bond_index.R`) and the resulting hedonic index
(`clean_rev/new_lease_rents_syd_hedonic.csv`), but not the records, which are
available from NSW Fair Trading. To rebuild the index, save them in
`raw_rev/nsw/bonds/` as `RentalBond_Lodgements_Year_YYYY.xlsx`.

## Citation

If you use this code or build on the analysis, please cite the paper (citation
to be added on publication) and attribute the data sources as set out in
`raw/README.md`.

## Licence

Code: MIT (see [`LICENSE`](LICENSE)). Data: see [`raw/README.md`](raw/README.md).
