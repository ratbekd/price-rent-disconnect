# Four-city analysis for v54

These scripts produce the four-city results of the December 2026 version of
the paper: Figure 1, the forecasts in Table 1, the held-out test in Table 5,
and parts of Online Appendices S2 and S3. They read the analysis
panel, the index of rents on new leases and outputs of the R stages, so run
the R pipeline first, at least stages 01, 02c, 02f and 04.

Requirements: Python 3.10 or later with NumPy, SciPy, pandas and Matplotlib,
and `pyreadr` for `terminal_date_check.py` (`pip install -r analysis/requirements.txt`).

`sh analysis/run_all.sh` runs the Python analyses listed in the script. It writes over the files in `results/`, so `git diff`
shows any change.

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python analysis/run_matched_validation.py . results --draws 399 --workers 7
OPENBLAS_NUM_THREADS=1 python analysis/run_sensitivity.py . results
python analysis/plot_matched_validation.py results/full_block8.csv output/fig_common_control.pdf
```

`results/` holds the files these commands write, as used in the paper. The
first command takes hours on a few cores, because it refits the model on 399
bootstrap draws; the other two take about a minute.

## Table 1 in v54

From the repository root, build `clean/panel_combined.csv` with the R
stages. If only Table 1 is needed, run `Rscript 01_build_panel.R`.
Then run:

```sh
Rscript analysis/run_rent_forecasts.R . results
```

The script reads `clean_rev/table1_rent_index_v54.csv`, which preserves
the agreed-rent index series used for the forecasts in v54. Training
observations enter the expanding sample only after their four-quarter
targets have been realised. `results/table1_panel_a.csv` gives the
forecast RMSE ratios and one-sided Clark–West p-values. The four-city
p-value uses the mean adjusted loss differential within each target
quarter before applying the four-lag Newey–West covariance.
`results/table1_panel_b.csv` gives the in-sample coefficients and
t-statistics, with four-lag Newey–West or Driscoll–Kraay HC0 standard
errors. `results/table1_pooled_forecasts.csv` gives the pooled model
comparison in the table note.

## Table 5 in v54

After generating the R estimation targets, run the existing held-out
fit over the rates reported in Table 5:

```sh
export OPENBLAS_NUM_THREADS=1
for omega in 0.07 0.10 0.16 0.25 0.29 0.35 est; do
  python analysis/run_omega_variants.py . results --omega "$omega" --draws 399 --workers 4
done
```

`est` re-estimates the repricing rate from the dynamic CPI-rent equation
and gives the table's 0.63 row after rounding. For each rate,
`results/matched_prediction_omega_*.csv` gives `new_predicted` at
horizons 4, 8 and 12. The `error_lo` and `error_hi` columns give the
pointwise band, and `simultaneous_lo` and `simultaneous_hi` give the
simultaneous band across horizons. The detailed estimated-rate
intervals appear in Online Appendix Table S2.4.

## What the scripts do

`run_matched_validation.py` first checks the archive. It recomputes the
outcome-specific projections and compares them with `output/new_lease_lp.csv`
from `02f`, all 39 estimates and their Driscoll–Kraay standard errors. It also
recomputes the model's fitted paths and the minimum distance of 11.394698 from
`output/model_estimates.csv`, `output/model_fit.csv`, `output/sa_B_omega.csv`
and `output/sa_C_lp.csv`. The minimum-distance solver uses the model
equations, calibration, parameter bounds and inverse-variance weights of
`04_model_matching.R`, a bounded least-squares optimiser with multiple starts,
and a fast linear-system solution that it checks against a dense solve.

It then estimates the four-city projections in the common-control design:
the same city-quarters at each horizon, four lagged growth rates of each of
the three outcomes, and the credit, cash-rate and tightness controls of the
five-city projections. Lending is scaled by its standard deviation over the
five-city panel, 0.101295988 log points. The two gaps, prices minus new-lease
rents and new-lease rents minus CPI rents, are differences of response
coefficients, and the joint 90 percent sup-t band covers all 26 gap-by-horizon
contrasts. The eight-quarter and twelve-quarter bootstrap sequences are
distinct, and each has 399 successful draws. Four of the 399 pre-2020
resamples are rank deficient, so the pre-2020 bands use the other 395.

The held-out test fits the model to the common-control responses of prices,
CPI rents and commitments, and leaves the new-lease response out of the
objective. The shared controls include lagged new-lease growth. The
lease-repricing rate (ω) comes from the dynamic CPI-rent equation on the
horizon-zero origins. Each of the 399 paired resamples uses the same origin
quarters for the fitted model and the observed new-lease response, with the
full-sample inverse-variance weights held fixed. The estimate of ω is
constrained to (0, 1] and reaches one in 16 draws.

`run_sensitivity.py` re-estimates the outcome-specific projections on
subsets of the lending innovations, adds controls for tightness, migration
and the cash rate over the projection window in both designs, and repeats
the projections with Sydney's hedonic index of new-lease rents.

`plot_matched_validation.py` draws Figure 1 from `results/full_block8.csv`.

## Where the results appear in the paper

| File in `results/` | Paper |
|---|---|
| `full_block8.csv` | Figure 1, Section 5, and the common-control paragraph of Online Appendix S3 |
| `full_block12.csv` | Online Appendix S3, bands with twelve-quarter blocks |
| `pre2020_block8.csv` | Online Appendix S3, windows ending by 2019 |
| `matched_estimates.csv`, `matched_prediction.csv`, `benchmark_bootstrap.csv` | Section 6.4, Table 5 (estimated rate) and the intervals in Table S2.4 |
| `outcome_specific_pandemic.csv` | Table S3.1 |
| `own_window.csv`, `own_window_changes.csv` | Table S3.2, upper panel, and the text of Online Appendix S3 |
| `common_window.csv`, `common_window_changes.csv` | Online Appendix S3, common-control paragraph |
| `own_hedonic.csv`, `common_hedonic.csv` | Table S2.4, lower panel, and Section 4.1 |

## Checks

On 10 December 2026, with the repository's panel and index of rents on new
leases (`01b` version 7), R 4.3.3 and Python 3.13 on Linux, these scripts
reproduced every file in `results/` to within 1e-15, except three groups:
- `benchmark_bootstrap.csv` and the bootstrap columns of
  `matched_estimates.csv` and `matched_prediction.csv`, which were not rerun.
  The point estimates and the prediction matched to within 1e-9.
- `own_hedonic.csv` and `common_hedonic.csv`, whose input is not in the
  repository (see below).

## Not yet in the repository

- `clean_rev/new_lease_rents_syd_hedonic.csv`, Sydney's hedonic index of
  rents on new bonds, and the code that builds it from NSW Fair Trading's
  rental bond lodgement records. Without the file, `run_sensitivity.py` skips
  the hedonic check. The upper panel of Table S2.4 and the postcode comparison
  in Online Appendix S2 also come from those records.
- The held-out test with ω held at 0.35 and 0.16 (the other rows of
  Table S2.1, and Figure S2.2).
- The five-city projections with controls over the window and the model
  re-estimated on them (the lower panel of Table S3.2, and Table S3.3).

## Added for the v47 version (11 December 2026)

`run_omega_variants.py` repeats the held-out test with the repricing rate ω
estimated (0.63) or fixed at 0.35 or 0.16. It imports
`run_matched_validation.py` and reuses its bootstrap seed, so the resampled
quarters match. It writes `fit_four_city_omega_*.csv`,
`matched_prediction_omega_*.csv` and `benchmark_bootstrap_omega_*.csv`
(Table S2.4 and the bootstrap interval for ω in Online Appendix S2).
`plot_omega_variants.py` draws Figure S2.2 from them.

`intro_growth_figures.py` prints the growth of dwelling prices, CPI rents,
wages and new-lease rents quoted in the Introduction, from
`output/panel_combined.csv` and `clean_rev/new_lease_rents.csv`.

`apra/` holds the APRA instruments, with city fixed effects, four lags of
lending growth and of the outcome, lagged tightness and the lagged change in
the cash rate, and Driscoll–Kraay errors with four lags. `data.py` builds the
panel from `output/panel_combined.csv`, `raw/ABS_LEND_HOUSING*.csv` and
`clean_rev/new_lease_rents.csv`; `est.py` and `est2.py` hold the estimators;
`paths.py` sets the repository root and the output folders.

| Script | Writes | Use in the paper |
|---|---|---|
| `lpiv.py` | `results/apra/lpiv_results.csv` | A port of `03f_missing_figures.R` that reproduces `output/lpiv_apra.csv` exactly and adds new-lease rents (Table S5.2) |
| `common.py` | `results/apra/common_results.csv` | Instrumented four-city common-control responses and gaps (Online Appendix S5) |
| `event.py` | `results/apra/event_results.csv` | Exposure event study around 2014Q4 and 2017Q1; strong pre-trends |
| `ext.py` | `results/instrument_search/ext_lpiv.csv` | The three reported instrument sets: the investor benchmark, interest-only cap and 2021 buffer as three instruments (Table S5.1), national timing (Table S5.2, Panel A) and exposure × interest-only cap (Panel B); also the exploratory exposure pairings cited in S5 |
| `ext2.py` | `results/instrument_search/ext_variants.csv` | Checks of the three-measure set: without the 2021 buffer, without Sydney, the buffer alone |
| `common3.py` | `results/instrument_search/common3.csv` | Specification C in the four-city common-control design, with Hansen's J |
| `placebo.py` | printed | Do changes in the measures predict lending and price growth over the previous year? |

On 11 December 2026 a full run of `run_all.sh` (Python 3.13, NumPy 2.5,
SciPy 1.18, pandas 3.1) reproduced every file in `results/` to rounding error.
The exception is 12 to 18 of the 399 bootstrap refits in
`benchmark_bootstrap*.csv`, which stop at different points on the κ–η ridge;
the percentiles do not change.

`ext.py` also runs three exploratory exposure pairings: the 2014 investor share
interacted with the summed index of all three measures, with the three measures
as separate instruments, and with the summed 2015–18 measures (benchmark plus
interest-only cap). No table reports them. Online Appendix S5 cites their
first-stage F and price responses when it explains why exposure is paired with
the interest-only cap. For prices, F is 1.8–7.6 at h0 and h4 (19.8 for the
separate measures at h4) and 11.7–20.8 at h12, against 11.6–50.5 with the cap.
The price IVs are 0.32–0.72 at h4–h12, against OLS of 0.17–0.25.

The instrument search also tried a stacked signed event study and a Sydney
postcode design. The paper does not report them, so they are not in the
repository.

## Terminal-date check (Sections 6.2 and 6.4)

`terminal_date_check.py` solves the model to quarter 400 instead of 200 and
reports three things. First, at each point estimate the paper reports, it gives
the largest change in the price, CPI-rent and lending responses (and the market
rent for the four-city fits) over horizons 0–12, as a share of each response's
peak, and the held-out prediction at eight quarters under both dates. Second,
it gives the same change in each of the 399 five-city bootstrap draws in
`output/boot_b8_*.rds`. Third, it re-estimates all 399 draws with each terminal
date and compares the 5th and 95th percentiles (the intervals of Table 4).
`--skip-refit` runs the first two parts only, in about ten seconds.

| Paper | Result (11 December 2026 run) |
|---|---|
| Change below 0.5 percent at every reported point estimate | Largest: 0.31 percent (four-city fit with ω = 0.16); five-city estimates 0.04 percent |
| Held-out prediction unchanged to four decimals | 0.011679 (quarter 200) and 0.011680 (quarter 400) at eight quarters |
| Change above 1 percent in about a quarter of the draws, mostly with ρ_d near its bound | 24.1 percent of draws; 86 percent of those have ρ_d ≥ 0.98 |
| Re-estimation moves no interval bound by more than 0.001 | Largest shift 0.0011, the lower bound of κ (0.0273 to 0.0284); next, the lower bound of ε (0.0028 to 0.0024). All other bounds move by less than 0.0002 |

With the terminal date at 200, the Python refits match the archived R
intervals except the lower bound of κ (0.0273 against 0.0253), where draws
stop at different points on the κ–η ridge.


## Added for v59 (22 December 2026)

v59 fixes the model's repricing rate at ω = 0.14 (tenancy data). `five_city_omega.py`
fits the five-city model at a fixed ω, re-estimates it with θ = 1, refits the 399
stored bootstrap targets and draws Figure 4. `s9_checks.py` re-runs the checks of
Online Appendix S9 (construction lag, stock decay, purchase volumes, profiles,
Monte Carlo) at a given ω and draws Figure S9.1. Outputs are in `results/omega014/`;
the main README lists them.
