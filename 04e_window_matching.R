# =============================================================================
# 04e_window_matching.R -- the model estimated on projections that hold market
#                          tightness over the outcome window fixed
#
# 02h found that the twelve-quarter CPI rent response in the five-city
# projections (Figure 4, the targets of the impulse-response matching) falls
# from 0.018 to 0.006 when tightness over the outcome window is held fixed,
# while the first two years barely move. This script re-estimates the model on
# targets built that way.
#
# Targets: 02c_sa_additions.R section C, the projections of prices, CPI rents
# and investor credit on a one-SD credit innovation (four lags of credit growth
# and of the outcome's growth, or of price growth for credit; TIGHT_{t-1}; the
# lagged change in the cash rate; city fixed effects; Driscoll-Kraay s.e.),
# with one window control added at h >= 1, as in 02h:
#   tight  sum of TIGHT over t..t+h-1 (the paper's one-quarter lag)
#   mig    the same with each city's four-quarter completions fixed at their
#          sample mean, so only migration varies. In the model migration is
#          exogenous, so this variant holds fixed only what the model holds
#          fixed; holding completions fixed as well (tight) also shuts the
#          model's supply channel in the data, which the baseline estimates
#          at zero anyway.
# The base reproduces output/sa_C_lp.csv. Each variant is written in that
# file's format and passed to 04_model_matching.R (LP_FILE, OUT_TAG), which
# re-estimates all seven parameters with omega fixed at the dynamic rent
# equation's estimate, as in the paper.
#
# A fourth run, tight_chi0, fits the tightness targets with the supply response
# chi held at 0 (FIX_CHI in 04). With chi free, the fit pushes chi to 0.044,
# near its bound of 0.05, to bend rents down after h = 8. In these targets that
# fall should not reflect extra completions, because the control holds the
# ratio of migration to completions fixed over the window. The free chi barely
# improves the fit (distance 7.78 against 8.52) but makes the counterfactual
# tightening raise rents above baseline for decades (04e_chi_check.R).
# No bootstrap here: the intervals in Table 8 come from 05_bootstrap.R.
#
# The summary also compares the annual inflation rates of Section 6 (N1 and N2
# of 04c_inflation.R) across the runs. With RUN_INFLATION it then runs
# 04c_inflation.R on the migration and tight_chi0 estimates, without bands:
# the bootstrap draws exist only for the paper's targets.
#
# Options, set before sourcing:
#   RUN_BASE = FALSE        skip the baseline matching if its outputs exist
#   ONLY = "tight_chi0"     run only the named runs (base, tight, tight_chi0,
#                           mig) and reuse the saved outputs of the others; the
#                           script stops if those were fitted to other targets
#   RUN_INFLATION = FALSE   skip 04c_inflation.R
#
# Reads:  clean/panel_combined.rds; output/sa_C_lp.csv and output/sa_B_omega.csv (02c)
# Writes: output/sa_C_lp_window_tight.csv, output/sa_C_lp_window_mig.csv,
#         output/model_*_window_{tight,tight_chi0,mig}.*, and, if RUN_BASE, the
#         baseline model outputs again (unchanged); output/window_matching_summary.txt
#         and output/window_matching_comparison.csv; with RUN_INFLATION,
#         output/model_inflation_window_{mig,tight_chi0}.* and
#         output/fig_model_inflation_window_{mig,tight_chi0}.png (04c)
# Run from the repository folder after 01_build_panel.R and 02c_sa_additions.R.
# Version 2, 8 December 2026: adds tight_chi0, ONLY and the inflation comparison.
# =============================================================================

source("00_setup.R")
suppressPackageStartupMessages({
  library(dplyr); library(zoo); library(plm)
})

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

if (!exists("RUN_BASE")) RUN_BASE <- TRUE   # re-run the baseline matching for the comparison
if (!exists("RUN_INFLATION")) RUN_INFLATION <- TRUE
need <- file.path(OUTDIR, c("sa_C_lp.csv", "sa_B_omega.csv"))
if (!all(file.exists(need))) stop("Run 02c_sa_additions.R first; missing ", paste(need[!file.exists(need)], collapse = ", "),
                                  call. = FALSE)
H <- 12; NLAG <- 4

lagq <- function(x, q, k = 1) {
  q <- as.numeric(q)
  ifelse(abs(q - dplyr::lag(q, k) - k / 4) < 1e-6, dplyr::lag(x, k), NA_real_)
}
leadq <- function(x, q, k) {
  if (k == 0) return(x)
  q <- as.numeric(q)
  ifelse(abs(dplyr::lead(q, k) - q - k / 4) < 1e-6, dplyr::lead(x, k), NA_real_)
}
win_sum <- function(x, q, h) {   # sum of x over t..t+h-1; 0 at h = 0
  if (h == 0) return(rep(0, length(x)))
  Reduce(`+`, lapply(0:(h - 1), function(k) leadq(x, q, k)))
}

# ---- Data: as 02c section C, plus the window variables ---------------------------

d <- readRDS(file.path(CLEAN, "panel_combined.rds")) |> arrange(city, quarter) |>
  group_by(city) |>
  mutate(l_rent = log(rents), l_price = log(prop_price), l_inv = log(inv_commit_sa),
         dr = l_rent - lagq(l_rent, quarter), dp = l_price - lagq(l_price, quarter),
         dw = log(wpi) - lagq(log(wpi), quarter), di = l_inv - lagq(l_inv, quarter),
         dc = cash_rate - lagq(cash_rate, quarter),
         tight_l1 = lagq(tightness, quarter), dc_l1 = lagq(dc, quarter),
         nm_4q = net_migration + lagq(net_migration, quarter, 1) + lagq(net_migration, quarter, 2) +
           lagq(net_migration, quarter, 3),
         dw_4q = dwell_total + lagq(dwell_total, quarter, 1) + lagq(dwell_total, quarter, 2) +
           lagq(dwell_total, quarter, 3),
         mig = nm_4q / mean(dw_4q, na.rm = TRUE)) |>
  ungroup()
sd_sh <- d |> filter(is.finite(tight_l1), is.finite(dr), is.finite(dp), is.finite(dw), is.finite(di)) |>
  pull(di) |> sd()                         # sd(est$di) in 02c
d$qid <- as.integer(factor(as.numeric(d$quarter)))
for (j in seq_len(NLAG)) {
  d <- d |> group_by(city) |>
    mutate("di_l{j}" := lagq(di, quarter, j), "dp_l{j}" := lagq(dp, quarter, j),
           "dr_l{j}" := lagq(dr, quarter, j)) |> ungroup()
}

outcomes <- list(Price  = list(level = "l_price", own = "dp"),
                 Rent   = list(level = "l_rent",  own = "dr"),
                 Credit = list(level = "l_inv",   own = "dp"))   # credit uses price lags, as in 02c
variants <- c(base = NA, tight = "w_tight", mig = "w_mig")
base_ctrl <- function(own) c(paste0("di_l", seq_len(NLAG)), paste0(own, "_l", seq_len(NLAG)), "tight_l1", "dc_l1")

lp_all <- bind_rows(lapply(names(outcomes), function(o) bind_rows(lapply(0:H, function(h) {
  oc <- outcomes[[o]]
  x <- d |> group_by(city) |>
    mutate(lhs = leadq(.data[[oc$level]], quarter, h) - lagq(.data[[oc$level]], quarter),
           w_tight = win_sum(tightness, quarter, h), w_mig = win_sum(mig, quarter, h)) |>
    ungroup() |> as.data.frame()
  ctrl <- base_ctrl(oc$own)
  keep_base <- stats::complete.cases(x[, c("lhs", "di", ctrl)])
  x <- x[keep_base & stats::complete.cases(x[, c("w_tight", "w_mig")]), ]
  Px <- pdata.frame(x[, c("city", "qid", "lhs", "di", ctrl, "w_tight", "w_mig")], index = c("city", "qid"))
  bind_rows(lapply(names(variants), function(v) {
    rhs <- c("di", ctrl, if (h > 0 && !is.na(variants[[v]])) variants[[v]])
    m <- plm(as.formula(paste("lhs ~", paste(rhs, collapse = " + "))), data = Px, model = "within")
    data.frame(variant = v, spec = paste0(o, ", baseline"), h = h,
               beta = unname(coef(m)["di"]) * sd_sh,
               se = sqrt(plm::vcovSCC(m, type = "HC0", maxlag = 4)["di", "di"]) * sd_sh,
               n = nobs(m), lost = sum(keep_base) - nrow(x))
  }))
}))))
lp_all <- lp_all |> mutate(lo = beta - 1.645 * se, hi = beta + 1.645 * se)

# Check the base against 02c
ref <- read.csv(file.path(OUTDIR, "sa_C_lp.csv")) |>
  filter(spec %in% paste0(names(outcomes), ", baseline")) |> select(spec, h, beta_ref = beta, se_ref = se, n_ref = n)
chk <- lp_all |> filter(variant == "base") |> inner_join(ref, by = c("spec", "h"))
chk_txt <- sprintf("Base against output/sa_C_lp.csv (%d rows): max abs difference beta %.1e, s.e. %.1e; same n: %s; rows lost for window data: %d",
                   nrow(chk), max(abs(chk$beta - chk$beta_ref)), max(abs(chk$se - chk$se_ref)),
                   all(chk$n == chk$n_ref), max(lp_all$lost))
cat(chk_txt, "\n")
if (nrow(chk) != 3 * (H + 1) || max(abs(chk$beta - chk$beta_ref)) > 1e-8)
  stop("The base projections do not reproduce output/sa_C_lp.csv; check the inputs", call. = FALSE)

for (v in c("tight", "mig")) {
  write.csv(lp_all |> filter(variant == v) |> select(spec, h, beta, se, n, lo, hi),
            file.path(OUTDIR, paste0("sa_C_lp_window_", v, ".csv")), row.names = FALSE)
}

# ---- Re-estimate the model --------------------------------------------------------

# Each run gets its own LP_FILE, OUT_TAG and FIX_CHI, so values left in the
# global environment cannot leak into it.
run_04 <- function(lp_file, tag, fix_chi = NA_real_) {
  env <- new.env()
  env$LP_FILE <- lp_file; env$OUT_TAG <- tag; env$FIX_CHI <- fix_chi
  logf <- file.path(OUTDIR, paste0("model_log", if (nzchar(tag)) tag else "_base", ".txt"))
  sink(logf); on.exit(sink(), add = TRUE)
  source("04_model_matching.R", local = env)
  invisible(env)
}
runs <- list(base       = list(targets = "base",  lp = "sa_C_lp.csv",              tag = "",                   chi = NA_real_),
             tight      = list(targets = "tight", lp = "sa_C_lp_window_tight.csv", tag = "_window_tight",      chi = NA_real_),
             tight_chi0 = list(targets = "tight", lp = "sa_C_lp_window_tight.csv", tag = "_window_tight_chi0", chi = 0),
             mig        = list(targets = "mig",   lp = "sa_C_lp_window_mig.csv",   tag = "_window_mig",        chi = NA_real_))
tags <- vapply(runs, `[[`, "", "tag")
if (!exists("ONLY")) ONLY <- names(runs)
if (!all(ONLY %in% names(runs)))
  stop("ONLY must name runs among ", paste(names(runs), collapse = ", "), call. = FALSE)
for (v in names(runs)) {
  skip <- !(v %in% ONLY) || (v == "base" && !RUN_BASE)
  if (skip && file.exists(file.path(OUTDIR, paste0("model_estimates", tags[[v]], ".csv")))) next
  if (skip) cat("No saved outputs for", v, "so it runs anyway. ")
  cat("Matching:", v, "... ")
  t0 <- Sys.time()
  run_04(file.path(OUTDIR, runs[[v]]$lp), runs[[v]]$tag, runs[[v]]$chi)
  cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# Every run's outputs, new or reused, must come from the targets built above.
fit_targets <- function(v) {
  lp_all |> filter(variant == runs[[v]]$targets, !(spec == "Credit, baseline" & h == 0)) |>
    mutate(spec = factor(spec, levels = paste0(names(outcomes), ", baseline"))) |> arrange(spec, h) |> pull(beta)
}
for (v in names(runs)) {
  fit <- read.csv(file.path(OUTDIR, paste0("model_fit", tags[[v]], ".csv")))
  tg <- fit_targets(v)
  if (nrow(fit) != length(tg) || max(abs(fit$data - tg)) > 1e-8)
    stop("The saved outputs of run ", v, " were fitted to other targets. Run it again (leave ONLY unset).",
         call. = FALSE)
}

# ---- Compare --------------------------------------------------------------------

rd <- function(name, v) read.csv(file.path(OUTDIR, sub("(\\.[a-z]+)$", paste0(tags[[v]], "\\1"), name)))
summ_line <- function(v) {
  s <- readLines(file.path(OUTDIR, paste0("model_summary", tags[[v]], ".txt")))
  as.numeric(regmatches(s, regexpr("theta1 [0-9.]+", s)) |> sub(pattern = "theta1 ", replacement = ""))
}
cmp <- bind_rows(lapply(names(runs), function(v) {
  est <- rd("model_estimates.csv", v); pj <- rd("model_profile_J.csv", v)
  dec <- rd("model_decomposition.csv", v); cf <- rd("model_counterfactual.csv", v); fit <- rd("model_fit.csv", v)
  w0 <- dec$wedge12[dec$case == "Estimated model"]
  share <- function(case) 1 - dec$wedge12[dec$case == case] / w0
  data.frame(variant = v,
             eps = est$estimate[est$param == "eps"], rho_g = est$estimate[est$param == "rho_g"],
             rho_d = est$estimate[est$param == "rho_d"], theta = est$estimate[est$param == "theta"],
             kappa = est$estimate[est$param == "kappa"], eta = est$estimate[est$param == "eta"],
             chi = est$estimate[est$param == "chi"],
             distance = pj$objective[pj$J == 8], distance_theta1 = summ_line(v),
             in_band = sum(abs(fit$model - fit$data) <= 1.645 * fit$se),
             model_rent_h4 = dec$h4[1], model_rent_h8 = dec$h8[1], model_rent_h12 = dec$h12[1],
             model_price_h12 = dec$price12[1], wedge12 = w0,
             share_leases = share("Leases reprice at once (omega = 1)"),
             share_tenure = share("Tenure adjusts at once (kappa = 1)"), share_both = share("Both at once"),
             cf_price_low = min(cf$price), cf_price_q = cf$h[which.min(cf$price)],
             cf_rent_low = min(cf$rent), cf_rent_q = cf$h[which.min(cf$rent)],
             cf_rent_high = max(cf$rent), cf_rent_high_q = cf$h[which.max(cf$rent)])
}))

# Annual (four-quarter) inflation as in N1 and N2 of 04c_inflation.R: x_h - x_{h-4},
# with x = 0 before the shock. N1 uses the model's responses to a one-SD credit
# innovation (h = 0-12), N2 the counterfactual tightening (h = 0-28).
annual <- function(x) sapply(seq_along(x), function(i) x[i] - if (i > 4) x[i - 4] else 0)
first_pos <- function(x, from) { i <- which(x[(from + 1):length(x)] > 0)[1]; if (is.na(i)) NA else i + from - 1 }
infl <- bind_rows(lapply(names(runs), function(v) {
  fit <- rd("model_fit.csv", v); cf <- rd("model_counterfactual.csv", v)
  ap <- annual(fit$model[fit$outcome == "Price"]); ar <- annual(fit$model[fit$outcome == "Rent"])
  cp <- annual(cf$price); cr <- annual(cf$rent)
  data.frame(variant = v,
             n1_price_peak = max(ap), n1_price_peak_q = which.max(ap) - 1,
             n1_rent_peak = max(ar), n1_rent_peak_q = which.max(ar) - 1,
             n2_price_low = min(cp), n2_price_low_q = which.min(cp) - 1,
             n2_rent_low = min(cr), n2_rent_low_q = which.min(cr) - 1,
             n2_price_positive_q = first_pos(cp, which.min(cp)),
             n2_rent_positive_q = first_pos(cr, which.min(cr)),
             n2_rent_high = max(cr), n2_rent_high_q = which.max(cr) - 1)
}))

wide <- function(x) x |> mutate(across(where(is.numeric), ~ round(.x, 4))) |>
  tidyr::pivot_longer(-variant) |> tidyr::pivot_wider(names_from = variant) |> as.data.frame()
sink(file.path(OUTDIR, "window_matching_summary.txt"), split = TRUE)
cat("04e_window_matching.R, run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat(chk_txt, "\n")
cat(sprintf("Shock %.4f log points; omega fixed at %.3f (output/sa_B_omega.csv)\n", sd_sh,
            read.csv(file.path(OUTDIR, "sa_B_omega.csv"))$omega))
cat("\n== Targets at h = 0, 4, 8, 12 (log points; Driscoll-Kraay s.e.) ==\n")
print(lp_all |> filter(h %in% c(0, 4, 8, 12)) |>
        transmute(variant, outcome = sub(", baseline", "", spec), h, beta = round(beta, 4), se = round(se, 4)) |>
        tidyr::pivot_wider(names_from = variant, values_from = c(beta, se)) |> as.data.frame(), row.names = FALSE)
cat("\n== Estimates (J = 8) ==\n")
cat("base = paper's targets; tight = tightness over the window; tight_chi0 = the same targets with\n")
cat("the supply response chi held at 0; mig = migration over the window\n")
print(wide(cmp), row.names = FALSE)
cat("\nshare_*: share of the model's twelve-quarter price-rent wedge removed when leases reprice at once,\n")
cat("tenure adjusts at once, or both; cf_*: low points of the 16-quarter counterfactual tightening, the\n")
cat("highest rent within 28 quarters (0 at quarter 0: never above baseline), and their quarters.\n")
cat("\n== Annual inflation, as N1 and N2 of 04c_inflation.R (log points; quarters after the shock) ==\n")
print(wide(infl), row.names = FALSE)
cat("\nn1_*: peaks after a one-SD credit innovation (h = 0-12); n2_*: lows during the 16-quarter\n")
cat("tightening, the first quarter after each low with positive annual inflation, and the highest\n")
cat("annual rent inflation within 28 quarters.\n")
cat("Intervals: none here; 05_bootstrap.R gives them for the paper's targets.\n")
sink()
write.csv(left_join(cmp, infl, by = "variant"), file.path(OUTDIR, "window_matching_comparison.csv"), row.names = FALSE)

# ---- Section 6 at the window estimates (04c_inflation.R, no bands) ------------------

if (RUN_INFLATION) for (v in c("mig", "tight_chi0")) {
  cat("\nInflation (04c_inflation.R):", v, "\n")
  env <- new.env(); env$OUT_TAG <- tags[[v]]
  source("04c_inflation.R", local = env)
}
