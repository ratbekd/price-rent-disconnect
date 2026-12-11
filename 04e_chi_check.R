# =============================================================================
# 04e_chi_check.R -- do the window-controlled targets identify the supply response?
#
# 04e_window_matching.R fits the model to projections that control for tightness
# or migration over the outcome window. With tightness, the supply response chi
# goes to 0.044, close to its bound of 0.05. With the rental stock decaying at
# DELTA_K = 0.01 a quarter, that implies a long-run rent elasticity to a
# permanent price rise of eta - chi/DELTA_K, about -4, and the counterfactual
# tightening then lifts rents above baseline for decades.
#
# This script refits each window version with chi fixed at 0 and compares the
# fit and the counterfactual tightening of 04 (M3), traced to quarter 150.
#
# Reads:  output/sa_C_lp_window_{tight,mig}.csv and
#         output/model_estimates_window_{tight,mig}.csv (04e_window_matching.R);
#         the model (04_model_matching.R definitions, as in 04c_inflation.R)
# Writes: output/window_chi_check.csv
# Takes about 40 seconds after 04e.
# Version 2, 8 December 2026: the model definitions are loaded into a separate
# environment for each version, so the script leaves no LP_FILE or OUT_TAG in
# the R session (version 1 did, and a later run of 04 in the same session then
# estimated the migration version under the paper's file names).
# =============================================================================

source("00_setup.R")

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

inputs  <- file.path(OUTDIR, c(paste0("sa_C_lp_window_", c("tight", "mig"), ".csv"),
                               paste0("model_estimates_window_", c("tight", "mig"), ".csv")))
missing <- inputs[!file.exists(inputs)]
if (length(missing)) stop("Cannot find ", paste(missing, collapse = ", "), " in ", getwd(),
                          ". Run 04e_window_matching.R first.", call. = FALSE)

# Model definitions from 04_model_matching.R, without re-running its estimation.
# They read the targets in LP_FILE, so each version gets its own environment,
# with LP_FILE, OUT_TAG and FIX_CHI set there and nowhere else. The tag only
# satisfies 04's guard on untagged runs; nothing here is written under it.
ex <- parse("04_model_matching.R")
stop_at <- which(sapply(ex, function(e) grepl("^Js <-", paste(deparse(e), collapse = ""))))[1]
load_model <- function(v) {
  env <- new.env(parent = globalenv())
  env$LP_FILE <- file.path(OUTDIR, paste0("sa_C_lp_window_", v, ".csv"))
  env$OUT_TAG <- paste0("_window_", v)
  env$FIX_CHI <- NA_real_
  for (e in ex[seq_len(stop_at - 1)]) eval(e, env)
  env
}

# The counterfactual of 04 (M3): credit conditions fall for 16 quarters by the
# impact change behind a one-SD innovation, then return.
cf_path <- function(M, th, n = 151) {
  x <- M$model_irf(th, 8)$phi[1]
  phi <- c(rep(-x, 16), rep(0, M$TT - 16))
  sol <- M$solve_path(phi, th["eps"], th["kappa"], th["eta"], th["chi"], 8, th["theta"])
  data.frame(h = 0:(n - 1), price = sol$p[1:n], rent = sol$r[1:n])
}
summ <- function(M, th, label) {
  m <- M$model_irf(th, 8); cfp <- cf_path(M, th)
  data.frame(chi_case = label, distance = M$obj(th, 8),
             in_band = sum(abs(c(m$p, m$r, m$c) - M$m_data) <= 1.645 * M$m_se),
             theta = th[["theta"]], kappa = th[["kappa"]], eta = th[["eta"]], chi = th[["chi"]],
             long_run_rent_elasticity = th[["eta"]] - th[["chi"]] / M$DELTA_K,
             rent_h8 = m$r[9], rent_h12 = m$r[13], price_h12 = m$p[13],
             cf_price_low = min(cfp$price), cf_price_q = cfp$h[which.min(cfp$price)],
             cf_rent_low = min(cfp$rent), cf_rent_q = cfp$h[which.min(cfp$rent)],
             cf_rent_high = max(cfp$rent), cf_rent_high_q = cfp$h[which.max(cfp$rent)],
             cf_rent_q40 = cfp$rent[41], cf_rent_q80 = cfp$rent[81])
}

res <- list()
for (v in c("tight", "mig")) {
  M <- load_model(v)
  est <- read_csv(file.path(OUTDIR, paste0("model_estimates_window_", v, ".csv")), show_col_types = FALSE)
  th_v <- setNames(est$estimate, est$param)
  # Same kinds of start as 04, with chi at 0; only the other six parameters move.
  starts <- lapply(c(M$basins(replace(th_v, 7, 0)), lapply(1:8, function(i) M$rand_start())), replace, 7, 0)
  f_c0 <- M$fit_best(starts, 8, free = 1:6)
  res[[v]] <- rbind(summ(M, th_v, "estimated"), summ(M, f_c0$par, "fixed at 0")) |>
    mutate(targets = v, .before = 1)
}
res <- bind_rows(res)

cat("\n== Window matching with the supply response chi estimated or fixed at 0 (J = 8) ==\n")
cat("tight = tightness over the window; mig = migration over the window\n\n")
print(as.data.frame(res[, 1:11]), digits = 3, row.names = FALSE)
cat("\nCounterfactual tightening (04, M3): low points, the highest rent and rents at quarters 40 and 80\n")
print(as.data.frame(res[, c(1:2, 12:20)]), digits = 3, row.names = FALSE)
cat("\nlong_run_rent_elasticity = eta - chi/DELTA_K: the eventual change in rents after a",
    "permanent one-log-point price rise, with DELTA_K =", M$DELTA_K, "\n")
write_csv(res, file.path(OUTDIR, "window_chi_check.csv"))
cat("Wrote", file.path(OUTDIR, "window_chi_check.csv"), "\n")
rm(M)
