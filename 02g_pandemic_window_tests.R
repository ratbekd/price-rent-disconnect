# =============================================================================
# 02g_pandemic_window_tests.R -- do the 2020-21 quarters produce the rent delay?
#
# On data ending in 2019Q4 the new-lease and CPI rent responses to a credit
# innovation vanish, while the price response stays near 0.03. This script asks
# whether the pandemic quarters (2020Q1-2021Q4) alone produce the delayed rent
# responses and the gap between new-lease and CPI rents, or whether the later
# quarters (2022-2025) do.
#
# The projections are those of N6 in 02f_new_lease_tests.R: Equation 22 for
# log new-lease rents, log CPI rents and log prices, four lags of credit growth
# and of each outcome's own growth, lagged tightness and the lagged change in
# the cash rate, city fixed effects, all three outcomes on the same
# city-quarters at each horizon, shock scale = one SD of investor-credit growth
# over the five-city panel. A row is the projection from quarter t; its outcome
# window runs from t-1 to t+h. Each variant keeps a subset of rows:
#
#   full          all rows (reproduces 02f: h = 12 prices 0.0350,
#                 new-lease rents 0.0301, CPI rents 0.0171)
#   end_2019      outcome window ends by 2019Q4
#   end_2021      outcome window ends by 2021Q4 (adds the pandemic only)
#   no_pandemic_window   outcome window does not touch 2020Q1-2021Q4
#   no_pandemic_shock    shock quarter t not in 2020Q1-2021Q4 (windows may
#                        still reach the pandemic)
#   no_2020_2023_shock   shock quarter t not in 2020Q1-2023Q4
#   sweep         outcome window ends by year-end E, E = 2019..2025
#
# Intervals: moving block bootstrap as in N7 (blocks of 8 quarters, cities kept
# together, 399 draws), resampling the quarters of each variant's h = 0 sample.
# Pointwise 90 percent percentile intervals and 90 percent sup-t simultaneous
# bands over h = 0..12 for the new-lease minus CPI gap.
#
# Reads:  clean/panel_combined.rds (01_build_panel.R)
#         clean_rev/new_lease_rents.csv (01b_new_lease_rents.R)
# Writes: output/pandemic_tests.txt, output/pandemic_lp.csv,
#         output/pandemic_sweep.csv
# Version 1, 8 December 2026.
# =============================================================================

# Run from the repository root (the folder that holds 00_setup.R), as for 02f.
# The paths below are relative to that folder. If the new-lease file lives
# elsewhere, set NL_FILE before sourcing this script.
if (!exists("NL_FILE")) NL_FILE <- file.path("clean_rev", "new_lease_rents.csv")
inputs  <- c("00_setup.R", file.path("clean", "panel_combined.rds"), NL_FILE)
missing <- inputs[!file.exists(inputs)]
if (length(missing)) {
  stop("Cannot find ", paste(missing, collapse = ", "), "\n  in the working directory ", getwd(),
       "\n  Set the working directory to the repository root with setwd(), run 01_build_panel.R",
       "\n  if clean/panel_combined.rds is missing, or set NL_FILE to the new-lease file.", call. = FALSE)
}

source("00_setup.R")
suppressPackageStartupMessages({
  library(dplyr); library(zoo); library(plm); library(sandwich)
})

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

CLEAN_REV  <- "clean_rev"
NL_CITIES  <- c("Sydney", "Melbourne", "Brisbane", "Adelaide")
LP_H       <- 12
LP_LAGS    <- 4
BOOT_B     <- 399
BOOT_BLOCK <- 8
BOOT_SEED  <- 20261208
PAN_FROM   <- as.yearqtr("2020 Q1")
PAN_TO     <- as.yearqtr("2021 Q4")

lagq <- function(x, q, k = 1) {
  q <- as.numeric(q)
  ifelse(abs(q - dplyr::lag(q, k) - k / 4) < 1e-6, dplyr::lag(x, k), NA_real_)
}
leadq <- function(x, q, k) {
  if (k == 0) return(x)
  q <- as.numeric(q)
  ifelse(abs(dplyr::lead(q, k) - q - k / 4) < 1e-6, dplyr::lead(x, k), NA_real_)
}
qlab <- function(q) format(as.yearqtr(q), "%Y:Q%q")

# ---- Data: as 02f ------------------------------------------------------------

panel <- readRDS(file.path(CLEAN, "panel_combined.rds")) |> arrange(city, quarter)
nl_all <- read.csv(NL_FILE) |>
  mutate(quarter = as.yearqtr(year + (qtr - 1) / 4)) |>
  filter(city %in% NL_CITIES) |>
  transmute(city, quarter, nl_index = index, nl_index_sa = index_sa) |>
  arrange(city, quarter)
cities <- intersect(NL_CITIES, unique(nl_all$city))

sd_shock <- panel |> group_by(city) |>
  mutate(d_linv = log(inv_commit_sa) - lagq(log(inv_commit_sa), quarter)) |>
  ungroup() |> pull(d_linv) |> sd(na.rm = TRUE)

d <- panel |>
  filter(city %in% cities) |>
  select(city, quarter, rents, prop_price, tightness, cash_rate, inv_commit_sa) |>
  inner_join(nl_all, by = c("city", "quarter")) |>
  arrange(city, quarter) |>
  group_by(city) |>
  mutate(l_cpi = log(rents), l_nl = log(nl_index_sa), l_price = log(prop_price),
         pp  = l_price - lagq(l_price, quarter),
         pi  = l_cpi - lagq(l_cpi, quarter),
         pis = l_nl - lagq(l_nl, quarter),
         tight_l1  = lagq(tightness, quarter),
         d_linv    = log(inv_commit_sa) - lagq(log(inv_commit_sa), quarter),
         d_cash_l1 = lagq(cash_rate - lagq(cash_rate, quarter), quarter)) |>
  ungroup()
d$qid <- as.integer(factor(as.numeric(d$quarter)))
qmap  <- sort(unique(d$quarter))            # qid -> quarter

dl <- d |> group_by(city) |> arrange(quarter, .by_group = TRUE)
for (j in seq_len(LP_LAGS)) {
  dl <- dl |> mutate("d_linv_l{j}" := lagq(d_linv, quarter, j),
                     "pi_l{j}x"    := lagq(pi, quarter, j),
                     "pis_l{j}x"   := lagq(pis, quarter, j),
                     "pp_l{j}x"    := lagq(pp, quarter, j))
}
dl <- ungroup(dl)
base_ctrl <- c(paste0("d_linv_l", seq_len(LP_LAGS)), "tight_l1", "d_cash_l1")
own_lags  <- list(lhs_c = paste0("pi_l",  seq_len(LP_LAGS), "x"),
                  lhs_n = paste0("pis_l", seq_len(LP_LAGS), "x"),
                  lhs_p = paste0("pp_l",  seq_len(LP_LAGS), "x"))
lp_frames <- lapply(0:LP_H, function(h) {
  x <- dl |> group_by(city) |>
    mutate(lhs_c = leadq(l_cpi, quarter, h) - lagq(l_cpi, quarter),
           lhs_n = leadq(l_nl, quarter, h) - lagq(l_nl, quarter),
           lhs_p = leadq(l_price, quarter, h) - lagq(l_price, quarter)) |> ungroup()
  need <- c("lhs_c", "lhs_n", "d_linv", base_ctrl, own_lags$lhs_c, own_lags$lhs_n,
            "lhs_p", own_lags$lhs_p)
  x <- as.data.frame(x)
  out <- x[stats::complete.cases(x[, need]), c("city", "qid", "quarter", need)]
  out$h <- h
  out
})

# ---- Estimation --------------------------------------------------------------

key   <- c(cpi = "lhs_c", nl = "lhs_n", price = "lhs_p")
Xcols <- lapply(own_lags, function(o) c("d_linv", base_ctrl, o))

within_coef <- function(y, X, g) {
  g  <- as.integer(factor(g)); ng <- tabulate(g)
  yd <- y - (rowsum(y, g)[, 1] / ng)[g]
  Xd <- X - (rowsum(X, g) / ng)[g, , drop = FALSE]
  stats::lm.fit(Xd, yd)$coefficients[[1]]
}
est <- function(frames) {
  t(sapply(frames, function(x) {
    if (nrow(x) < 30) return(c(cpi = NA, nl = NA, price = NA))
    sapply(key, function(k) sd_shock * within_coef(x[[k]], as.matrix(x[, Xcols[[k]]]), x$city))
  }))
}
# Driscoll-Kraay s.e. as in 02f, for the point estimates.
dk_se <- function(frames) {
  t(sapply(frames, function(x) {
    if (nrow(x) < 30) return(c(cpi = NA, nl = NA, price = NA))
    Px <- pdata.frame(x[, setdiff(names(x), c("quarter", "h"))], index = c("city", "qid"))
    sapply(key, function(k) {
      f <- as.formula(paste(k, "~", paste(Xcols[[k]], collapse = " + ")))
      m <- plm(f, data = Px, model = "within")
      sd_shock * sqrt(plm::vcovSCC(m, type = "HC0", maxlag = 4)["d_linv", "d_linv"])
    })
  }))
}

# keep(quarter_t, h) -> logical
subset_frames <- function(keep) lapply(lp_frames, function(x) x[keep(x$quarter, x$h), , drop = FALSE])

boot_variant <- function(frames, B = BOOT_B) {
  Q  <- sort(unique(frames[[1]]$qid)); TQ <- length(Q); nb <- ceiling(TQ / BOOT_BLOCK)
  rows_q <- lapply(frames, function(x) split(seq_len(nrow(x)), x$qid))
  draws <- array(NA_real_, c(B, LP_H + 1, 3), dimnames = list(NULL, NULL, names(key)))
  for (b in seq_len(B)) {
    st <- sample.int(TQ - BOOT_BLOCK + 1, nb, replace = TRUE)
    qq <- Q[as.vector(outer(0:(BOOT_BLOCK - 1), st, "+"))][seq_len(TQ)]
    fb <- lapply(seq_along(frames), function(h) {
      frames[[h]][unlist(rows_q[[h]][as.character(qq)], use.names = FALSE), , drop = FALSE]
    })
    draws[b, , ] <- est(fb)
  }
  draws
}

summ <- function(name, keep, B = BOOT_B) {
  fr <- subset_frames(keep)
  pe <- est(fr); se <- dk_se(fr)
  n  <- sapply(fr, nrow)
  set.seed(BOOT_SEED)
  D  <- boot_variant(fr, B)
  gap_pe <- pe[, "nl"] - pe[, "cpi"]
  G  <- D[, , "nl"] - D[, , "cpi"]
  ok <- stats::complete.cases(G)
  G  <- G[ok, , drop = FALSE]
  sdG <- apply(G, 2, sd)
  pw <- t(apply(G, 2, quantile, c(0.05, 0.95), names = FALSE))
  valid <- is.finite(sdG) & sdG > 0
  crit <- quantile(apply(abs(sweep(sweep(G[, valid, drop = FALSE], 2, gap_pe[valid]), 2, sdG[valid], "/")), 1, max),
                   0.90, names = FALSE)
  PG <- D[ok, , "price"] - D[ok, , "nl"]
  data.frame(variant = name, h = 0:LP_H, n = n,
             first_q = sapply(fr, function(x) if (nrow(x)) qlab(min(x$quarter)) else NA),
             last_q  = sapply(fr, function(x) if (nrow(x)) qlab(max(x$quarter)) else NA),
             price = pe[, "price"], price_se = se[, "price"],
             nl = pe[, "nl"], nl_se = se[, "nl"], cpi = pe[, "cpi"], cpi_se = se[, "cpi"],
             gap_nl_cpi = gap_pe, gap_pw_lo = pw[, 1], gap_pw_hi = pw[, 2],
             gap_sim_lo = gap_pe - crit * sdG, gap_sim_hi = gap_pe + crit * sdG,
             gap_p_nl = pe[, "price"] - pe[, "nl"],
             gap_p_nl_lo = apply(PG, 2, quantile, 0.05, names = FALSE),
             gap_p_nl_hi = apply(PG, 2, quantile, 0.95, names = FALSE),
             draws = sum(ok))
}

in_pan <- function(q) q >= PAN_FROM & q <= PAN_TO
win_end   <- function(q, h) q + h / 4
win_start <- function(q) q - 1 / 4

variants <- list(
  full               = function(q, h) rep(TRUE, length(q)),
  end_2019           = function(q, h) win_end(q, h) <= as.yearqtr("2019 Q4"),
  end_2021           = function(q, h) win_end(q, h) <= as.yearqtr("2021 Q4"),
  no_pandemic_window = function(q, h) win_end(q, h) < PAN_FROM | win_start(q) > PAN_TO,
  no_pandemic_shock  = function(q, h) !in_pan(q),
  no_2020_2023_shock = function(q, h) !(q >= PAN_FROM & q <= as.yearqtr("2023 Q4"))
)

sink(file.path(OUTDIR, "pandemic_tests.txt"), split = TRUE)
cat("02g_pandemic_window_tests.R, run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat(sprintf("Shock %.4f log points; pandemic quarters %s to %s; %d bootstrap draws, blocks of %d\n",
            sd_shock, qlab(PAN_FROM), qlab(PAN_TO), BOOT_B, BOOT_BLOCK))
for (cty in cities) {
  x <- d |> filter(city == cty, is.finite(pis))
  cat(sprintf("  %-10s new-lease growth %s to %s\n", cty, qlab(min(x$quarter)), qlab(max(x$quarter))))
}

res <- bind_rows(lapply(names(variants), function(v) summ(v, variants[[v]])))
write.csv(res, file.path(OUTDIR, "pandemic_lp.csv"), row.names = FALSE)

show_h <- c(0, 4, 8, 12)
for (v in names(variants)) {
  r <- res |> filter(variant == v)
  cat(sprintf("\n== %s ==  (h = 12 rows: %d, shocks %s to %s)\n", v, r$n[13], r$first_q[13], r$last_q[13]))
  print(r |> filter(h %in% show_h) |>
          transmute(h, n, price = round(price, 4), nl = round(nl, 4), nl_se = round(nl_se, 4),
                    cpi = round(cpi, 4), cpi_se = round(cpi_se, 4),
                    gap = round(gap_nl_cpi, 4),
                    gap_pointwise = sprintf("[%.3f, %.3f]", gap_pw_lo, gap_pw_hi),
                    gap_simult = sprintf("[%.3f, %.3f]", gap_sim_lo, gap_sim_hi),
                    p_minus_nl = round(gap_p_nl, 4)),
        row.names = FALSE)
  cat(sprintf("  Simultaneous band excludes zero at h = %s\n",
              paste(r$h[r$gap_sim_lo > 0 | r$gap_sim_hi < 0], collapse = " ") |> (\(s) if (s == "") "none" else s)()))
}

# ---- Sweep over the last quarter the outcome window may reach ---------------------
cat("\n== Sweep: outcome windows ending by the end of year E (h = 4, 8, 12) ==\n")
sweep_res <- bind_rows(lapply(2019:2025, function(E) {
  end <- as.yearqtr(paste(E, "Q4"))
  fr <- subset_frames(function(q, h) win_end(q, h) <= end)
  pe <- est(fr)
  data.frame(end = E, h = 0:LP_H, n = sapply(fr, nrow),
             last_shock = sapply(fr, function(x) if (nrow(x)) qlab(max(x$quarter)) else NA),
             price = pe[, "price"], nl = pe[, "nl"], cpi = pe[, "cpi"])
}))
write.csv(sweep_res, file.path(OUTDIR, "pandemic_sweep.csv"), row.names = FALSE)
print(sweep_res |> filter(h %in% c(4, 8, 12)) |>
        mutate(gap = nl - cpi, across(c(price, nl, cpi, gap), ~ round(.x, 4))), row.names = FALSE)
sink()
cat("Wrote output/pandemic_tests.txt, pandemic_lp.csv and pandemic_sweep.csv\n")

# ---- Drop one shock year at a time (h = 12) ------------------------------------
sink(file.path(OUTDIR, "pandemic_tests.txt"), append = TRUE, split = TRUE)
cat("\n== h = 12 responses with the shocks of one calendar year dropped ==\n")
drop_yr <- bind_rows(lapply(c(NA, 2008:2022), function(y) {
  fr <- subset_frames(function(q, h) if (is.na(y)) rep(TRUE, length(q)) else floor(as.numeric(q)) != y)
  pe <- est(fr)[LP_H + 1, ]
  data.frame(dropped = ifelse(is.na(y), "none", as.character(y)), n = nrow(fr[[LP_H + 1]]),
             price = pe[["price"]], nl = pe[["nl"]], cpi = pe[["cpi"]], gap = pe[["nl"]] - pe[["cpi"]])
}))
print(drop_yr |> mutate(across(c(price, nl, cpi, gap), ~ round(.x, 4))), row.names = FALSE)
cat("\nMean quarterly growth by year, four cities: investor credit (in shock SDs), new-lease and CPI rents\n")
print(as.data.frame(d |> mutate(yr = floor(as.numeric(quarter))) |> filter(yr >= 2017) |>
  group_by(yr) |> summarise(credit_sd = round(mean(d_linv, na.rm = TRUE) / sd_shock, 2),
                            nl = round(mean(pis, na.rm = TRUE), 4), cpi = round(mean(pi, na.rm = TRUE), 4))),
  row.names = FALSE)
sink()
