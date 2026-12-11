# =============================================================================
# 02h_window_tightness.R -- does tightness over the outcome window explain the
#                           delayed rent responses?
#
# 02g found that the delayed responses of new-lease and CPI rents to a credit
# innovation, and the gap between them, rest mainly on the 2021 credit surge
# followed by the 2022-23 rise in rents. Borders reopened in 2022 and migration
# surged, so the rise in rents may reflect demand rather than credit. N6 in
# 02f_new_lease_tests.R controls for tightness only at the shock date
# (TIGHT_{t-1}). This script adds tightness over the rest of the outcome window.
#
# Window controls for the projection from quarter t at horizon h. They follow
# the paper's one-quarter lag (rent growth in quarter s responds to
# TIGHT_{s-1}); N6 already holds the s = t term, so the window adds s = t+1 to
# t+h, and nothing at h = 0:
#   tight       sum of TIGHT over t..t+h-1. TIGHT is the trailing four-quarter
#               ratio of net migration (overseas plus interstate) to dwelling
#               completions, as in the paper.
#   mig         the same with each city's four-quarter completions fixed at
#               their sample mean, so only migration varies. Completions could
#               respond to investor credit, which would make TIGHT a bad
#               control; migration is unlikely to.
#   tight_cash  tight, plus the change in the cash rate from t-1 to t+h-1
#               (N6 holds the change from t-2 to t-1). Rates rose by 4
#               percentage points from May 2022.
#
# Each specification is N6 of 02f (four lags of credit growth and of each
# outcome's growth, TIGHT_{t-1}, the lagged change in the cash rate, city fixed
# effects, a one-SD credit shock) with one window control added. All
# specifications and all three outcomes use the same city-quarters at each
# horizon. The base specification reproduces 02f's N6.
#
# Intervals: moving block bootstrap as in 02f N7 and 02g (blocks of 8 quarters,
# cities kept together, 399 draws): changes in the rent responses when a window
# control is added, and the new-lease minus CPI gap with 90 percent pointwise
# and sup-t simultaneous bands over h = 0..12.
#
# A second block repeats the window controls on the five-city projections of
# prices and CPI rents (Figure 4; 02c_sa_additions.R, section C), the targets
# of the impulse-response matching. Each outcome uses its own city-quarters, as
# in 02c, and the base specification reproduces 02c's responses.
#
# Reads:  clean/panel_combined.rds (01_build_panel.R)
#         clean_rev/new_lease_rents.csv (01b), or NL_FILE if set before sourcing
# Writes: output/window_tightness.txt, output/window_tightness_lp.csv,
#         output/window_tightness_5city.csv, output/fig_window_tightness.png,
#         output/fig_window_tightness_5city.png
# Version 1, 8 December 2026.
# =============================================================================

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
  library(dplyr); library(zoo); library(plm); library(sandwich); library(ggplot2)
})

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

NL_CITIES  <- c("Sydney", "Melbourne", "Brisbane", "Adelaide")
LP_H       <- 12
LP_LAGS    <- 4
BOOT_B     <- 399
BOOT_BLOCK <- 8
BOOT_SEED  <- 20261208
SHOW_H     <- c(0, 4, 8, 12)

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

# ---- Data: as 02f N6, plus the window variables --------------------------------------

panel <- readRDS(file.path(CLEAN, "panel_combined.rds")) |> arrange(city, quarter) |>
  group_by(city) |>
  mutate(nm_4q = net_migration + lagq(net_migration, quarter, 1) + lagq(net_migration, quarter, 2) +
           lagq(net_migration, quarter, 3),
         dw_4q = dwell_total + lagq(dwell_total, quarter, 1) + lagq(dwell_total, quarter, 2) +
           lagq(dwell_total, quarter, 3),
         mig = nm_4q / mean(dw_4q, na.rm = TRUE)) |>
  ungroup()
tight_check <- with(panel, max(abs(tightness - nm_4q / dw_4q), na.rm = TRUE))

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
  select(city, quarter, rents, prop_price, tightness, mig, cash_rate, inv_commit_sa) |>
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

# Sum of x over quarters t..t+h-1 (0 at h = 0); NA if any quarter is missing
win_sum <- function(x, q, h) {
  if (h == 0) return(rep(0, length(x)))
  Reduce(`+`, lapply(0:(h - 1), function(k) leadq(x, q, k)))
}
win_vars <- c("w_tight", "w_mig", "w_cash")
lp_frames <- lapply(0:LP_H, function(h) {
  x <- dl |> group_by(city) |>
    mutate(lhs_c = leadq(l_cpi, quarter, h) - lagq(l_cpi, quarter),
           lhs_n = leadq(l_nl, quarter, h) - lagq(l_nl, quarter),
           lhs_p = leadq(l_price, quarter, h) - lagq(l_price, quarter),
           w_tight = win_sum(tightness, quarter, h),
           w_mig   = win_sum(mig, quarter, h),
           w_cash  = if (h == 0) 0 else leadq(cash_rate, quarter, h - 1) - lagq(cash_rate, quarter)) |>
    ungroup()
  need_n6 <- c("lhs_c", "lhs_n", "lhs_p", "d_linv", base_ctrl, unlist(own_lags))
  x <- as.data.frame(x)
  out <- x[stats::complete.cases(x[, c(need_n6, win_vars)]), c("city", "qid", "quarter", need_n6, win_vars)]
  attr(out, "lost") <- sum(stats::complete.cases(x[, need_n6])) - nrow(out)
  out$h <- h
  out
})

# ---- Estimation ----------------------------------------------------------------------

key   <- c(price = "lhs_p", nl = "lhs_n", cpi = "lhs_c")
specs <- list(base = character(0), tight = "w_tight", mig = "w_mig", tight_cash = c("w_tight", "w_cash"))
spec_lab <- c(base = "Baseline controls", tight = "+ tightness over the window",
              mig = "+ migration over the window", tight_cash = "+ tightness and cash rate over the window")
xcols <- function(k, s, h) c("d_linv", base_ctrl, own_lags[[k]], if (h > 0) specs[[s]])

within_coef <- function(y, X, g) {
  g  <- as.integer(factor(g)); ng <- tabulate(g)
  yd <- y - (rowsum(y, g)[, 1] / ng)[g]
  Xd <- X - (rowsum(X, g) / ng)[g, , drop = FALSE]
  stats::lm.fit(Xd, yd)$coefficients[[1]]
}
est_all <- function(frames) {
  out <- array(NA_real_, c(LP_H + 1, length(key), length(specs)),
               dimnames = list(as.character(0:LP_H), names(key), names(specs)))
  for (i in seq_along(frames)) {
    x <- frames[[i]]
    if (nrow(x) < 30) next
    for (k in names(key)) for (s in names(specs)) {
      out[i, k, s] <- sd_shock * within_coef(x[[key[[k]]]], as.matrix(x[, xcols(key[[k]], s, i - 1)]), x$city)
    }
  }
  out
}
# Driscoll-Kraay s.e. (Bartlett, 4 lags) as in 02f, for the credit response and
# the window coefficients.
dk_fit <- function(x, k, s, h) {
  Px <- pdata.frame(x[, setdiff(names(x), c("quarter", "h"))], index = c("city", "qid"))
  f  <- as.formula(paste(key[[k]], "~", paste(xcols(key[[k]], s, h), collapse = " + ")))
  m  <- plm(f, data = Px, model = "within")
  V  <- plm::vcovSCC(m, type = "HC0", maxlag = 4)
  list(b = coef(m), se = sqrt(diag(V)))
}

pe <- est_all(lp_frames)
se <- pe; se[] <- NA_real_
wcoef <- list()
for (i in seq_along(lp_frames)) {
  h <- i - 1
  for (k in names(key)) for (s in names(specs)) {
    f <- dk_fit(lp_frames[[i]], k, s, h)
    se[i, k, s] <- sd_shock * f$se[["d_linv"]]
    if (h > 0) for (v in specs[[s]]) {
      wcoef[[length(wcoef) + 1]] <- data.frame(h = h, outcome = k, spec = s, var = v,
                                               b = f$b[[v]], se = f$se[[v]])
    }
  }
}
wcoef <- bind_rows(wcoef)

# Block bootstrap over the quarters of the h = 0 sample
set.seed(BOOT_SEED)
Q  <- sort(unique(lp_frames[[1]]$qid)); TQ <- length(Q); nb <- ceiling(TQ / BOOT_BLOCK)
rows_q <- lapply(lp_frames, function(x) split(seq_len(nrow(x)), x$qid))
draws <- array(NA_real_, c(BOOT_B, dim(pe)), dimnames = c(list(NULL), dimnames(pe)))
for (b in seq_len(BOOT_B)) {
  st <- sample.int(TQ - BOOT_BLOCK + 1, nb, replace = TRUE)
  qq <- Q[as.vector(outer(0:(BOOT_BLOCK - 1), st, "+"))][seq_len(TQ)]
  fb <- lapply(seq_along(lp_frames), function(i) {
    lp_frames[[i]][unlist(rows_q[[i]][as.character(qq)], use.names = FALSE), , drop = FALSE]
  })
  draws[b, , , ] <- est_all(fb)
}
ok <- apply(draws, 1, function(z) all(is.finite(z)))
D  <- draws[ok, , , , drop = FALSE]
q90 <- function(v) quantile(v, c(0.05, 0.95), names = FALSE)
sim_band <- function(G, pe_g) {   # sup-t band over all horizons with positive spread
  sdG <- apply(G, 2, sd); v <- is.finite(sdG) & sdG > 0
  crit <- quantile(apply(abs(sweep(sweep(G[, v, drop = FALSE], 2, pe_g[v]), 2, sdG[v], "/")), 1, max),
                   0.90, names = FALSE)
  cbind(lo = pe_g - crit * sdG, hi = pe_g + crit * sdG)
}

# ---- Output ----------------------------------------------------------------------------

sink(file.path(OUTDIR, "window_tightness.txt"), split = TRUE)
cat("02h_window_tightness.R, run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("New-lease file:", NL_FILE, "\n")
cat(sprintf("Shock %.4f log points; %d bootstrap draws (%d usable), blocks of %d quarters\n",
            sd_shock, BOOT_B, sum(ok), BOOT_BLOCK))
cat(sprintf("TIGHT rebuilt from four-quarter migration and completions: max abs difference %.2e\n", tight_check))
lost <- sapply(lp_frames, attr, "lost")
cat("City-quarters of N6 lost for lack of window data, h = 0..12:", paste(lost, collapse = " "), "\n")
cat("Rows by horizon:", paste(sapply(lp_frames, nrow), collapse = " "), "\n")

cat("\n== What followed the credit shocks: by year of the shock quarter (h = 12 rows) ==\n")
cat("credit: mean credit growth in shock SDs; tight_t-1: TIGHT at the shock; tight_window: mean TIGHT over\n")
cat("the next 12 quarters; cash_window: change in the cash rate over them (points)\n")
yr <- lp_frames[[LP_H + 1]] |> mutate(yr = floor(as.numeric(quarter))) |>
  group_by(yr) |>
  summarise(rows = n(), credit = mean(d_linv) / sd_shock, tight_t1 = mean(tight_l1),
            tight_window = mean(w_tight) / LP_H, cash_window = mean(w_cash), .groups = "drop") |>
  mutate(across(c(credit, tight_t1, tight_window, cash_window), ~ round(.x, 2))) |> as.data.frame()
print(yr, row.names = FALSE)

cat("\n== Cumulative responses to a one-SD credit innovation (Driscoll-Kraay s.e.) ==\n")
tab <- bind_rows(lapply(names(specs), function(s) bind_rows(lapply(names(key), function(k) {
  data.frame(spec = s, outcome = k, h = 0:LP_H, b = pe[, k, s], se = se[, k, s])
}))))
for (s in names(specs)) {
  cat(sprintf("\n%s\n", spec_lab[[s]]))
  x <- data.frame(h = 0:LP_H, n = sapply(lp_frames, nrow),
                  price = pe[, "price", s], nl = pe[, "nl", s], nl_se = se[, "nl", s],
                  cpi = pe[, "cpi", s], cpi_se = se[, "cpi", s], gap = pe[, "nl", s] - pe[, "cpi", s])
  print(x |> filter(h %in% SHOW_H) |> mutate(across(-c(h, n), ~ round(.x, 4))), row.names = FALSE)
}

cat("\n== Change in the response when the window control is added (with minus N6), 90 percent bootstrap intervals ==\n")
chg <- list()
for (s in setdiff(names(specs), "base")) {
  cat(sprintf("\n%s\n", spec_lab[[s]]))
  for (k in names(key)) {
    dd <- D[, , k, s] - D[, , k, "base"]
    pe_d <- pe[, k, s] - pe[, k, "base"]
    ci <- t(apply(dd, 2, q90))
    chg[[length(chg) + 1]] <- data.frame(spec = s, outcome = k, h = 0:LP_H, change = pe_d,
                                         lo = ci[, 1], hi = ci[, 2], share_below = colMeans(dd < 0))
    cat(sprintf("  %-5s %s\n", k, paste(sprintf("h=%d %+.4f [%+.4f, %+.4f]", SHOW_H[-1], pe_d[SHOW_H[-1] + 1],
                                                ci[SHOW_H[-1] + 1, 1], ci[SHOW_H[-1] + 1, 2]), collapse = "; ")))
  }
}
chg <- bind_rows(chg)

cat("\n== New-lease minus CPI gap, 90 percent pointwise and simultaneous bootstrap bands ==\n")
gaps <- list()
for (s in names(specs)) {
  G <- D[, , "nl", s] - D[, , "cpi", s]
  pe_g <- pe[, "nl", s] - pe[, "cpi", s]
  pw <- t(apply(G, 2, q90)); sb <- sim_band(G, pe_g)
  gaps[[s]] <- data.frame(spec = s, h = 0:LP_H, gap = pe_g, pw_lo = pw[, 1], pw_hi = pw[, 2],
                          sim_lo = sb[, "lo"], sim_hi = sb[, "hi"])
  ex <- which(sb[, "lo"] > 0 | sb[, "hi"] < 0) - 1
  cat(sprintf("  %-42s h=12 %.4f, pointwise [%.4f, %.4f], simultaneous [%.4f, %.4f]; simultaneous band excludes zero at h = %s\n",
              spec_lab[[s]], pe_g[LP_H + 1], pw[LP_H + 1, 1], pw[LP_H + 1, 2], sb[LP_H + 1, "lo"], sb[LP_H + 1, "hi"],
              if (length(ex)) paste(ex, collapse = " ") else "none"))
}
gaps <- bind_rows(gaps)

cat("\n== Coefficients on the window controls (Driscoll-Kraay s.e.); TIGHT and migration summed over the window ==\n")
print(wcoef |> filter(h %in% SHOW_H) |> mutate(spec = spec_lab[spec], t = b / se,
                                               across(c(b, se, t), ~ round(.x, 4))), row.names = FALSE)

cat("\n== Without the shocks of 2021 (point estimates) ==\n")
fr21 <- lapply(lp_frames, function(x) x[floor(as.numeric(x$quarter)) != 2021, , drop = FALSE])
pe21 <- est_all(fr21)
for (s in names(specs)) {
  cat(sprintf("  %-42s %s\n", spec_lab[[s]], paste(sprintf("h=%d price %.4f nl %.4f cpi %.4f gap %.4f", SHOW_H[-1],
              pe21[SHOW_H[-1] + 1, "price", s], pe21[SHOW_H[-1] + 1, "nl", s], pe21[SHOW_H[-1] + 1, "cpi", s],
              pe21[SHOW_H[-1] + 1, "nl", s] - pe21[SHOW_H[-1] + 1, "cpi", s]), collapse = "; ")))
}
# ---- Five cities: prices and CPI rents, the projections of Figure 4 -----------------

d5 <- panel |> arrange(city, quarter) |> group_by(city) |>
  mutate(l_rent = log(rents), l_price = log(prop_price),
         dr = l_rent - lagq(l_rent, quarter), dp = l_price - lagq(l_price, quarter),
         dw = log(wpi) - lagq(log(wpi), quarter),
         di = log(inv_commit_sa) - lagq(log(inv_commit_sa), quarter),
         dc = cash_rate - lagq(cash_rate, quarter),
         tight_l1 = lagq(tightness, quarter), dc_l1 = lagq(dc, quarter)) |>
  ungroup()
sd5 <- d5 |> filter(is.finite(tight_l1), is.finite(dr), is.finite(dp), is.finite(dw), is.finite(di)) |>
  pull(di) |> sd()        # as sd(est$di) in 02c
d5$qid <- as.integer(factor(as.numeric(d5$quarter)))
for (j in seq_len(LP_LAGS)) {
  d5 <- d5 |> group_by(city) |>
    mutate("di_l{j}" := lagq(di, quarter, j), "dp_l{j}" := lagq(dp, quarter, j),
           "dr_l{j}" := lagq(dr, quarter, j)) |> ungroup()
}
key5 <- c(price = "dp", cpi = "dr"); lev5 <- c(price = "l_price", cpi = "l_rent")
ctrl5 <- function(k) c("di", paste0("di_l", seq_len(LP_LAGS)), paste0(key5[[k]], "_l", seq_len(LP_LAGS)),
                       "tight_l1", "dc_l1")
xcols5 <- function(k, s, h) c(ctrl5(k), if (h > 0) specs[[s]])
frames5 <- lapply(setNames(names(key5), names(key5)), function(k) lapply(0:LP_H, function(h) {
  x <- d5 |> group_by(city) |>
    mutate(lhs = leadq(.data[[lev5[[k]]]], quarter, h) - lagq(.data[[lev5[[k]]]], quarter),
           w_tight = win_sum(tightness, quarter, h), w_mig = win_sum(mig, quarter, h),
           w_cash  = if (h == 0) 0 else leadq(cash_rate, quarter, h - 1) - lagq(cash_rate, quarter)) |>
    ungroup() |> as.data.frame()
  keep <- stats::complete.cases(x[, c("lhs", ctrl5(k))])
  out <- x[keep & stats::complete.cases(x[, win_vars]), c("city", "qid", "quarter", "lhs", ctrl5(k), win_vars)]
  attr(out, "lost") <- sum(keep) - nrow(out)
  out
}))
est5 <- function(fr5) {
  out <- array(NA_real_, c(LP_H + 1, length(key5), length(specs)),
               dimnames = list(as.character(0:LP_H), names(key5), names(specs)))
  for (k in names(key5)) for (i in seq_len(LP_H + 1)) {
    x <- fr5[[k]][[i]]
    if (nrow(x) < 30) next
    for (s in names(specs)) out[i, k, s] <- sd5 * within_coef(x$lhs, as.matrix(x[, xcols5(k, s, i - 1)]), x$city)
  }
  out
}
pe5 <- est5(frames5)
se5 <- pe5; se5[] <- NA_real_
for (k in names(key5)) for (i in seq_len(LP_H + 1)) for (s in names(specs)) {
  x  <- frames5[[k]][[i]]
  Px <- pdata.frame(x[, setdiff(names(x), "quarter")], index = c("city", "qid"))
  m  <- plm(as.formula(paste("lhs ~", paste(xcols5(k, s, i - 1), collapse = " + "))), data = Px, model = "within")
  se5[i, k, s] <- sd5 * sqrt(plm::vcovSCC(m, type = "HC0", maxlag = 4)["di", "di"])
}
set.seed(BOOT_SEED)
Q5 <- sort(unique(frames5$price[[1]]$qid)); TQ5 <- length(Q5); nb5 <- ceiling(TQ5 / BOOT_BLOCK)
rows5 <- lapply(frames5, function(fk) lapply(fk, function(x) split(seq_len(nrow(x)), x$qid)))
draws5 <- array(NA_real_, c(BOOT_B, dim(pe5)), dimnames = c(list(NULL), dimnames(pe5)))
for (b in seq_len(BOOT_B)) {
  st <- sample.int(TQ5 - BOOT_BLOCK + 1, nb5, replace = TRUE)
  qq <- as.character(Q5[as.vector(outer(0:(BOOT_BLOCK - 1), st, "+"))][seq_len(TQ5)])
  fb <- lapply(setNames(names(key5), names(key5)), function(k) lapply(seq_len(LP_H + 1), function(i) {
    frames5[[k]][[i]][unlist(rows5[[k]][[i]][qq], use.names = FALSE), , drop = FALSE]
  }))
  draws5[b, , , ] <- est5(fb)
}
ok5 <- apply(draws5, 1, function(z) all(is.finite(z)))
D5  <- draws5[ok5, , , , drop = FALSE]

cat("\n== Five cities: prices and CPI rents (Figure 4; the targets of the model matching) ==\n")
cat(sprintf("Shock %.4f log points; rows by horizon, prices: %s; CPI rents: %s\n", sd5,
            paste(sapply(frames5$price, nrow), collapse = " "), paste(sapply(frames5$cpi, nrow), collapse = " ")))
cat("City-quarters lost for lack of window data:", sum(sapply(frames5, function(fk) sapply(fk, attr, "lost"))), "\n")
cat(sprintf("Check against 02c section C (prices 0.0335, CPI rents 0.0182 at h = 12): %.4f, %.4f\n",
            pe5[LP_H + 1, "price", "base"], pe5[LP_H + 1, "cpi", "base"]))
for (s in names(specs)) {
  cat(sprintf("  %-42s %s\n", spec_lab[[s]], paste(sprintf("h=%d price %.4f (%.4f) cpi %.4f (%.4f)", SHOW_H[-1],
              pe5[SHOW_H[-1] + 1, "price", s], se5[SHOW_H[-1] + 1, "price", s],
              pe5[SHOW_H[-1] + 1, "cpi", s], se5[SHOW_H[-1] + 1, "cpi", s]), collapse = "; ")))
}
cat("Change in the response when the window control is added, 90 percent bootstrap intervals:\n")
chg5 <- list()
for (s in setdiff(names(specs), "base")) for (k in names(key5)) {
  dd <- D5[, , k, s] - D5[, , k, "base"]; pe_d <- pe5[, k, s] - pe5[, k, "base"]; ci <- t(apply(dd, 2, q90))
  chg5[[length(chg5) + 1]] <- data.frame(spec = s, outcome = k, h = 0:LP_H, change = pe_d, lo = ci[, 1], hi = ci[, 2])
  cat(sprintf("  %-42s %-5s %s\n", spec_lab[[s]], k, paste(sprintf("h=%d %+.4f [%+.4f, %+.4f]", SHOW_H[-1],
              pe_d[SHOW_H[-1] + 1], ci[SHOW_H[-1] + 1, 1], ci[SHOW_H[-1] + 1, 2]), collapse = "; ")))
}
chg5 <- bind_rows(chg5)
cat("Rent response relative to the price response at h = 12:",
    paste(sprintf("%s %.2f", names(specs), pe5[LP_H + 1, "cpi", ] / pe5[LP_H + 1, "price", ]), collapse = "; "), "\n")
fr5_21 <- lapply(frames5, function(fk) lapply(fk, function(x) x[floor(as.numeric(x$quarter)) != 2021, , drop = FALSE]))
pe5_21 <- est5(fr5_21)
cat("Without the shocks of 2021 (point estimates):\n")
for (s in names(specs)) {
  cat(sprintf("  %-42s %s\n", spec_lab[[s]], paste(sprintf("h=%d price %.4f cpi %.4f", SHOW_H[-1],
              pe5_21[SHOW_H[-1] + 1, "price", s], pe5_21[SHOW_H[-1] + 1, "cpi", s]), collapse = "; ")))
}
sink()

tab5 <- bind_rows(lapply(names(specs), function(s) bind_rows(lapply(names(key5), function(k) {
  data.frame(spec = s, outcome = k, h = 0:LP_H, b = pe5[, k, s], se = se5[, k, s])
})))) |> left_join(chg5 |> rename(change_lo = lo, change_hi = hi), by = c("spec", "outcome", "h"))
write.csv(tab5, file.path(OUTDIR, "window_tightness_5city.csv"), row.names = FALSE)

out <- tab |> left_join(chg |> rename(change_lo = lo, change_hi = hi), by = c("spec", "outcome", "h")) |>
  left_join(gaps |> rename(gap_pw_lo = pw_lo, gap_pw_hi = pw_hi, gap_sim_lo = sim_lo, gap_sim_hi = sim_hi) |>
              mutate(outcome = "nl"), by = c("spec", "outcome", "h"))
write.csv(out, file.path(OUTDIR, "window_tightness_lp.csv"), row.names = FALSE)

# ---- Figure ---------------------------------------------------------------------------
# One panel per outcome; the baseline response with its 90 percent Driscoll-Kraay
# band, and the response with each window control. Four cities (02f N6) and five
# cities (Figure 4). Colours from the reference
# categorical palette; line types repeat the identity.
pal <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), spec_lab)
lty <- setNames(c("solid", "dashed", "dotted", "longdash"), spec_lab)
make_fig <- function(tb, outcomes) {
  f <- tb |> mutate(spec = factor(spec_lab[spec], spec_lab),
                    outcome = factor(outcome, names(outcomes), unname(outcomes)),
                    lo = ifelse(spec == spec_lab[["base"]], b - qnorm(0.95) * se, NA),
                    hi = ifelse(spec == spec_lab[["base"]], b + qnorm(0.95) * se, NA))
  ggplot(f, aes(h, b)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(data = f |> filter(!is.na(lo)), aes(ymin = lo, ymax = hi), fill = pal[[1]], alpha = 0.13) +
    geom_line(aes(colour = spec, linetype = spec), linewidth = 0.8) +
    facet_wrap(~ outcome) +
    scale_x_continuous(breaks = seq(0, LP_H, 4)) +
    scale_colour_manual(values = pal) + scale_linetype_manual(values = lty) +
    labs(x = "Quarters after the credit innovation", y = "Cumulative response, log points",
         colour = NULL, linetype = NULL) +
    guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          legend.key.width = grid::unit(2.2, "lines"))
}
ggsave(file.path(OUTDIR, "fig_window_tightness.png"),
       make_fig(tab, c(price = "Prices", nl = "New-lease rents", cpi = "CPI rents")),
       width = 6.5, height = 3.6, dpi = 300)
ggsave(file.path(OUTDIR, "fig_window_tightness_5city.png"),
       make_fig(tab5, c(price = "Prices", cpi = "CPI rents")), width = 6.5, height = 3.6, dpi = 300)
cat("Wrote", file.path(OUTDIR, "window_tightness.txt"), ", window_tightness_lp.csv, window_tightness_5city.csv,\n",
    "fig_window_tightness.png and fig_window_tightness_5city.png\n")
