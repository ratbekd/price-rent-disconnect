# =============================================================================
# 01c_sydney_bond_index.R -- a mix-adjusted Sydney new-lease index from bond records
#
# The paper's Sydney series (01b_new_lease_rents.R) chains DCJ's Greater Sydney
# median rents in four bedroom cells with fixed weights. It holds the bedroom
# mix fixed but not location or dwelling type. In 2020 inner-city flats lost
# tenants and in 2022 they regained them, so a shift in where and what was let
# could move the medians without any rent changing. This script builds Sydney
# indices from the record-level bond lodgements and checks how much of the
# 2020-23 movement in the paper's series survives a fixed mix.
#
# Indices (quarterly log changes, only between consecutive quarters that both
# have records):
#   replica   01b's method on the records: medians for 1, 2, 3 and 4+
#             bedrooms, all dwelling types, fixed weights (bond shares)
#   strat     stratified medians: cells of postcode x dwelling type (F, H, T)
#             x bedrooms (1, 2, 3, 4+); log change of each cell's median for
#             cells with at least MIN_N bonds in both quarters; fixed weights
#             (each cell's share of all bonds); a change needs half the weight
#   hedonic   chained time-dummy regression on log rent with cell fixed effects
#             (postcode x type F/H/T/O x bedrooms 0..5+), estimated on each
#             pair of consecutive quarters; rents trimmed at the 0.5th and
#             99.5th percentiles within quarter and bedrooms
#
# Inputs (run from the repository folder):
#   raw_rev/nsw/bonds/RentalBond_Lodgements_Year_YYYY.xlsx  (GIPA 26/52455
#       for 2016-2020; NSW Fair Trading's public annual files from 2021;
#       any file name with "lodgement" in it is read)
#   raw_rev/nsw/dcj_xlsx/*rent-tables*.xlsx (optional): a DCJ rent tables
#       workbook; its postcode sheet gives DCJ's Greater Sydney postcodes.
#       Without it the script uses an approximate postcode range (GSYD_APPROX).
#   clean_rev/new_lease_rents.csv (01b)
# Outputs:
#   output/sydney_bond/sydney_bond_index.csv   one row per quarter and index
#   output/sydney_bond/sydney_bond_checks.txt  coverage, comparison, mix shares
#   clean_rev/new_lease_rents_syd_strat.csv    new_lease_rents.csv with Sydney's
#   clean_rev/new_lease_rents_syd_hedonic.csv  changes replaced wherever the
#                                              records cover both quarters
#   output/sydney_bond/sydney_bond_changes.csv, sydney_bond_mix.csv and
#   bonds_clean.rds, for 01d_sydney_bond_plots.R
# Version 4, 8 December 2026: prints every row; adds cumulative changes by
# period; saves the cleaned records and tables for 01d_sydney_bond_plots.R;
# separate seasonal factors before and from the swapped quarters, as in 01b v7.
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
})

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

BOND_DIR  <- file.path("raw_rev", "nsw", "bonds")
DCJ_DIR   <- file.path("raw_rev", "nsw", "dcj_xlsx")
CLEAN_REV <- "clean_rev"
OUT       <- file.path("output", "sydney_bond")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MIN_N     <- 20      # bonds per cell in each quarter for the stratified medians
MIN_COVER <- 0.5     # weight share a quarter's change needs, as in 01b
RENT_MIN  <- 50; RENT_MAX <- 5000   # weekly rent bounds before trimming
# Approximate Greater Sydney (ABS GCCSA) when no DCJ postcode list is supplied:
# Sydney metro, Central Coast, Wollondilly, Blue Mountains and Hawkesbury.
GSYD_APPROX <- c(2000:2249, 2250:2263, 2555:2574, 2745:2786)
INNER <- 2000:2050   # rough inner-city postcodes, for the mix shares only

checks <- file.path(OUT, "sydney_bond_checks.txt")
cat("01c_sydney_bond_index.R, run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n", file = checks)
note <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = checks, append = TRUE) }
qn_of  <- function(y, q) 4L * as.integer(y) + as.integer(q) - 1L
q_lab  <- function(qn) sprintf("%dQ%d", qn %/% 4L, qn %% 4L + 1L)

# ---- Read the bond records ---------------------------------------------------------

read_bonds <- function(f) {
  sh  <- excel_sheets(f)[1]
  top <- read_excel(f, sheet = sh, col_names = FALSE, n_max = 30, .name_repair = "minimal")
  hr  <- which(apply(top, 1, function(r) any(tolower(trimws(r)) == "postcode")))[1]
  if (is.na(hr)) stop("No header row with 'Postcode' in ", basename(f))
  x <- read_excel(f, sheet = sh, skip = hr - 1, col_types = "text", .name_repair = "minimal")
  nm <- tolower(gsub("[^a-z]", "", tolower(names(x))))
  pick <- function(rx) { k <- grep(rx, nm); if (length(k) != 1) stop("Column '", rx, "' in ", basename(f)); x[[k]] }
  dt_raw <- pick("lodgement|date")
  dnum <- suppressWarnings(as.numeric(dt_raw))
  date <- as.Date(ifelse(is.finite(dnum), as.Date(dnum, origin = "1899-12-30"),
                         as.Date(dt_raw, tryFormats = c("%Y-%m-%d", "%d/%m/%Y", "%d-%m-%Y"), optional = TRUE)))
  data.frame(date = date,
             postcode = suppressWarnings(as.integer(pick("postcode"))),
             type = toupper(trimws(pick("dwelling"))),
             beds = toupper(trimws(pick("bedroom"))),
             rent = suppressWarnings(as.numeric(pick("rent"))),
             file = basename(f))
}

files <- list.files(BOND_DIR, pattern = "lodgement.*\\.xlsx$", ignore.case = TRUE, full.names = TRUE)
if (!length(files)) stop("No bond lodgement workbooks in ", BOND_DIR)
raw <- bind_rows(lapply(files, read_bonds))
note("Read ", nrow(raw), " records from ", length(files), " files: ", paste(basename(files), collapse = ", "))
if (any(is.na(raw$date))) note("  ", sum(is.na(raw$date)), " records with an unreadable date dropped")

# ---- Greater Sydney postcodes ----------------------------------------------------------

dcj_postcodes <- function(dir) {
  fs <- list.files(dir, pattern = "rent.?tables.*\\.xlsx?$", ignore.case = TRUE, full.names = TRUE)
  for (f in rev(sort(fs))) {
    sh <- grep("post", excel_sheets(f), ignore.case = TRUE, value = TRUE)
    for (s in sh) {
      x <- tryCatch(read_excel(f, sheet = s, col_names = FALSE, col_types = "text", .name_repair = "minimal"),
                    error = function(e) NULL)
      if (is.null(x)) next
      gs <- apply(x, 1, function(r) any(grepl("^greater sydney$", tolower(trimws(r)))))
      pc <- apply(x, 1, function(r) { v <- suppressWarnings(as.integer(r)); v[!is.na(v) & v >= 2000 & v <= 2999][1] })
      out <- sort(unique(pc[gs & !is.na(pc)]))
      if (length(out) > 100) return(list(pc = out, src = paste0(basename(f), ", sheet ", s)))
    }
  }
  NULL
}
dcj <- if (dir.exists(DCJ_DIR)) dcj_postcodes(DCJ_DIR) else NULL
if (is.null(dcj)) {
  GSYD <- GSYD_APPROX
  note("Greater Sydney: APPROXIMATE postcode range (no DCJ rent tables workbook with a postcode sheet in ",
       DCJ_DIR, "): ", length(GSYD), " postcodes")
} else {
  GSYD <- dcj$pc
  note("Greater Sydney: ", length(GSYD), " postcodes from ", dcj$src)
}

# ---- Clean ---------------------------------------------------------------------------

b <- raw |>
  filter(!is.na(date), postcode %in% GSYD) |>
  mutate(qn = qn_of(format(date, "%Y"), (as.integer(format(date, "%m")) - 1) %/% 3 + 1),
         nbeds = suppressWarnings(as.integer(beds)))
n0 <- nrow(b)
b <- b |> filter(is.finite(rent), rent >= RENT_MIN, rent <= RENT_MAX, !is.na(nbeds))
note("Greater Sydney records ", n0, "; with known bedrooms and rent in [", RENT_MIN, ", ", RENT_MAX, "]: ", nrow(b))
b <- b |>
  mutate(bed4 = ifelse(nbeds >= 4, "4+", as.character(nbeds)),
         bed5 = ifelse(nbeds >= 5, "5+", as.character(nbeds)),
         lr = log(rent)) |>
  group_by(qn, bed5) |>
  mutate(keep = lr >= quantile(lr, 0.005) & lr <= quantile(lr, 0.995)) |>
  ungroup()

qs <- sort(unique(b$qn))
pairs <- qs[(qs - 1L) %in% qs]
note("Quarters with records: ", paste(q_lab(qs), collapse = " "))
note("Quarterly changes available (both quarters in the records): ", length(pairs))

# ---- Indices -----------------------------------------------------------------------------

chain_medians <- function(d, cellvar, min_n, w) {
  m <- d |> group_by(qn, cell = .data[[cellvar]]) |>
    summarise(med = median(rent), n = n(), .groups = "drop")
  bind_rows(lapply(pairs, function(q) {
    x <- inner_join(m |> filter(qn == q), m |> filter(qn == q - 1L), by = "cell", suffix = c("", "_0")) |>
      filter(n >= min_n, n_0 >= min_n) |>
      inner_join(w, by = "cell")
    cover <- sum(x$w)
    data.frame(qn = q, dlog = if (cover >= MIN_COVER) sum(x$w * log(x$med / x$med_0)) / cover else NA_real_,
               cover = cover, n_cells = nrow(x))
  }))
}

# replica: 01b's four bedroom cells, all dwelling types
rep_d <- b |> filter(nbeds >= 1)
w_rep <- rep_d |> count(cell = bed4) |> transmute(cell, w = n / sum(n))
idx_rep <- chain_medians(rep_d, "bed4", 1, w_rep) |> mutate(index = "replica")

# strat: postcode x type (F, H, T) x bedrooms (1, 2, 3, 4+)
st_d <- b |> filter(nbeds >= 1, type %in% c("F", "H", "T")) |> mutate(cell = paste(postcode, type, bed4))
w_st <- st_d |> count(cell) |> transmute(cell, w = n / sum(n))
idx_st <- chain_medians(st_d, "cell", MIN_N, w_st) |> mutate(index = "strat")

# hedonic: chained time dummy with cell fixed effects
he_d <- b |> filter(keep, type %in% c("F", "H", "T", "O")) |> mutate(cell = paste(postcode, type, bed5))
idx_he <- bind_rows(lapply(pairs, function(q) {
  x <- he_d |> filter(qn %in% c(q - 1L, q)) |> mutate(D = as.numeric(qn == q))
  x <- x |> group_by(cell) |> filter(n_distinct(qn) == 2) |>
    mutate(y = lr - mean(lr), z = D - mean(D)) |> ungroup()
  bhat <- sum(x$y * x$z) / sum(x$z^2)
  e <- x$y - bhat * x$z
  # cluster-robust s.e. by cell
  s <- tapply(x$z * e, x$cell, sum)
  data.frame(qn = q, dlog = bhat, se = sqrt(sum(s^2)) / sum(x$z^2), cover = NA_real_,
             n_cells = n_distinct(x$cell), n_obs = nrow(x))
})) |> mutate(index = "hedonic")

idx <- bind_rows(idx_rep, idx_st, idx_he) |> mutate(quarter = q_lab(qn))
write.csv(idx, file.path(OUT, "sydney_bond_index.csv"), row.names = FALSE)

# ---- Compare with the paper's Sydney series --------------------------------------------

nl <- read.csv(file.path(CLEAN_REV, "new_lease_rents.csv"))
paper <- nl |> filter(city == "Sydney") |> transmute(qn = qn_of(year, qtr), paper = dlog)
cmp <- idx |> select(qn, index, dlog) |> pivot_wider(names_from = index, values_from = dlog) |>
  left_join(paper, by = "qn") |> arrange(qn) |> mutate(quarter = q_lab(qn))

note("\n== Quarterly log changes: paper's Sydney series (DCJ medians) and the record-based indices ==")
out_tab <- cmp |> transmute(quarter, paper, replica, strat, hedonic,
                            hedonic_se = idx_he$se[match(qn, idx_he$qn)]) |>
  mutate(across(-quarter, ~ round(.x, 4))) |> as.data.frame()
capture.output(print(out_tab, row.names = FALSE), file = checks, append = TRUE); print(out_tab, row.names = FALSE)
for (k in c("replica", "strat", "hedonic")) {
  ok <- is.finite(cmp$paper) & is.finite(cmp[[k]])
  note(sprintf("  %-8s vs paper: %d quarters, correlation %.3f, mean difference %+.4f, mean absolute difference %.4f",
               k, sum(ok), cor(cmp$paper[ok], cmp[[k]][ok]), mean(cmp[[k]][ok] - cmp$paper[ok]),
               mean(abs(cmp[[k]][ok] - cmp$paper[ok]))))
}

# Cumulative change over runs of consecutive quarters
runs <- split(pairs, cumsum(c(1, diff(pairs) != 1)))
note("\n== Cumulative log change over each run of consecutive quarters ==")
for (r in runs) {
  x <- cmp |> filter(qn %in% r)
  note(sprintf("  %s to %s: paper %+.4f, replica %+.4f, strat %+.4f, hedonic %+.4f", q_lab(min(r) - 1L), q_lab(max(r)),
               sum(x$paper), sum(x$replica), sum(x$strat), sum(x$hedonic)))
}

# Cumulative change by period (quarters whose change is in the period)
periods <- list(`2016-19` = c(2016, 2019), `2020-21` = c(2020, 2021), `2022-23` = c(2022, 2023), `2024-25` = c(2024, 2025))
note("\n== Cumulative log change by period (changes into quarters of the period) ==")
for (nm in names(periods)) {
  x <- cmp |> filter(qn %/% 4L >= periods[[nm]][1], qn %/% 4L <= periods[[nm]][2])
  if (!nrow(x)) next
  note(sprintf("  %s (%d changes): paper %+.4f, replica %+.4f, strat %+.4f, hedonic %+.4f; hedonic minus paper %+.4f",
               nm, nrow(x), sum(x$paper), sum(x$replica), sum(x$strat), sum(x$hedonic), sum(x$hedonic) - sum(x$paper)))
}

# ---- Mix of new bonds ------------------------------------------------------------------
note("\n== Mix of new bonds by quarter (Greater Sydney, cleaned) ==")
mix <- b |> group_by(qn) |>
  summarise(bonds = n(), flats = mean(type == "F"), inner = mean(postcode %in% INNER),
            one_bed = mean(nbeds <= 1), median_rent = median(rent), .groups = "drop") |>
  mutate(quarter = q_lab(qn), across(c(flats, inner, one_bed), ~ round(.x, 3))) |>
  select(quarter, bonds, flats, inner, one_bed, median_rent) |> as.data.frame()
capture.output(print(mix, row.names = FALSE), file = checks, append = TRUE); print(mix, row.names = FALSE)
note("inner: postcodes ", min(INNER), "-", max(INNER), " (rough inner city); one_bed: studios and one bedroom")

# ---- Save for 01d_sydney_bond_plots.R -------------------------------------------------
write.csv(cmp |> select(qn, quarter, paper, replica, strat, hedonic), file.path(OUT, "sydney_bond_changes.csv"), row.names = FALSE)
write.csv(b |> group_by(qn) |>
            summarise(bonds = n(), flats = mean(type == "F"), houses = mean(type == "H"),
                      inner = mean(postcode %in% INNER), one_bed = mean(nbeds <= 1),
                      median_rent = median(rent), .groups = "drop") |> mutate(quarter = q_lab(qn)),
          file.path(OUT, "sydney_bond_mix.csv"), row.names = FALSE)
saveRDS(b |> select(qn, postcode, type, nbeds, bed4, bed5, rent, lr, keep),
        file.path(OUT, "bonds_clean.rds"))

# ---- Sydney series with the record-based changes swapped in ---------------------------
# Seasonal adjustment as in 01b's finish_index() (version 7): subtract the mean
# change of each quarter of the year and add back the mean change, separately
# before and from the first quarter taken from the bond records, because the
# source changes there. The level starts from the paper's first Sydney index value.
swap <- function(k) {
  rep_q <- cmp |> filter(is.finite(.data[[k]])) |> select(qn, new = all_of(k))
  syd <- nl |> filter(city == "Sydney") |> mutate(qn = qn_of(year, qtr)) |>
    left_join(rep_q, by = "qn") |>
    mutate(swapped = is.finite(new), dlog = ifelse(swapped, new, dlog)) |>
    arrange(qn) |>
    mutate(per = qn >= min(qn[swapped])) |>
    group_by(per) |>
    mutate(dlog_sa = dlog - ave(dlog, qtr, FUN = function(v) mean(v, na.rm = TRUE)) + mean(dlog, na.rm = TRUE)) |>
    ungroup() |> select(-per) |> arrange(qn)
  i0 <- which(!is.na(syd$index))[1]
  lv  <- cumsum(ifelse(is.na(syd$dlog), 0, syd$dlog));    lv  <- lv - lv[i0]
  lvs <- cumsum(ifelse(is.na(syd$dlog_sa), 0, syd$dlog_sa)); lvs <- lvs - lvs[i0]
  syd$index <- syd$index[i0] * exp(lv); syd$index_sa <- syd$index_sa[i0] * exp(lvs)
  syd$index[seq_len(i0 - 1)] <- NA; syd$index_sa[seq_len(i0 - 1)] <- NA
  out <- bind_rows(nl |> filter(city != "Sydney"), syd |> select(all_of(names(nl))))
  f <- file.path(CLEAN_REV, paste0("new_lease_rents_syd_", k, ".csv"))
  write.csv(out, f, row.names = FALSE)
  note(sprintf("Wrote %s: Sydney changes replaced in %d quarters (%s to %s)", f, sum(syd$swapped),
               q_lab(min(syd$qn[syd$swapped])), q_lab(max(syd$qn[syd$swapped]))))
}
note("")
invisible(lapply(c("strat", "hedonic"), swap))
