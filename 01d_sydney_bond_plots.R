# =============================================================================
# 01d_sydney_bond_plots.R -- exploratory plots for the Sydney bond-record check
#
# Reads what 01c_sydney_bond_index.R saves and draws seven figures:
#   1 fig_syd_levels.png        the four Sydney indices as log levels
#   2 fig_syd_changes.png       quarterly change: mix-adjusted (hedonic and
#                               stratified) against the paper's series
#   3 fig_syd_seasonal.png      quarterly changes by quarter of the year: how
#                               much of the paper's seasonal swing is mix
#   4 fig_syd_mix.png           mix of new bonds over time (small multiples)
#   5 fig_syd_mix_vs_diff.png   paper minus hedonic change against the change
#                               in the flat and inner-city shares
#   6 fig_syd_postcode.png      postcodes: fixed-mix rent change over
#                               Y0-Y1 against Y1-Y2 (default 2019-21, 2021-23)
#   7 fig_syd_postcode_flats.png postcodes: Y1-Y2 change against the share of
#                               flats among their bonds in Y0
# and writes the postcode table to postcode_changes.csv.
#
# Periods (colour and shape): 2016-19, 2020-21, 2022-23, 2024-25.
# Colours: the reference categorical palette (blue, orange, aqua, yellow),
# checked for colour-vision separation; shapes or line types repeat the
# identity, because three of the four are light against white.
#
# Run from the repository folder after 01c_sydney_bond_index.R.
# Writes: output/sydney_bond/fig_syd_*.png, postcode_changes.csv
# Version 1, 8 December 2026.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

OUT <- file.path("output", "sydney_bond")
need <- file.path(OUT, c("sydney_bond_changes.csv", "sydney_bond_mix.csv", "bonds_clean.rds"))
if (!all(file.exists(need))) stop("Run 01c_sydney_bond_index.R (version 3 or later) first; missing ",
                                  paste(need[!file.exists(need)], collapse = ", "), call. = FALSE)

Y0 <- 2019; Y1 <- 2021; Y2 <- 2023     # postcode comparison years
MIN_CELL <- 10                         # bonds per postcode cell in each of the three years
MIN_PC   <- 100                        # bonds per postcode over the three years
INNER    <- 2000:2050                  # as in 01c

PAL  <- c("2016-19" = "#257de0", "2020-21" = "#f47230", "2022-23" = "#00b894", "2024-25" = "#f2a600")
SHP  <- c("2016-19" = 16, "2020-21" = 17, "2022-23" = 15, "2024-25" = 18)
INK  <- "#191919"; INK2 <- "#666666"
period_of <- function(qn) {
  y <- qn %/% 4L
  factor(ifelse(y <= 2019, "2016-19", ifelse(y <= 2021, "2020-21", ifelse(y <= 2023, "2022-23", "2024-25"))),
         levels = names(PAL))
}
q_date <- function(qn) (qn %/% 4L) + (qn %% 4L) / 4
th <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
        plot.title = element_text(colour = INK, face = "bold", size = 11),
        plot.subtitle = element_text(colour = INK2), plot.caption = element_text(colour = INK2, hjust = 0),
        legend.position = "bottom", legend.text = element_text(colour = INK), strip.text = element_text(colour = INK))
save <- function(g, f, w = 6.5, h = 4.2) {
  ggsave(file.path(OUT, f), g, width = w, height = h, dpi = 300, bg = "white")
  cat("Wrote", file.path(OUT, f), "\n")
}
use_repel <- requireNamespace("ggrepel", quietly = TRUE)
label_layer <- function(data, ...) {
  if (use_repel) ggrepel::geom_text_repel(data = data, ..., size = 2.7, colour = INK2, min.segment.length = 0,
                                          seed = 1, max.overlaps = 20)
  else geom_text(data = data, ..., size = 2.7, colour = INK2, vjust = -0.8, check_overlap = TRUE)
}

ch  <- read.csv(file.path(OUT, "sydney_bond_changes.csv")) |> arrange(qn) |> mutate(period = period_of(qn))
mix <- read.csv(file.path(OUT, "sydney_bond_mix.csv")) |> arrange(qn) |> mutate(period = period_of(qn))
b   <- readRDS(file.path(OUT, "bonds_clean.rds"))

# ---- 1. Levels -----------------------------------------------------------------------
# Cumulative log change within each run of consecutive quarters, from 0 at the
# start of the run; a gap in the records starts a new run.
lv <- ch |> mutate(run = cumsum(c(1, diff(qn) != 1))) |>
  pivot_longer(c(paper, replica, strat, hedonic), names_to = "index", values_to = "dl") |>
  group_by(index, run) |> arrange(qn, .by_group = TRUE) |>
  group_modify(~ bind_rows(tibble(qn = .x$qn[1] - 1L, dl = 0), .x |> select(qn, dl))) |>
  mutate(level = cumsum(dl)) |> ungroup() |>
  mutate(index = factor(index, c("paper", "replica", "strat", "hedonic"),
                        c("Paper (DCJ medians)", "Replica from records", "Stratified medians", "Hedonic")))
lpal <- setNames(unname(PAL), levels(lv$index)); llty <- setNames(c("solid", "dotted", "dashed", "longdash"), levels(lv$index))
g1 <- ggplot(lv, aes(q_date(qn), level, colour = index, linetype = index, group = interaction(index, run))) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = lpal) + scale_linetype_manual(values = llty) +
  labs(title = "Sydney new-lease rents: the paper's series and the record-based indices",
       subtitle = "Cumulative log change from the first quarter of each run of records",
       x = NULL, y = "Log change", colour = NULL, linetype = NULL) + th +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save(g1, "fig_syd_levels.png")

# ---- 2. Quarterly changes: mix-adjusted against the paper ------------------------------
sc <- ch |> pivot_longer(c(hedonic, strat), names_to = "index", values_to = "adj") |>
  mutate(index = factor(index, c("hedonic", "strat"), c("Hedonic", "Stratified medians")),
         diff = adj - paper)
lab2 <- sc |> group_by(index) |> slice_max(abs(diff), n = 5) |> ungroup() |> mutate(lab = quarter)
r2 <- sc |> group_by(index) |> summarise(r = cor(paper, adj, use = "complete.obs"), .groups = "drop") |>
  mutate(txt = sprintf("r = %.2f", r))
lim <- range(c(sc$paper, sc$adj), na.rm = TRUE)
g2 <- ggplot(sc, aes(paper, adj)) +
  geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.3, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.3) +
  geom_point(aes(colour = period, shape = period), size = 2.4, stroke = 0) +
  label_layer(lab2, aes(label = lab)) +
  geom_text(data = r2, aes(x = lim[1], y = lim[2], label = txt), hjust = 0, vjust = 1, size = 3, colour = INK) +
  facet_wrap(~ index) + coord_equal(xlim = lim, ylim = lim) +
  scale_colour_manual(values = PAL, drop = FALSE) + scale_shape_manual(values = SHP, drop = FALSE) +
  labs(title = "Quarterly change in Sydney new-lease rents",
       subtitle = "Mix-adjusted indices against the paper's series\nDashed line: equal changes; labels: the five largest differences",
       x = "Paper's series (DCJ medians), log change", y = "Record-based index, log change",
       colour = NULL, shape = NULL) + th
save(g2, "fig_syd_changes.png", h = 4.4)

# ---- 3. Seasonality --------------------------------------------------------------------
se <- ch |> mutate(qtr = paste0("Q", qn %% 4L + 1L)) |>
  pivot_longer(c(paper, hedonic), names_to = "index", values_to = "dl") |>
  mutate(index = factor(index, c("paper", "hedonic"), c("Paper (DCJ medians)", "Hedonic")))
sem <- se |> group_by(index, qtr) |> summarise(m = mean(dl, na.rm = TRUE), .groups = "drop")
spal <- setNames(unname(PAL[1:2]), levels(se$index))
g3 <- ggplot(se, aes(qtr, dl, colour = index, shape = index)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) +
  geom_point(position = position_dodge(width = 0.5), size = 2, alpha = 0.55, stroke = 0) +
  geom_point(data = sem, aes(y = m), position = position_dodge(width = 0.5), size = 4.5, stroke = 0) +
  scale_colour_manual(values = spal) + scale_shape_manual(values = c(16, 17)) +
  labs(title = "Seasonal pattern of quarterly changes",
       subtitle = "Small points: each quarter; large points: mean for that quarter of the year",
       x = "Quarter of the year", y = "Log change", colour = NULL, shape = NULL) + th
save(g3, "fig_syd_seasonal.png", h = 3.8)

# ---- 4. Mix over time --------------------------------------------------------------------
ml <- mix |> mutate(run = cumsum(c(1, diff(qn) != 1))) |> transmute(qn, run, `New bonds (thousands)` = bonds / 1000, `Share flats` = flats,
                       `Share inner city (2000-2050)` = inner, `Share studios and one bed` = one_bed,
                       `Median weekly rent ($)` = median_rent) |>
  pivot_longer(-c(qn, run)) |> mutate(name = factor(name, unique(name)))
g4 <- ggplot(ml, aes(q_date(qn), value, group = run)) +
  annotate("rect", xmin = 2020, xmax = 2022, ymin = -Inf, ymax = Inf, fill = "#f5f5f5") +
  geom_line(colour = PAL[[1]], linewidth = 0.7) + geom_point(colour = PAL[[1]], size = 0.9) +
  facet_wrap(~ name, scales = "free_y", ncol = 2) +
  labs(title = "What was let: new bonds in Greater Sydney", subtitle = "Shaded: 2020-21",
       x = NULL, y = NULL) + th
save(g4, "fig_syd_mix.png", h = 6)

# ---- 5. Difference between the series against the change in mix --------------------------
dm <- ch |> left_join(mix |> select(qn, flats, inner), by = "qn") |> arrange(qn) |>
  mutate(diff = paper - hedonic,
         d_flats = ifelse(qn - lag(qn) == 1, flats - lag(flats), NA),
         d_inner = ifelse(qn - lag(qn) == 1, inner - lag(inner), NA)) |>
  pivot_longer(c(d_flats, d_inner), names_to = "share", values_to = "dshare") |>
  filter(is.finite(dshare), is.finite(diff)) |>
  mutate(share = factor(share, c("d_flats", "d_inner"), c("Change in share of flats", "Change in inner-city share")))
r5 <- dm |> group_by(share) |> summarise(r = cor(dshare, diff), x = min(dshare), y = max(diff), .groups = "drop") |>
  mutate(txt = sprintf("r = %.2f", r))
g5 <- ggplot(dm, aes(dshare, diff)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = INK2, linewidth = 0.5) +
  geom_point(aes(colour = period, shape = period), size = 2.4, stroke = 0) +
  geom_text(data = r5, aes(x = x, y = y, label = txt), hjust = 0, vjust = 1, size = 3, colour = INK) +
  facet_wrap(~ share, scales = "free_x") +
  scale_colour_manual(values = PAL, drop = FALSE) + scale_shape_manual(values = SHP, drop = FALSE) +
  labs(title = "Where the paper's series and the hedonic index differ",
       subtitle = "Difference against the change in mix; each point is a quarter",
       x = "Change from the previous quarter (share points)", y = "Paper minus hedonic, log change",
       colour = NULL, shape = NULL) + th
save(g5, "fig_syd_mix_vs_diff.png", h = 4)

# ---- 6 and 7. Postcodes ---------------------------------------------------------------------
yrs <- c(Y0, Y1, Y2)
have <- unique(b$qn %/% 4L)
if (all(yrs %in% have)) {
  cells <- b |> mutate(yr = qn %/% 4L) |>
    filter(yr %in% yrs, nbeds >= 1, type %in% c("F", "H", "T")) |>
    group_by(postcode, type, bed4, yr) |> summarise(med = median(rent), n = n(), .groups = "drop") |>
    pivot_wider(names_from = yr, values_from = c(med, n)) |>
    filter(if_all(starts_with("n_"), ~ !is.na(.x) & .x >= MIN_CELL))
  m0 <- paste0("med_", Y0); m1 <- paste0("med_", Y1); m2 <- paste0("med_", Y2)
  pc <- cells |> mutate(w = rowSums(across(starts_with("n_"))),
                        d1 = log(.data[[m1]] / .data[[m0]]), d2 = log(.data[[m2]] / .data[[m1]])) |>
    group_by(postcode) |>
    summarise(d1 = weighted.mean(d1, w), d2 = weighted.mean(d2, w), bonds = sum(w), n_cells = n(), .groups = "drop") |>
    filter(bonds >= MIN_PC)
  fl <- b |> filter(qn %/% 4L == Y0) |> group_by(postcode) |>
    summarise(flat_share = mean(type == "F"), .groups = "drop")
  pc <- pc |> left_join(fl, by = "postcode") |>
    mutate(area = factor(ifelse(postcode %in% INNER, "Inner city (2000-2050)", "Rest of Greater Sydney"),
                         c("Inner city (2000-2050)", "Rest of Greater Sydney")))
  write.csv(pc, file.path(OUT, "postcode_changes.csv"), row.names = FALSE)
  apal <- setNames(unname(PAL[1:2]), levels(pc$area)); ashp <- setNames(c(16, 17), levels(pc$area))
  wr <- function(x, y, w) cov.wt(cbind(x, y), wt = w, cor = TRUE)$cor[1, 2]
  lab6 <- pc |> slice_max(abs(d1) + abs(d2), n = 8) |> mutate(lab = postcode)

  g6 <- ggplot(pc, aes(d1, d2)) +
    geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.3) +
    geom_smooth(aes(weight = bonds), method = "lm", formula = y ~ x, se = FALSE, colour = INK2, linewidth = 0.5) +
    geom_point(aes(size = bonds, colour = area, shape = area), alpha = 0.7, stroke = 0) +
    label_layer(lab6, aes(label = lab)) +
    scale_colour_manual(values = apal) + scale_shape_manual(values = ashp) +
    scale_size_area(max_size = 5, guide = "none") +
    labs(title = sprintf("Sydney postcodes: rent change %d-%d against %d-%d", Y1, Y2, Y0, Y1),
         subtitle = sprintf("Fixed mix (type x bedrooms within postcode); %d postcodes\nPoint size: bonds; weighted r = %.2f",
                            nrow(pc), wr(pc$d1, pc$d2, pc$bonds)),
         x = sprintf("Log change in median rent, %d to %d", Y0, Y1),
         y = sprintf("Log change, %d to %d", Y1, Y2), colour = NULL, shape = NULL) + th
  save(g6, "fig_syd_postcode.png", h = 4.8)

  g7 <- ggplot(pc, aes(flat_share, d2)) +
    geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.3) +
    geom_smooth(aes(weight = bonds), method = "lm", formula = y ~ x, se = FALSE, colour = INK2, linewidth = 0.5) +
    geom_point(aes(size = bonds, colour = area, shape = area), alpha = 0.7, stroke = 0) +
    scale_colour_manual(values = apal) + scale_shape_manual(values = ashp) +
    scale_size_area(max_size = 5, guide = "none") +
    scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    labs(title = sprintf("Sydney postcodes: rent change %d-%d and the share of flats", Y1, Y2),
         subtitle = sprintf("Fixed mix within postcode; point size: bonds; weighted r = %.2f",
                            wr(pc$flat_share, pc$d2, pc$bonds)),
         x = sprintf("Share of flats among new bonds, %d", Y0),
         y = sprintf("Log change in median rent, %d to %d", Y1, Y2), colour = NULL, shape = NULL) + th
  save(g7, "fig_syd_postcode_flats.png", h = 4.4)
} else {
  cat("Postcode plots skipped: the records lack", paste(setdiff(yrs, have), collapse = ", "),
      "(set Y0, Y1, Y2 to years you have)\n")
}
