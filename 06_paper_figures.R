# =============================================================================
# 06_paper_figures.R -- every figure in the paper, in one style
#
# The analysis scripts save quick versions of their figures, at different sizes
# and in different styles. This script redraws every figure in the paper from
# the saved results in one style: theme_minimal with base_size = 11, plain
# panel titles, main lines 0.9 wide, 600 dpi, and each saved at its share of a
# 6.5-inch line. The paper prints a full line at \textwidth = 6.3 inches, so
# every figure shrinks by the same 3 percent and its text prints at about
# 8.5 pt.
#
#   Figure 1    fig_transmission.pdf (and a .png)     \linewidth in the paper
#   Figure 2    fig_rental_trajectories.png           1.0 \textwidth
#   Figure 3    fig_price_rent_gap.png                1.0
#   Figure 4    fig_real_rent.png                     1.0
#   Figure 5    fig_lp_irf_adjusted.png               0.8
#   Figure 6    fig_new_lease_lp.png                  1.0
#   Figure 7    fig_model_fit.png                     0.8
#   Figure 8    fig_model_profile.png                 1.0
#   Figure 9    fig_model_counterfactual.png          0.8
#   Figure 10   fig_model_inflation.png               1.0
#   Figure E.1  fig_lpiv_main.png                     0.9
#   Figure E.2  fig_cr_valid_range.png                1.0
#   Figure F.1  fig_lp_postimpact.png                 0.85
#   Figure F.2  fig_divergence.png                    0.8
#   Figure H.1  fig_model_counterfactual_window.png   0.85
#
# It estimates nothing. Run it last: 02c, 02f, 03_figures, 03f, 04, 04b, 04c,
# 05b and 05c still write their own versions of some of these files, so rerun
# this script after any of them.
#
# Reads:  clean/panel_combined.rds (01_build_panel.R)
#         output/sa_C_lp.csv (02c_sa_additions.R)
#         output/new_lease_lp.csv (02f_new_lease_tests.R)
#         output/rolling_financial_r2.csv (02_estimate.R)
#         output/lpiv_apra.csv, output/cr_valid_ranges.csv (03f_missing_figures.R)
#         output/model_estimates.csv, output/model_fit.csv,
#         output/model_counterfactual.csv (04_model_matching.R)
#         output/model_profile.csv (04b_identification.R)
#         output/model_counterfactual_window_mig.csv and
#         output/model_counterfactual_window_tight_chi0.csv (04e_window_matching.R)
#         output/boot_b8_*.rds (05_bootstrap.R), for the bands in Figures 7, 9 and 10
# Writes: the files above, in output/
#
# A figure whose inputs are missing is skipped, with a note of the script that
# writes them, and the other figures are still drawn; the list at the end says
# what was skipped. Figures 7, 9 and 10 carry bootstrap bands, so they are drawn
# only when the boot_b8 files hold draws 1 to 399. Rscript run_all.R --bootstrap
# runs every stage and then this script.
# =============================================================================

source("00_setup.R")
suppressPackageStartupMessages({ library(ggplot2) })

# Namespace protection (avoid MASS/stats masking dplyr verbs)
select    <- dplyr::select;    filter    <- dplyr::filter
mutate    <- dplyr::mutate;    slice     <- dplyr::slice
recode    <- dplyr::recode;    rename    <- dplyr::rename
summarise <- dplyr::summarise; summarize <- dplyr::summarize
arrange   <- dplyr::arrange;   count     <- dplyr::count
lag       <- dplyr::lag

# ---- Common style -------------------------------------------------------------------
LINE <- 6.5                    # inches: a full line in the paper
DPI  <- 600
LW   <- 0.9                    # main lines
PAL  <- c(Price = "#c0392b", Rent = "#1b6f7a")
NAVY <- "#2c3e50"
theme_paper <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
TXT <- 0.8 * 11 / .pt          # geom_text size that matches the axis numbers

# share: the figure's width in the paper as a share of \textwidth.
save_fig <- function(g, file, share, height) {
  ggplot2::ggsave(file.path(OUTDIR, file), g, width = share * LINE, height = height,
                  dpi = DPI, bg = "white")
  cat(sprintf("Wrote %-37s %.2f x %.2f in, %d dpi\n", file, share * LINE, height, DPI))
}
rd <- function(f) read_csv(file.path(OUTDIR, f), show_col_types = FALSE)

# Inputs. A figure is drawn only when all its input files exist; otherwise
# skip() says which are missing and which script writes them.
have <- function(...) all(file.exists(file.path(OUTDIR, c(...))))
skipped <- character(0)
skip <- function(fig, files, script, dir = OUTDIR) {
  miss <- files[!file.exists(file.path(dir, files))]
  cat(sprintf("Skipped %s: no %s in %s/; %s writes %s.\n", fig, paste(miss, collapse = " or "),
              dir, script, if (length(miss) > 1) "them" else "it"))
  skipped <<- c(skipped, sprintf("%s: run %s", fig, script))
}

# Bootstrap draws. boot_b8_FIRST_LAST.rds holds draws FIRST to LAST; the files
# must cover 1 to N once each, because a leftover test chunk (boot_b8_1_2.rds
# beside boot_b8_1_30.rds) would count draws twice.
load_boot <- function(bl) {
  f <- list.files(OUTDIR, pattern = sprintf("^boot_b%d_\\d+_\\d+\\.rds$", bl), full.names = TRUE)
  if (!length(f)) return(NULL)
  rg <- do.call(rbind, lapply(regmatches(basename(f), regexec("_(\\d+)_(\\d+)\\.rds$", basename(f))),
                              function(m) as.integer(m[2:3])))
  o <- order(rg[, 1], rg[, 2]); rg <- rg[o, , drop = FALSE]; f <- f[o]
  if (rg[1, 1] != 1 || any(rg[-1, 1] != rg[-nrow(rg), 2] + 1))
    stop("boot_b", bl, " files in ", OUTDIR, " overlap or leave a gap: ",
         paste(basename(f), collapse = ", "),
         ". Move any test chunk out of the folder, or rerun a missing one.")
  B <- do.call(rbind, lapply(f, readRDS))
  if (nrow(B) != rg[nrow(rg), 2])
    warning("boot_b", bl, ": ", nrow(B), " draws, not ", rg[nrow(rg), 2], " (some draws failed)")
  cat(sprintf("Bootstrap, blocks of %d quarters: %d draws in %d files\n", bl, nrow(B), length(f)))
  attr(B, "last_draw") <- rg[nrow(rg), 2]
  B
}
B8 <- load_boot(8)
# The paper's bands use draws 1 to 399. Percentiles of a few draws, such as a
# test chunk of two, are not 90 percent intervals, so Figures 7, 9 and 10 are
# redrawn only once all 399 draws exist.
N_PAPER_DRAWS <- 399
band <- function(prefix, n)
  t(apply(B8[, paste0(prefix, 0:(n - 1)), drop = FALSE], 2, quantile, c(0.05, 0.95), na.rm = TRUE))

# ---- Figure 1: transmission channels in the model (no data) --------------------------
# A diagram drawn with ggplot2, so that every figure comes from the pipeline. The
# paper includes the .pdf; the .png is a preview. Labels are plain ASCII, so any
# PDF device renders them. Edge styles: main, secondary, dotted for links that
# act with a lag, and dashed grey for measurement only; (+) and (-) give the
# direction of an effect.
local({
  fig_w <- 6.6                                   # inches; the paper scales it to the text width
  xlim  <- c(-2.8, 25.1); ylim <- c(-11.8, 6.8)
  ipu   <- fig_w / diff(xlim)                    # inches per plot unit
  fig_h <- ipu * diff(ylim)
  pt    <- function(points) points / .pt         # font size in points -> ggplot size

  col <- c(price = "#8C2D3A", price_fill = "#F3E3E5", price_node = "#E8B4BB",
           rent  = "#2A7F77", rent_fill  = "#E2F0EE", rent_node  = "#A8D5CE",
           slate = "#5B6770", slate_fill = "#EEF1F2", term = "#2C3E50",
           ink   = "#1F2A30", meas = "#7F8C8D")

  # Rounded rectangle as a polygon, centred on (x, y)
  rrect <- function(x, y, w, h, r = 0.25, n = 8) {
    a  <- seq(0, pi / 2, length.out = n)
    cx <- x + c(1, -1, -1, 1) * (w / 2 - r)
    cy <- y + c(1, 1, -1, -1) * (h / 2 - r)
    do.call(rbind, lapply(1:4, function(k)
      data.frame(x = cx[k] + r * cos((k - 1) * pi / 2 + a),
                 y = cy[k] + r * sin((k - 1) * pi / 2 + a))))
  }
  # cairo_pdf embeds the fonts and prints hyphens as hyphens; pdf() is the fallback.
  use_cairo <- isTRUE(capabilities("cairo"))
  # Width and height of labels in inches, measured with the output device's fonts
  text_in <- function(labels, points, face = "plain") {
    tmp <- tempfile(fileext = ".pdf")
    if (use_cairo) grDevices::cairo_pdf(tmp) else grDevices::pdf(tmp)
    on.exit({ grDevices::dev.off(); unlink(tmp) })
    points <- rep_len(points, length(labels)); face <- rep_len(face, length(labels))
    t(vapply(seq_along(labels), function(i) {
      g <- grid::textGrob(labels[i], gp = grid::gpar(fontsize = points[i], fontface = face[i],
                                                       lineheight = 0.95))
      c(grid::convertWidth(grid::grobWidth(g), "in", TRUE),
        grid::convertHeight(grid::grobHeight(g), "in", TRUE))
    }, numeric(2)))
  }

  # ---- Nodes ------------------------------------------------------------------
  # The market rent is the rent on new leases; CPI rents follow it as leases
  # reprice (omega in Equation 5), so the two get separate boxes.
  nd <- data.frame(
    id    = c("icredit", "cond", "asset", "prices", "tenure", "mrent", "cpi", "income",
              "invest", "pipe", "compl", "tight", "migr"),
    x     = c(0, 0, 6.0, 11.4, 6.0, 11.4, 11.4, 6.3, 17.6, 17.6, 17.6, 17.6, 23.2),
    y     = c(4.6, 1.0, 1.0, 1.0, -3.2, -3.2, -6.6, -6.6, 1.0, -1.3, -3.6, -6.6, -6.6),
    w     = c(4.2, 4.2, 3.4, 3.6, 2.6, 3.6, 3.6, 4.2, 3.4, 3.4, 3.4, 4.4, 2.6),
    h     = c(1.5, 2.2, 1.6, 1.8, 1.6, 1.8, 1.8, 1.6, 1.5, 1.5, 1.5, 1.6, 1.5),
    title = c("Investor credit", "Credit conditions", "Asset value", "PRICES",
              "Tenure\nswitching", "MARKET RENT", "CPI RENTS", "Renter income",
              "Housing\ninvestment", "Construction\npipeline", "Dwelling\ncompletions",
              "Market tightness", "Net\nmigration"),
    sub   = c("(measured)", "Loan-to-value limit\nPolicy rate",
              "(investors' valuation)", "(gradual adjustment)", "",
              "(new leases)", "(staggered leases)", "(wages, employment)", "", "", "",
              "(migration/completions)", ""),
    border = unname(col[c("meas", "price", "price", "price", "rent", "rent", "rent", "rent",
                          "slate", "slate", "slate", "rent", "slate")]),
    fill   = c("white", unname(col[c("price_fill", "price_fill", "price_node",
                                     "rent_fill", "rent_node", "rent_node", "rent_fill",
                                     "slate_fill", "slate_fill", "slate_fill",
                                     "rent_fill", "slate_fill")])),
    lw    = c(0.4, 0.7, 0.45, 0.9, 0.45, 0.9, 0.9, 0.45, 0.45, 0.45, 0.45, 0.45, 0.45),
    lty   = c("dashed", rep("solid", 12)),
    tsize = c(7.5, 7.5, 7.5, 9.5, 7.5, 8.5, 8.5, rep(7.5, 6)),   # two rent boxes share the core's width
    tface = c("plain", "bold", "plain", "bold", "plain", "bold", "bold", rep("plain", 6)),
    stringsAsFactors = FALSE)
  text_w <- pmax(text_in(nd$title, nd$tsize, nd$tface)[, 1],
                  ifelse(nd$sub == "", 0, text_in(nd$sub, 6.5)[, 1])) / ipu
  nd$w <- pmax(nd$w, text_w + 0.45)              # boxes grow to fit wider fonts
  n_sub <- ifelse(nd$sub == "", 0, lengths(strsplit(nd$sub, "\n")))
  nd$ty <- nd$y + ifelse(n_sub == 0, 0, ifelse(n_sub == 2, 0.55, 0.27))   # title
  nd$sy <- nd$y - ifelse(n_sub == 2, 0.28, 0.30)                          # sub-label
  boxes <- do.call(rbind, lapply(seq_len(nrow(nd)), function(i) {
    b <- rrect(nd$x[i], nd$y[i], nd$w[i], nd$h[i])
    cbind(b, nd[i, c("id", "border", "fill", "lw", "lty")], row.names = NULL)
  }))

  # ---- Edges --------------------------------------------------------------------
  at <- function(id, side, f = 0.5) {            # point on a node's border
    n <- nd[nd$id == id, ]
    switch(side,
           l = c(n$x - n$w / 2, n$y - n$h / 2 + f * n$h),
           r = c(n$x + n$w / 2, n$y - n$h / 2 + f * n$h),
           t = c(n$x - n$w / 2 + f * n$w, n$y + n$h / 2),
           b = c(n$x - n$w / 2 + f * n$w, n$y - n$h / 2))
  }
  bez <- function(p0, p1, bend = 0, gap = 0.07, n = 80) {   # quadratic Bezier
    u  <- (p1 - p0) / sqrt(sum((p1 - p0)^2))
    p0 <- p0 + gap * u; p1 <- p1 - gap * u      # stop just short of the boxes
    d  <- p1 - p0; k <- p0 + d / 2 + bend * c(-d[2], d[1])
    t  <- seq(0, 1, length.out = n)
    data.frame(x = (1 - t)^2 * p0[1] + 2 * (1 - t) * t * k[1] + t^2 * p1[1],
               y = (1 - t)^2 * p0[2] + 2 * (1 - t) * t * k[2] + t^2 * p1[2])
  }
  sty <- data.frame(lw = c(0.95, 0.5, 0.65, 0.45), lty = c("solid", "solid", "13", "44"),
                    row.names = c("main", "sec", "slow", "meas"))
  e <- function(from, fs, to, ts, style, colour, ff = 0.5, tf = 0.5, bend = 0,
                lab = "", lx = NA, ly = NA, hj = 0.5, vj = 0.5, lt = 0.5) {
    p0 <- at(from, fs, ff); p1 <- at(to, ts, tf)
    data.frame(x0 = p0[1], y0 = p0[2], x1 = p1[1], y1 = p1[2], bend, style,
               colour = col[[colour]], lab, lx, ly, hj, vj, lt, stringsAsFactors = FALSE)
  }
  E <- rbind(
    # Credit side: credit conditions move the asset value at once; transaction
    # prices follow gradually (theta); measured credit also contains the price.
    e("cond",   "r", "asset",   "l", "main", "price", lab = "collateral\nchannel",
      lx = 3.2,  ly = 1.2, vj = 0),
    e("asset",  "r", "prices",  "l", "main", "price"),
    e("cond",   "t", "icredit", "b", "meas", "meas"),
    e("prices", "t", "icredit", "r", "meas", "meas", ff = 0.35, bend = -0.18,
      lab = "current price"),
    # Tenure route: switching responds with a lag to prices relative to wages
    # (Equation 4), and the switchers raise renter demand at once. Renter demand,
    # income and tightness set the market rent; CPI rents follow it as leases
    # reprice.
    e("prices", "b", "tenure",  "t", "slow", "price", ff = 0.2, tf = 0.8,
      lab = "affordability", lx = 8.3, ly = -0.95, hj = 1),
    e("income", "t", "tenure",  "b", "slow", "rent", ff = 0.43,
      lab = "wages (-)", lx = 6.25, ly = -4.9, hj = 0),
    e("tenure", "r", "mrent",   "l", "sec",  "rent", lab = "renter\ndemand (+)",
      lx = 8.35, ly = -3.0, vj = 0),
    e("income", "r", "mrent",   "b", "main", "rent", ff = 0.75, tf = 0.2, lab = "income"),
    e("mrent",  "b", "cpi",     "t", "slow", "rent", lab = "lease\nrepricing",
      lx = 11.65, ly = -4.9, hj = 0),
    # Building route: investment responds at once (Tobin's q), completions arrive
    # after the construction lag, and the route works against the tenure route.
    e("prices", "r", "invest",  "l", "sec",  "price", lab = "Tobin's q",
      lx = 14.55, ly = 1.2, vj = 0),
    e("invest", "b", "pipe",    "t", "sec",  "rent"),
    e("pipe",   "b", "compl",   "t", "slow", "rent", lab = "time to build",
      lx = 17.8, ly = -2.45, hj = 0),
    e("compl",  "b", "tight",   "t", "sec",  "rent", lab = "denominator (-)",
      lx = 17.8, ly = -5.05, hj = 0),
    e("migr",   "l", "tight",   "r", "sec",  "rent", lab = "numerator\n(+)",
      lx = 20.85, ly = -6.45, vj = 0),
    e("tight",  "l", "mrent",   "r", "main", "rent", tf = 0.3, bend = -0.25,
      lab = "in levels")
  )
  paths <- do.call(rbind, lapply(seq_len(nrow(E)), function(i) {
    b <- bez(c(E$x0[i], E$y0[i]), c(E$x1[i], E$y1[i]), E$bend[i])
    cbind(b, edge = i, colour = E$colour[i], sty[E$style[i], ], row.names = NULL)
  }))
  heads <- do.call(rbind, lapply(split(paths, paths$edge), function(p) {
    n <- nrow(p); v <- c(p$x[n] - p$x[n - 1], p$y[n] - p$y[n - 1])
    v <- v / sqrt(sum(v^2))                      # solid stub, so dotted lines get clean heads
    data.frame(x = p$x[n] - 0.02 * v[1], y = p$y[n] - 0.02 * v[2],
               xend = p$x[n], yend = p$y[n], colour = p$colour[1], lw = p$lw[1])
  }))
  for (i in which(E$lab != "" & is.na(E$lx))) {  # unplaced labels sit on their curve
    q <- paths[paths$edge == i, ]; j <- max(1, round(E$lt[i] * nrow(q)))
    E$lx[i] <- q$x[j]; E$ly[i] <- q$y[j]
  }
  elabs <- E[E$lab != "", c("lab", "lx", "ly", "hj", "vj", "colour")]
  wh    <- text_in(elabs$lab, 6.5) / ipu
  pad   <- 0.06
  elabs$xmin <- elabs$lx - elabs$hj * wh[, 1] - pad; elabs$xmax <- elabs$xmin + wh[, 1] + 2 * pad
  elabs$ymin <- elabs$ly - elabs$vj * wh[, 2] - pad; elabs$ymax <- elabs$ymin + wh[, 2] + 2 * pad

  # ---- Bands, bottom box and key ------------------------------------------------
  bands <- data.frame(label  = c("CREDIT", "TRANSMISSION CORE", "SUPPLY & MIGRATION"),
                      x0 = c(-2.5, 3.8, 15.0), x1 = c(2.5, 13.6, 24.8),
                      y0 = c(-0.5, -8.0, -8.0), y1 = c(5.9, 2.4, 2.4),
                      colour = unname(col[c("price", "rent", "slate")]))
  band_poly <- do.call(rbind, lapply(seq_len(nrow(bands)), function(i) {
    b <- bands[i, ]
    cbind(rrect((b$x0 + b$x1) / 2, (b$y0 + b$y1) / 2, b$x1 - b$x0, b$y1 - b$y0, r = 0.35),
          band = i, colour = b$colour, row.names = NULL)
  }))
  disc <- rrect(8.7, -9.6, 14.0, 1.5)
  key  <- data.frame(x = c(-2.3, 3.0, 7.6, 12.2),
                     lab = c("main channel", "secondary", "with a lag", "measurement only"),
                     colour = unname(col[c("ink", "ink", "ink", "meas")]),
                     sty[c("main", "sec", "slow", "meas"), ], row.names = NULL)
  y_key <- -11.1

  p <- ggplot() +
    geom_polygon(data = band_poly, aes(x, y, group = band, colour = colour),
                 fill = NA, linewidth = 0.35, linetype = "33") +
    geom_text(data = bands, aes(x0 + 0.1, y1 + 0.12, label = label, colour = colour),
              hjust = 0, vjust = 0, size = pt(6.5)) +
    geom_polygon(data = boxes, aes(x, y, group = id, fill = fill, colour = border,
                                   linewidth = lw, linetype = lty)) +
    geom_text(data = nd, aes(x, ty, label = title, fontface = tface, size = pt(tsize)),
              colour = col[["ink"]], lineheight = 0.95) +
    geom_text(data = nd[nd$sub != "", ], aes(x, sy, label = sub),
              colour = col[["ink"]], size = pt(6.5), lineheight = 0.95) +
    geom_path(data = paths, aes(x, y, group = edge, colour = colour, linewidth = lw,
                                linetype = lty), lineend = "round") +
    geom_segment(data = heads, aes(x, y, xend = xend, yend = yend, colour = colour,
                                   linewidth = lw),
                 arrow = arrow(angle = 22, length = unit(1.7, "mm"), type = "closed"),
                 linejoin = "mitre") +
    geom_rect(data = elabs, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "white", colour = NA) +
    geom_text(data = elabs, aes(lx, ly, label = lab, colour = colour, hjust = hj,
                                vjust = vj), size = pt(6.5), lineheight = 0.95) +
    # Bottom box: what the channels imply
    annotate("segment", x = 8.7, y = -8.0, xend = 8.7, yend = -8.8, colour = col[["ink"]],
             linewidth = 0.5, arrow = arrow(angle = 22, length = unit(1.7, "mm"),
                                            type = "closed"), linejoin = "mitre") +
    geom_polygon(data = disc, aes(x, y), fill = col[["term"]], colour = col[["term"]]) +
    annotate("text", x = 8.7, y = -9.32, label = "Price-rent disconnect",
             colour = "white", fontface = "bold", size = pt(7.5)) +
    annotate("text", x = 8.7, y = -9.88, colour = "white", size = pt(6.5),
             label = "Prices move first; new-lease rents follow; CPI rents lag as leases reprice") +
    # Key
    geom_segment(data = key, aes(x = x, y = y_key, xend = x + 1.3, yend = y_key,
                                 colour = colour, linewidth = lw, linetype = lty),
                 lineend = "round") +
    geom_text(data = key, aes(x + 1.5, y_key, label = lab), hjust = 0,
              colour = col[["ink"]], size = pt(6.5)) +
    annotate("text", x = 17.5, y = y_key, hjust = 0, colour = col[["ink"]],
             size = pt(6.5), label = "(+) / (-): direction of the effect") +
    scale_colour_identity() + scale_fill_identity() + scale_size_identity() +
    scale_linewidth_identity() + scale_linetype_identity() +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

  ggsave(file.path(OUTDIR, "fig_transmission.pdf"), p, width = fig_w, height = fig_h,
         device = if (use_cairo) grDevices::cairo_pdf else "pdf")
  ggsave(file.path(OUTDIR, "fig_transmission.png"), p, width = fig_w, height = fig_h,
         dpi = DPI, bg = "white")
  cat(sprintf("Wrote %-37s %.2f x %.2f in, and a %d dpi .png\n", "fig_transmission.pdf",
              fig_w, fig_h, DPI))
})

# ---- Figures 2 to 4: rents and prices by city (01) -----------------------------------
if (file.exists(file.path(CLEAN, "panel_combined.rds"))) {
  panel <- readRDS(file.path(CLEAN, "panel_combined.rds")) |>
    mutate(qn = as.numeric(quarter), city = factor(city, levels = CITIES))
  city_fig <- function(y, ylab, ref = NULL) {
    ggplot(panel, aes(qn, .data[[y]], colour = city)) +
      (if (!is.null(ref)) geom_hline(yintercept = ref, colour = "grey70", linewidth = 0.3)) +
      geom_vline(xintercept = 2017, linetype = "dashed", colour = "grey50") +
      geom_line(linewidth = 0.7) +               # five lines, so thinner than LW
      scale_colour_manual(values = CITY_COLS) +
      labs(x = NULL, y = ylab, colour = NULL) +
      theme_paper
  }
  save_fig(city_fig("rents", "Rent index (2011–12 = 100)"), "fig_rental_trajectories.png", 1, 3.6)
  save_fig(city_fig("price_rent", "Price / rent", ref = 1), "fig_price_rent_gap.png", 1, 3.6)
  save_fig(city_fig("real_rent", "Rent / WPI"), "fig_real_rent.png", 1, 3.6)
} else skip("Figures 2 to 4", "panel_combined.rds", "01_build_panel.R", dir = CLEAN)

# ---- Figures 5 and F.1: local projections (02c) -------------------------------------
if (have("sa_C_lp.csv")) {
  C <- rd("sa_C_lp.csv")

  f5 <- C |> filter(spec %in% c("Price, baseline", "Rent, baseline")) |>
    mutate(outcome = factor(sub(",.*", "", spec), levels = c("Price", "Rent")))
  g5 <- ggplot(f5, aes(h, beta, colour = outcome, fill = outcome)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
    geom_line(linewidth = LW) +
    scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
    scale_x_continuous(breaks = 0:12) +
    labs(x = "Quarters after the innovation", y = "Log points", colour = NULL, fill = NULL) +
    theme_paper
  save_fig(g5, "fig_lp_irf_adjusted.png", 0.8, 3.0)

  # Panel titles in words; the caption gives the formulas.
  PA <- "(a) Cumulative response, with labour-market controls"
  PB <- "(b) Post-impact response, with the current price change held fixed"
  fF1 <- C |> filter(spec %in% c("Price, labour controls", "Rent, labour controls",
                                 "Price, post-impact", "Rent, post-impact")) |>
    mutate(outcome = factor(ifelse(grepl("^Price", spec), "Price", "Rent"), levels = c("Price", "Rent")),
           panel = factor(ifelse(grepl("post-impact", spec), PB, PA), levels = c(PA, PB)))
  gF1 <- ggplot(fF1, aes(h, beta, colour = outcome, fill = outcome)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
    geom_line(linewidth = LW) +
    facet_wrap(~panel, ncol = 1) +
    scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
    scale_x_continuous(breaks = 0:12) +
    labs(x = "Quarters after the innovation", y = "Log points", colour = NULL, fill = NULL) +
    theme_paper
  save_fig(gF1, "fig_lp_postimpact.png", 0.85, 5.15)
} else skip("Figures 5 and F.1", "sa_C_lp.csv", "02c_sa_additions.R")

# ---- Figure 6: rents on new leases (02f) ----------------------------------------------
# Panel (a): the three responses with 90 percent Driscoll-Kraay bands, as in
# Figure 5. Panel (b): the CPI response beside the CPI responses that Equation 5
# predicts from the new-lease response. 02f saves the two predictions but not
# their values of omega. Each prediction starts at omega times the new-lease
# response, so omega is the ratio of the two at h = 0.
if (have("new_lease_lp.csv")) {
  nl <- rd("new_lease_lp.csv") |> arrange(h)
  om_t5 <- nl$cpi_from_nl_t5[1] / nl$nl[1]; om_hat <- nl$cpi_from_nl_hat[1] / nl$nl[1]
  labN <- c(a = "(a) Prices and rents", b = "(b) CPI rents and lease repricing")
  sN   <- c(p = "Prices", n = "New-lease rents", c = "CPI rents",
            t5  = sprintf("Predicted CPI rents, ω = %.2f", om_t5),
            hat = sprintf("Predicted CPI rents, ω = %.2f", om_hat))
  mk <- function(panel, s, v, se = NULL)
    data.frame(panel = labN[[panel]], series = sN[[s]], h = nl$h, value = v,
               lo = if (is.null(se)) NA_real_ else v - qnorm(0.95) * se,
               hi = if (is.null(se)) NA_real_ else v + qnorm(0.95) * se)
  f6 <- bind_rows(mk("a", "p", nl$price, nl$price_se), mk("a", "n", nl$nl, nl$nl_se),
                  mk("a", "c", nl$cpi, nl$cpi_se), mk("b", "c", nl$cpi, nl$cpi_se),
                  mk("b", "t5", nl$cpi_from_nl_t5), mk("b", "hat", nl$cpi_from_nl_hat)) |>
    mutate(panel = factor(panel, levels = unname(labN)), series = factor(series, levels = unname(sN)))
  AMBER <- "#c87f0a"           # new-lease rents; passes colour-vision checks against both PAL colours
  palN <- setNames(c(PAL[["Price"]], AMBER, PAL[["Rent"]], AMBER, AMBER), sN)
  ltyN <- setNames(c("solid", "solid", "solid", "dashed", "dotted"), sN)
  g6 <- ggplot(f6, aes(h, value)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(data = filter(f6, !is.na(lo)), aes(ymin = lo, ymax = hi, fill = series),
                alpha = 0.13, colour = NA, show.legend = FALSE) +
    geom_line(aes(colour = series, linetype = series), linewidth = LW) +
    facet_wrap(~panel) +
    scale_x_continuous(breaks = seq(0, max(nl$h), 4)) +
    scale_colour_manual(values = palN) + scale_linetype_manual(values = ltyN) +
    scale_fill_manual(values = palN, guide = "none") +
    labs(x = "Quarters after the credit innovation", y = "Cumulative response, log points",
         colour = NULL, linetype = NULL) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_paper +
    theme(panel.spacing.x = grid::unit(1.4, "lines"), legend.key.width = grid::unit(2.2, "lines"))
  save_fig(g6, "fig_new_lease_lp.png", 1, 3.8)
} else skip("Figure 6", "new_lease_lp.csv", "02f_new_lease_tests.R")

# ---- Figures 7, 9 and 10: the model, with bootstrap intervals (04, 05) ---------------
if (is.null(B8)) {
  cat("No boot_b8 files in output/, so Figures 7, 9 and 10 are not redrawn: they need the\n",
      "bootstrap bands. 04 and 04c draw versions without bands.\n", sep = "")
  skipped <- c(skipped, "Figures 7, 9 and 10: run 05_bootstrap.R (run_all.R --bootstrap runs it)")
} else if (attr(B8, "last_draw") < N_PAPER_DRAWS) {
  cat(sprintf("The boot_b8 files in output/ hold draws 1 to %d, not 1 to %d, so Figures 7, 9 and 10\n",
              attr(B8, "last_draw"), N_PAPER_DRAWS),
      "are not redrawn: bands from so few draws are not 90 percent intervals. To make the rest,\n",
      "source(\"05_bootstrap.R\") with no arguments; it runs the missing chunks of 30 draws.\n", sep = "")
  skipped <- c(skipped, sprintf("Figures 7, 9 and 10: draws 1 to %d of %d (source 05_bootstrap.R)",
                                attr(B8, "last_draw"), N_PAPER_DRAWS))
} else if (!have("model_fit.csv", "model_counterfactual.csv")) {
  skip("Figures 7, 9 and 10", c("model_fit.csv", "model_counterfactual.csv"), "04_model_matching.R")
} else {
  bp <- band("mp", 13); br <- band("mr", 13)
  fit <- rd("model_fit.csv") |> filter(outcome %in% c("Price", "Rent")) |> arrange(outcome, h) |>
    mutate(mlo = ifelse(outcome == "Price", bp[h + 1, 1], br[h + 1, 1]),
           mhi = ifelse(outcome == "Price", bp[h + 1, 2], br[h + 1, 2]),
           outcome = factor(outcome, levels = c("Price", "Rent")))
  g7 <- ggplot(fit, aes(h, colour = outcome, fill = outcome)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = data - 1.645 * se, ymax = data + 1.645 * se), alpha = 0.12, colour = NA) +
    geom_errorbar(aes(ymin = mlo, ymax = mhi), width = 0.25, linewidth = 0.5) +
    geom_line(aes(y = data), linewidth = LW) +
    geom_line(aes(y = model), linewidth = LW, linetype = "dashed") +
    geom_point(aes(y = model), size = 1.4) +
    scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
    scale_x_continuous(breaks = 0:12) +
    labs(x = "Quarters after the innovation", y = "Log points", colour = NULL, fill = NULL) +
    theme_paper
  save_fig(g7, "fig_model_fit.png", 0.8, 3.0)

  cf <- rd("model_counterfactual.csv") |> arrange(h)
  cp <- band("cfp", 29); cr <- band("cfr", 29)
  f9 <- bind_rows(
    data.frame(h = 0:28, outcome = "Price", value = cf$price[1:29], lo = cp[, 1], hi = cp[, 2]),
    data.frame(h = 0:28, outcome = "Rent",  value = cf$rent[1:29],  lo = cr[, 1], hi = cr[, 2])) |>
    mutate(outcome = factor(outcome, levels = c("Price", "Rent")))
  g9 <- ggplot(f9, aes(h, value, colour = outcome, fill = outcome)) +
    annotate("rect", xmin = 0, xmax = 15, ymin = -Inf, ymax = Inf, alpha = 0.06) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = LW) +
    scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
    scale_x_continuous(breaks = seq(0, 28, 4)) +
    labs(x = "Quarters after the tightening begins", y = "Log points", colour = NULL, fill = NULL) +
    theme_paper
  save_fig(g9, "fig_model_counterfactual.png", 0.8, 2.75)

  # Figure 10: four-quarter changes of the model's paths, as in 04c. The lines are
  # the annual changes of the fitted responses (model_fit.csv) and of the
  # counterfactual paths; they equal 04c's N1 and N2. The bands are the 5th and
  # 95th percentiles of the same changes across the bootstrap draws.
  annual <- function(x) sapply(seq_along(x), function(i) x[i] - if (i > 4) x[i - 4] else 0)
  aband  <- function(prefix, n) {
    A <- t(apply(B8[, paste0(prefix, 0:(n - 1)), drop = FALSE], 1, annual))
    t(apply(A, 2, quantile, c(0.05, 0.95), na.rm = TRUE))
  }
  m_p <- fit |> filter(outcome == "Price") |> arrange(h) |> pull(model)
  m_r <- fit |> filter(outcome == "Rent")  |> arrange(h) |> pull(model)
  aP <- aband("mp", 13); aR <- aband("mr", 13); aCP <- aband("cfp", 29); aCR <- aband("cfr", 29)
  labI <- c(innovation = "(a) After a one-SD credit innovation",
            tightening = "(b) During and after a four-year tightening")
  f10 <- bind_rows(
    data.frame(panel = "innovation", h = 0:12, outcome = "Price", value = annual(m_p), lo = aP[, 1], hi = aP[, 2]),
    data.frame(panel = "innovation", h = 0:12, outcome = "Rent",  value = annual(m_r), lo = aR[, 1], hi = aR[, 2]),
    data.frame(panel = "tightening", h = 0:28, outcome = "Price", value = annual(cf$price[1:29]),
               lo = aCP[, 1], hi = aCP[, 2]),
    data.frame(panel = "tightening", h = 0:28, outcome = "Rent",  value = annual(cf$rent[1:29]),
               lo = aCR[, 1], hi = aCR[, 2])) |>
    mutate(panel = factor(labI[panel], levels = labI), outcome = factor(outcome, levels = c("Price", "Rent")))
  shade10 <- data.frame(panel = factor(labI[["tightening"]], levels = labI), xmin = 0, xmax = 15)
  g10 <- ggplot(f10, aes(h, value, colour = outcome, fill = outcome)) +
    geom_rect(data = shade10, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, alpha = 0.06) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) +
    geom_line(linewidth = LW) +
    facet_wrap(~panel, scales = "free") +
    scale_x_continuous(breaks = seq(0, 28, 4)) +
    scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
    labs(x = "Quarters after the shock", y = "Four-quarter change, log points",
         colour = NULL, fill = NULL) +
    theme_paper + theme(panel.spacing.x = grid::unit(1.4, "lines"))
  save_fig(g10, "fig_model_inflation.png", 1, 3.2)
}

# ---- Figure 8: profiles of the matching distance (04, 04b) ---------------------------
if (have("model_estimates.csv", "model_profile.csv")) {
  est <- rd("model_estimates.csv"); th <- setNames(est$estimate, est$param)
  lab7 <- c(theta = "Speed of price adjustment, θ", kappa = "Speed of tenure switching, κ",
            eta = "Tenure response to prices, η")
  P <- rd("model_profile.csv") |> filter(param %in% names(lab7)) |>
    mutate(panel = factor(lab7[param], levels = lab7))
  est_pts <- data.frame(panel = factor(lab7, levels = lab7), value = unname(th[names(lab7)]))
  g8 <- ggplot(P, aes(value, excess)) +
    geom_line(colour = "#1f4e79", linewidth = LW) +
    geom_point(colour = "#1f4e79", size = 1.4) +
    geom_vline(data = est_pts, aes(xintercept = value), linetype = "dashed", colour = "grey40") +
    facet_wrap(~panel, scales = "free_x") +
    labs(x = "Parameter value (held fixed; other six re-estimated)",
         y = "Increase in distance\nover the minimum") +
    theme_paper + theme(panel.spacing.x = grid::unit(1.2, "lines"))
  save_fig(g8, "fig_model_profile.png", 1, 2.5)
} else skip("Figure 8", c("model_estimates.csv", "model_profile.csv"), "04b_identification.R")

# ---- Figure E.1: instrumented and OLS responses (03f) -------------------------------
if (have("lpiv_apra.csv")) {
  lvE1 <- c("National timing: prices", "Exposure: prices", "National timing: rents", "Exposure: rents")
  lp <- rd("lpiv_apra.csv") |>
    mutate(lo = iv - 1.645 * iv_se, hi = iv + 1.645 * iv_se,
           panel = factor(paste0(instrument, ": ", tolower(outcome)), levels = lvE1))
  gE1 <- ggplot(lp, aes(h)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = NAVY, alpha = 0.15) +
    geom_line(aes(y = iv, linetype = "Instrumented"), linewidth = LW, colour = NAVY) +
    geom_line(aes(y = ols, linetype = "OLS"), linewidth = LW, colour = "#c0392b") +
    facet_wrap(~panel, ncol = 2, scales = "free_y") +
    scale_linetype_manual(values = c(Instrumented = "solid", OLS = "dashed"), name = NULL) +
    scale_x_continuous(breaks = seq(0, 12, 2)) +
    guides(linetype = guide_legend(override.aes = list(colour = c(NAVY, "#c0392b")))) +
    labs(x = "Quarters after t", y = "Change in log level per unit\nof cumulative credit growth") +
    theme_paper + theme(legend.key.width = grid::unit(2, "lines"))
  save_fig(gE1, "fig_lpiv_main.png", 0.9, 4.5)
} else skip("Figure E.1", "lpiv_apra.csv", "03f_missing_figures.R")

# ---- Figure E.2: valid ranges of rho_xu (03f) ----------------------------------------
if (have("cr_valid_ranges.csv")) {
  rowsE2 <- c("4 quarters, national", "4 quarters, exposure", "8 quarters, national",
              "8 quarters, exposure", "12 quarters, national", "12 quarters, exposure")
  vr <- rd("cr_valid_ranges.csv") |>
    mutate(row = factor(paste0(h, " quarters, ", ifelse(instrument == "Exposure", "exposure", "national")),
                        levels = rev(rowsE2)),
           outcome = factor(outcome, levels = c("Prices", "Rents")))
  gE2 <- ggplot(vr, aes(y = row)) +
    geom_segment(aes(x = 0, xend = 0.8, yend = row), linewidth = 4, colour = "grey88") +
    geom_segment(data = filter(vr, !is.na(left)),
                 aes(x = left, xend = right, yend = row, colour = instrument), linewidth = 4) +
    geom_text(data = filter(vr, is.na(left)), aes(x = 0.4, label = "fails for every range"),
              size = TXT, colour = "grey35") +
    facet_wrap(~outcome, ncol = 2) +
    scale_colour_manual(values = c("National timing" = NAVY, "Exposure" = "#16a085"),
                        breaks = c("National timing", "Exposure"), name = NULL) +
    scale_x_continuous(limits = c(0, 0.8), breaks = seq(0, 0.8, 0.2)) +
    labs(x = expression("Assumed correlation of credit with the error, " * rho[xu]), y = NULL) +
    theme_paper +
    theme(panel.grid.major.y = element_blank(), panel.spacing.x = grid::unit(1.2, "lines"))
  save_fig(gE2, "fig_cr_valid_range.png", 1, 3.05)
} else skip("Figure E.2", "cr_valid_ranges.csv", "03f_missing_figures.R")

# ---- Figure F.2: rolling partial R-squared of investor credit (02) -----------------
if (have("rolling_financial_r2.csv")) {
  roll <- rd("rolling_financial_r2.csv") |>
    tidyr::pivot_longer(c(price_invR2, rent_invR2), names_to = "equation", values_to = "invR2") |>
    mutate(equation = recode(equation, price_invR2 = "Price equation", rent_invR2 = "Rent equation"))
  gF2 <- ggplot(roll, aes(qend, invR2, colour = equation)) +
    geom_vline(xintercept = 2017, linetype = "dashed", colour = "grey50") +
    geom_line(linewidth = LW) +
    scale_colour_manual(values = c("Price equation" = unname(PAL["Price"]),
                                   "Rent equation"  = unname(PAL["Rent"])), name = NULL) +
    labs(x = NULL, y = expression("Partial " * R^2 * " of investor credit")) +
    theme_paper
  save_fig(gF2, "fig_divergence.png", 0.8, 3.0)
} else skip("Figure F.2", "rolling_financial_r2.csv", "02_estimate.R")

# ---- Figure H.1: counterfactual with targets controlled over the window (04e) -------
# 04e reruns 04 on the projections with controls over the window, and 04 writes
# each counterfactual with the run's tag. The panels share one scale, so the
# larger fall in prices with the tightness targets shows. No bootstrap bands.
if (have("model_counterfactual_window_mig.csv", "model_counterfactual_window_tight_chi0.csv")) {
  PH <- c(mig   = "(a) Targets with migration over the window",
          tight = "(b) Targets with tightness over the window, supply response held at zero")
  fH1 <- bind_rows(
    rd("model_counterfactual_window_mig.csv")        |> mutate(panel = PH[["mig"]]),
    rd("model_counterfactual_window_tight_chi0.csv") |> mutate(panel = PH[["tight"]])) |>
    filter(h <= 28) |>
    tidyr::pivot_longer(c(price, rent), names_to = "outcome", values_to = "value") |>
    mutate(outcome = factor(ifelse(outcome == "price", "Price", "Rent"), levels = c("Price", "Rent")),
           panel = factor(panel, levels = unname(PH)))
  gH1 <- ggplot(fH1, aes(h, value, colour = outcome)) +
    annotate("rect", xmin = 0, xmax = 15, ymin = -Inf, ymax = Inf, alpha = 0.06) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_line(linewidth = LW) +
    facet_wrap(~panel, ncol = 1) +
    scale_colour_manual(values = PAL) +
    scale_x_continuous(breaks = seq(0, 28, 4)) +
    labs(x = "Quarters after the tightening begins", y = "Log points", colour = NULL) +
    theme_paper
  save_fig(gH1, "fig_model_counterfactual_window.png", 0.85, 5.15)
} else skip("Figure H.1", c("model_counterfactual_window_mig.csv", "model_counterfactual_window_tight_chi0.csv"),
            "04e_window_matching.R")

if (length(skipped)) {
  cat("\nNot redrawn:\n", paste0("  ", skipped, "\n"), sep = "")
  cat("Copy only the files written above to the paper folder. To draw every figure, run the\n",
      "scripts listed (or the whole pipeline: Rscript run_all.R --bootstrap) and then this one.\n", sep = "")
} else cat("Done. Copy the files written above to the paper folder and recompile.\n")
