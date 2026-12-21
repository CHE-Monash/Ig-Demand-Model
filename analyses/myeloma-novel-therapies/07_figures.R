# 07_figures.R -- publication figures, base graphics, no extra packages.
#
# Palette and mark specs follow the dataviz reference: categorical slot 1
# (blue) for bispecifics, slot 2 (orange) for CAR-T, neutral greys for the
# total and for scenario variables; 2px lines, >= 8px markers with a surface
# ring, area washes at ~12% opacity, solid hairline grid, legend whenever two
# or more series are drawn, selective direct labels. Figures carry no
# provenance stamp (removed 1 Sep 2026) and, from 2 Sep 2026, no titles,
# subtitles or footers either: the title and description live in the Word
# caption and the displaced detail in the Note paragraph beneath it, so an
# image carries only panel titles, axis labels, legends and direct labels.
# File names carry the manuscript's figure numbers, and Figure 1 (the cascade
# schematic, which keeps its in-image annotation) is not generated here.

PAL <- list(bisp = "#2a78d6", cart = "#eb6834", total = "#52514e",
            scen = "#9a9891", surface = "#ffffff", grid = "#e6e5e1",
            text = "#0b0b0b", text2 = "#52514e", text3 = "#8a8983",
            estimated = "#2a78d6", elicited = "#eb6834")
wash <- function(hex, alpha = 0.12) adjustcolor(hex, alpha.f = alpha)

open_png <- function(file, width = 7.5, height = 4.6) {
  png(file, width = width, height = height, units = "in", res = 200,
      type = "cairo", bg = PAL$surface)
  par(family = "sans", col = PAL$text, col.axis = PAL$text2, col.lab = PAL$text2,
      cex.axis = 0.8, cex.lab = 0.85, las = 1, xaxs = "i", yaxs = "i",
      bty = "n", mgp = c(2.4, 0.6, 0), tcl = -0.25)
}
hgrid <- function(at) abline(h = at, col = PAL$grid, lwd = 1)
ribbon <- function(x, lo, hi, col) polygon(c(x, rev(x)), c(lo, rev(hi)),
                                           col = wash(col), border = NA)
line_with_ring <- function(x, y, col) {
  lines(x, y, col = col, lwd = 2, lend = "round", ljoin = "round")
  points(x, y, pch = 21, bg = col, col = PAL$surface, lwd = 1.6, cex = 1.05)
}
fmt_k <- function(x) format(round(x), big.mark = ",")
fy_label <- function() sprintf("FY%d-%02d", CFG$baseline_year - 1, CFG$baseline_year %% 100)

# ---- Figure 2: annual increment, without and with belantamab ----------------
# Two panels side by side from 10 Dec 2026 (Adam): the no_belantamab scenario
# on the left and the base case on the right, on one y scale so they can be
# compared by eye. The base case alone left its own shape unexplained: demand
# peaks in 2029, dips and recovers because belantamab displaces fourth-line
# bispecific use, and the left panel shows the steady climb without it.
# Between 19 Nov and 10 Dec 2026 the figure had four panels, with the same
# series in dollars beside the grams. The price per gram is one fixed value in
# these series, so the dollar panels were the gram panels multiplied by a
# constant; they are replaced by a right axis, as in Figure 3: a relabelling
# of the same coordinates, not a second measure. Simulated cost intervals,
# which also carry price uncertainty, are in Table 2. The three series are
# overlaid with their intervals; the total is a neutral grey because it is the
# sum of the other two, not a third category.
FIG2_PANELS <- c(no_belantamab = "Without belantamab", base = "With belantamab (base case)")

fig_annual <- function(annual, file, price, panels = FIG2_PANELS) {
  stopifnot(all(names(panels) %in% annual$scenario), length(price) == 1, is.finite(price), price > 0)
  series <- list(
    list(q = "grams_total", name = "Total",                 col = PAL$total),
    list(q = "grams_bisp",  name = "Bispecific antibodies", col = PAL$bisp),
    list(q = "grams_cart",  name = "CAR T-cell therapy",    col = PAL$cart))
  quantities <- vapply(series, function(sx) sx$q, "")
  sub <- annual[annual$scenario %in% names(panels) & annual$quantity %in% quantities, ]
  yrs <- sort(unique(sub$year))
  get <- function(scen, q) { d <- sub[sub$scenario == scen & sub$quantity == q, ]; d[order(d$year), ] }
  # one y scale for both panels, in thousand grams per year
  ymax <- max(sub$q975) / 1e3 * 1.03
  at   <- pretty(c(0, ymax)); at <- at[at <= ymax]
  # right axis: A$ million per year = thousand grams x price / 1000; round
  # dollar values, placed at the grams they correspond to
  atd <- pretty(c(0, ymax * price / 1e3)); atd <- atd[atd * 1e3 / price <= ymax]
  open_png(file, width = 9.5, height = 4.9)
  par(mfrow = c(1, 2), oma = c(2.6, 4.4, 0.6, 4.6))
  for (ip in seq_along(panels)) {
    par(mar = c(2.4, if (ip == 1) 0.4 else 1.0, 1.8, if (ip == 1) 1.0 else 0.4))
    dd <- lapply(series, function(sx) get(names(panels)[ip], sx$q))
    plot(NA, xlim = c(min(yrs) - 0.4, max(yrs) + 1.0), ylim = c(0, ymax),
         xlab = "", ylab = "", axes = FALSE)
    hgrid(at)
    axis(1, at = yrs[c(TRUE, FALSE)], lwd = 0, lwd.ticks = 1,
         col.ticks = PAL$grid, cex.axis = 0.75)
    if (ip == 1) {
      axis(2, at = at, labels = fmt_k(at), lwd = 0)
      mtext("Additional immunoglobulin demand (thousand grams per year)", side = 2, line = 3.1,
            cex = 0.85, col = PAL$text2, las = 0)
    } else {
      axis(4, at = atd * 1e3 / price, labels = fmt_k(atd), lwd = 0)
      mtext("A$ million per year at the base price per gram", side = 4, line = 3.0,
            cex = 0.85, col = PAL$text2, las = 0)
    }
    mtext(panels[[ip]], side = 3, line = 0.4, adj = 0, cex = 0.85, font = 2, col = PAL$text)
    for (i in seq_along(series))
      ribbon(yrs, dd[[i]]$q025 / 1e3, dd[[i]]$q975 / 1e3, series[[i]]$col)
    for (i in seq_along(series))
      line_with_ring(yrs, dd[[i]]$median / 1e3, series[[i]]$col)
    for (i in seq_along(series)) {
      v <- tail(dd[[i]]$median, 1) / 1e3
      text(max(yrs) + 0.25, v, fmt_k(v), pos = 4, offset = 0.1, cex = 0.78,
           col = PAL$text2, xpd = NA)
    }
  }
  # Legend once, as a horizontal strip under both panels (Adam, 23 Nov 2026).
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0.5, 0, 0, 0), new = TRUE)
  plot.new()
  nms <- vapply(series, function(sx) sx$name, "")
  cols <- vapply(series, function(sx) sx$col, "")
  legend("bottom", legend = nms, col = cols, lwd = 2, pch = 21, pt.bg = cols,
         pt.cex = 1.0, pt.lwd = 1.4, bty = "n", cex = 0.9, text.col = PAL$text2,
         seg.len = 1.4, horiz = TRUE, x.intersp = 0.8,
         text.width = strwidth(nms, cex = 0.9) + strwidth("MMM", cex = 0.9))
  dev.off()
  invisible(file)
}

# ---- Figure 3: scenarios, cumulative path 2027-2036 -------------------------
# One panel of curves (co-author comment C044, Nov 2026; previously a dot and
# bar per scenario at 2036 only). Each line is the median cumulative demand to
# the end of that year, from output/cumulative_path_by_scenario.csv, in which
# every draw is cumulated before the quantiles are taken. Only the base case
# carries its 95% band: six overlapping bands cannot be read, and Table 2
# gives every scenario's interval at 2036. The right axis is the grams axis
# multiplied by the fixed base price per gram, so it is a relabelling of the
# same coordinates and not a second measure; simulated cost intervals, which
# also carry price uncertainty, are in Table 2.
SCENARIO_STYLE <- list(
  base              = list(col = "#2a78d6", lty = 1, lwd = 3.2),
  bisp_l2           = list(col = "#7b3fa0", lty = 1, lwd = 2),
  bisp_l2_late      = list(col = "#7b3fa0", lty = 2, lwd = 2),
  bisp_l3           = list(col = "#eb6834", lty = 1, lwd = 2),
  bisp_l3_late      = list(col = "#eb6834", lty = 2, lwd = 2),
  elig_universal    = list(col = "#1f9d76", lty = 1, lwd = 2),
  uptake_fast       = list(col = "#52514e", lty = 2, lwd = 2),
  uptake_slow       = list(col = "#52514e", lty = 3, lwd = 2),
  no_belantamab     = list(col = "#a8780a", lty = 4, lwd = 2))

fig_scenarios <- function(path, file, price) {
  # MAIN_SCENARIOS only (see 02_scenarios.R): the scenarios run but not drawn
  # are reported in Table 2 or the supplement.
  stopifnot(all(MAIN_SCENARIOS %in% names(SCENARIO_STYLE)),
            all(MAIN_SCENARIOS %in% path$scenario))
  g <- path[path$quantity == "grams_total", ]
  get <- function(nm) { d <- g[g$scenario == nm, ]; d[order(d$year), ] }
  yrs <- sort(unique(g$year))
  b <- get("base")
  ymax <- max(c(g$median[g$scenario %in% MAIN_SCENARIOS], b$q975)) / 1e6 * 1.06
  open_png(file, width = 8.6, height = 5.2)
  par(mar = c(3.2, 4.8, 1.0, 5.2), oma = c(0.6, 0.2, 0.4, 0.2))
  plot(NA, xlim = c(min(yrs) - 0.3, max(yrs) + 0.3), ylim = c(0, ymax),
       xlab = "", ylab = "", axes = FALSE)
  at <- pretty(c(0, ymax))
  hgrid(at)
  axis(1, at = yrs, lwd = 0, lwd.ticks = 1, col.ticks = PAL$grid, cex.axis = 0.78)
  axis(2, at = at, labels = sprintf("%.1f", at), lwd = 0)
  atd <- pretty(c(0, ymax * price))
  atd <- atd[atd / price <= ymax]
  axis(4, at = atd / price, labels = fmt_k(atd), lwd = 0)
  mtext("Cumulative additional immunoglobulin demand (million grams)", side = 2, line = 3.2,
        cex = 0.85, col = PAL$text2, las = 0)
  mtext("A$ million at the base price per gram", side = 4, line = 3.6,
        cex = 0.85, col = PAL$text2, las = 0)
  ribbon(yrs, b$q025 / 1e6, b$q975 / 1e6, SCENARIO_STYLE$base$col)
  # base drawn last so it sits on top of the lines it crosses
  for (nm in c(setdiff(MAIN_SCENARIOS, "base"), "base")) {
    st <- SCENARIO_STYLE[[nm]]; d <- get(nm)
    lines(d$year, d$median / 1e6, col = st$col, lty = st$lty, lwd = st$lwd,
          lend = "round", ljoin = "round")
  }
  st <- SCENARIO_STYLE[MAIN_SCENARIOS]
  legend("topleft", inset = c(0.01, 0.01), bty = "n", cex = 0.74,
         # "Ig" is spelled out in the drawn legend only (16 Dec 2026): the
         # labels in 02_scenarios.R are also written to the CSV tables, which
         # are left as they are.
         legend = vapply(MAIN_SCENARIOS, function(nm)
           gsub("\\bIg\\b", "immunoglobulin", SCENARIOS[[nm]]$label), ""),
         col = vapply(st, function(x) x$col, ""),
         lty = vapply(st, function(x) x$lty, 0),
         lwd = vapply(st, function(x) x$lwd, 0),
         text.col = PAL$text2, seg.len = 2.6, y.intersp = 1.15)
  dev.off()
  invisible(file)
}

# Reader-facing names for the tornado axis. The parameter_id is code; where the
# parameters.csv label is long or carries a caveat, a short description is used
# instead, and the tested range is printed in the parameter's own unit.
TORNADO_LABELS <- c(
  uptake_time_to_plateau_bisp = "Years from funding to 95% of long-term uptake, both therapies",
  uptake_plateau_bisp     = "Bispecific uptake plateau",
  uptake_plateaus_bisp_paired = "Bispecific uptake without, with belantamab",
  uptake_plateau_cart     = "CAR T-cell uptake plateau",
  tx_rate_bisp            = "Bispecific initiators who receive immunoglobulin",
  tx_rate_cart            = "CAR T-cell recipients who start immunoglobulin",
  elig_bisp               = "Bispecific patients reaching IgG below 4 g/L",
  elig_cart               = "CAR T-cell patients reaching IgG below 4 g/L",
  prevalent_ig_rate       = "Already on immunoglobulin before the novel therapies",
  fitness_bisp            = "Line-4 patients with ECOG 0-2",
  fitness_cart_ecog       = "Line-5 patients with ECOG 0-1",
  fitness_cart_renal_mrdr = "Line-5 patients meeting the renal criterion",
  fitness_cart_hepatic    = "Line-5 patients meeting the liver criterion",
  dur_bisp_ontx           = "Bispecific time on therapy",
  dur_bisp_tail           = "Immunoglobulin continuing after the bispecific stops",
  dur_cart_total          = "Length of the CAR T-cell immunoglobulin course",
  cart_extension_realised = "Carried immunoglobulin courses running on into CAR T-cell",
  dose_gkg                = "Immunoglobulin dose per kilogram",
  ddw_mean                = "Mean dose-determining weight",
  doses_per_year          = "Immunoglobulin doses per year",
  price_per_gram          = "Price per gram")

tornado_axis_labels <- function(t) {
  pu   <- read.csv("parameters.csv", stringsAsFactors = FALSE)
  unit <- setNames(pu$unit,  pu$parameter_id)[t$parameter_id]
  full <- setNames(pu$label, pu$parameter_id)[t$parameter_id]
  unit[is.na(unit)] <- ""; full[is.na(full)] <- t$parameter_id[is.na(full)]
  lab <- ifelse(t$parameter_id %in% names(TORNADO_LABELS),
                TORNADO_LABELS[t$parameter_id], full)
  g <- function(v) trimws(formatC(v, digits = 3, format = "g"))
  rng <- ifelse(unit == "proportion", sprintf("%s%% to %s%%", g(t$low * 100), g(t$high * 100)),
         ifelse(unit %in% c("months", "years"), sprintf("%s to %s %s", g(t$low), g(t$high), unit),
                sprintf("%s to %s", g(t$low), g(t$high))))
  if (!is.null(t$range_label)) rng <- ifelse(is.na(t$range_label), rng, t$range_label)
  unname(sprintf("%s  (%s)", lab, rng))
}

# ---- Figure 3: tornado, base scenario ---------------------------------------
# `rows` selects which rows of the ordered tornado table this figure draws, so
# the main text and the supplement are two slices of one computation rather
# than two computations (12 Sep 2026). Every bar is an estimated or elicited
# parameter: the scenario variables are carried by the scenario table instead.
fig_tornado <- function(t, file, rows = seq_len(min(TORNADO_MAIN_N, nrow(t)))) {
  t <- t[rows, , drop = FALSE]; t <- t[nrow(t):1, ]
  n <- nrow(t); base <- t$base[1] / 1e6
  # Height scales with the bar count so the three-bar supplemental figure has
  # the same bar pitch as the ten-bar main-text one.
  open_png(file, width = 9.5, height = 1.0 + 0.4 * n)
  par(mar = c(3.6, 19, 1.0, 2), oma = c(0.8, 0, 0.4, 0))
  lo <- pmin(t$grams_at_low, t$grams_at_high) / 1e6
  hi <- pmax(t$grams_at_low, t$grams_at_high) / 1e6
  xr <- range(c(lo, hi)); xr <- xr + c(-1, 1) * diff(xr) * 0.08
  plot(NA, xlim = xr, ylim = c(0.4, n + 0.6), axes = FALSE, xlab = "", ylab = "")
  abline(v = pretty(xr), col = PAL$grid, lwd = 1)
  axis(1, at = pretty(xr), lwd = 0, lwd.ticks = 1, col.ticks = PAL$grid)
  mtext("Cumulative additional immunoglobulin demand 2027-2036 (million grams)", side = 1, line = 2.2, cex = 0.85, col = PAL$text2)
  cols <- c(estimated = PAL$estimated, elicited = PAL$elicited)
  col <- cols[t$evidence]
  rect(lo, seq_len(n) - 0.32, hi, seq_len(n) + 0.32, col = col, border = PAL$surface, lwd = 2)
  abline(v = base, col = PAL$text2, lwd = 1)
  axis(2, at = seq_len(n), labels = tornado_axis_labels(t), lwd = 0, cex.axis = 0.66)
  legend("bottomleft", inset = c(0.01, 0.02), bty = "n", cex = 0.72,
         legend = c("Empirically anchored base", "Elicited (judgement)"),
         fill = c(PAL$estimated, PAL$elicited), border = NA, text.col = PAL$text2)
  dev.off()
  invisible(file)
}

# ---- Figure 4: share of the NBA counterfactual, base scenario -------------
# Not called since 21 Sep 2026: the share figure was removed from the manuscript.
fig_share <- function(annual, file, growth, scenario = "base") {
  a <- annual[annual$scenario == scenario, ]
  panels <- list(
    list(k = "share_national", ttl = "Share of projected national immunoglobulin issue"),
    list(k = "share_mm",       ttl = "Share of projected immunoglobulin issue to multiple myeloma"))
  open_png(file, width = 8.5, height = 3.9)
  par(mfrow = c(1, 2), mar = c(3.2, 4.4, 2.2, 1.5), oma = c(0.8, 0, 0.6, 0))
  for (pn in panels) {
    d <- a[a$quantity == pn$k, ]; yrs <- d$year
    ymax <- max(d$q975) * 100 * 1.12
    plot(NA, xlim = c(min(yrs) - 0.3, max(yrs) + 0.3), ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "Per cent")
    hgrid(pretty(c(0, ymax)))
    axis(1, at = yrs, lwd = 0, lwd.ticks = 1, col.ticks = PAL$grid, cex.axis = 0.7)
    axis(2, at = pretty(c(0, ymax)), lwd = 0)
    ribbon(yrs, d$q025 * 100, d$q975 * 100, PAL$total)
    line_with_ring(yrs, d$median * 100, PAL$total)
    text(max(yrs), tail(d$median, 1) * 100, sprintf("%.1f%%", tail(d$median, 1) * 100),
         pos = 3, cex = 0.72, col = PAL$text2, xpd = NA)
    title(main = pn$ttl, adj = 0, cex.main = 0.85, font.main = 1, col.main = PAL$text)
  }
  dev.off()
  invisible(file)
}

write_captions <- function(files, cum, growth, file, torn = NULL, annual = NULL) {
  # The Figure 4 legend states how many swings are drawn and how many exist;
  # both are read from the tornado table so the sentence cannot go stale.
  num_word <- function(n) {
    w <- c("one", "two", "three", "four", "five", "six", "seven", "eight",
           "nine", "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen",
           "sixteen", "seventeen", "eighteen", "nineteen", "twenty")
    if (n >= 1 && n <= length(w)) w[n] else as.character(n)
  }
  n_all  <- if (is.null(torn)) NA else nrow(torn)
  n_main <- if (is.null(torn)) NA else min(TORNADO_MAIN_N, n_all)
  # Legends replaced on 10 Dec 2026 with the rewrite's (revision-drafts/
  # figure-legends-v0.1.md), in the main text's terms and for nine scenarios;
  # numerals, not words, as the journal style has them. The Figure 4 legend
  # still reads its counts from the tornado table, and now also reads the base
  # case and the simulation median, so none of the four numbers can go stale.
  # `growth` is unused and kept so the call in 00_run.R is unchanged.
  swings <- if (is.null(torn)) "The largest effects are shown" else if (n_main < n_all)
    sprintf("The %d largest of %d effects are shown", n_main, n_all) else
    sprintf("All %d effects are shown", n_all)
  base_line <- if (is.null(torn)) "The vertical line is the base case." else
    sprintf("The vertical line is the base case (%.2f million g), which differs from the simulation median (%.2f million g).",
            torn$base[1] / 1e6,
            cum$median[cum$scenario == "base" & cum$quantity == "grams_total"] / 1e6)
  # The Figure 2 legend names the year the median peaks before the belantamab
  # dip and the year it bottoms. Both are read from the annual table: on
  # 10 Dec 2026 the trough moved from 2031 to 2032 when cilta-cel uptake took
  # the surveyed speed. The run stops if the median no longer rises, dips and
  # rises again, because the sentence would then be wrong.
  shape <- ""
  if (!is.null(annual)) {
    a <- annual[annual$scenario == "base" & annual$quantity == "grams_total", ]
    a <- a[order(a$year), ]
    d <- sign(diff(a$median))
    turns <- which(diff(d) != 0)
    if (length(turns) != 2 || d[1] != 1 || d[length(d)] != 1)
      stop("Figure 2 legend: the base-case median no longer rises, dips and rises again; rewrite the legend in write_captions()")
    shape <- sprintf(" Median demand rises to %d, dips to %d, and then rises through %d.",
                     a$year[turns[1] + 1], a$year[turns[2] + 1], max(a$year))
  }
  cap <- c(
    "# Figure captions",
    "",
    "Numbering matches the manuscript. Figure 1 is the cascade schematic and is not generated by this pipeline.",
    "Figures 2 to 4 carry no title, subtitle or footer: the title is the Word caption and the legend is the",
    "paragraph beneath it. Both are reproduced here so the two stay in step.",
    "",
    sprintf("**Figure 2** (`%s`). Additional immunoglobulin demand attributable to bispecific antibodies and cilta-cel in multiple myeloma, Australia, 2027 to 2036, without and with belantamab.", basename(files$annual)),
    "",
    paste0("> Demand per year; median and 95% uncertainty interval. Left panel: without the belantamab effect on bispecific uptake. Right panel: the base case, in which belantamab is assumed to reduce fourth-line bispecific use from early 2029.", shape, " The fall is in demand attributable to these 2 therapy classes; immunoglobulin use arising from belantamab itself is not included. The 2 panels share one scale. Gray shows the median and interval of the total, summed across classes within each simulation. The right axis converts grams to Australian dollars at the base-case price per gram."),
    "",
    sprintf("**Figure 3** (`%s`). Cumulative additional immunoglobulin demand by scenario, 2027 to 2036.", basename(files$scenarios)),
    "",
    "> Lines show median cumulative additional immunoglobulin demand. The shaded band shows the base-case 95% uncertainty interval at each year. Table 2 reports the 2027 to 2036 intervals. Supplemental Table 5 reports the alternative calculations of the overlap between immunoglobulin receipt, eligibility, and prior immunoglobulin use, and the analysis using between-clinician standard deviations. The right axis converts grams to Australian dollars at the base-case price per gram.",
    "",
    sprintf("**Figure 4** (`%s`). One-way sensitivity analysis of cumulative additional immunoglobulin demand, 2027 to 2036, base case.", basename(files$tornado)),
    "",
    sprintf("> Each input is set to its stated low and high value with all others at base, except that the 2 long-term bispecific uptake levels, without and with belantamab, are moved together between the 2.5th and 97.5th percentiles of their distributions. %s %s (supplemental Table 3). Color shows whether the base value was estimated from data or elicited.", base_line, swings),
    ""
  )
  writeLines(cap, file)
  invisible(file)
}
