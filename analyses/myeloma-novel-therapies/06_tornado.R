# 06_tornado.R -- one-way sensitivity on the base scenario. Each parameter
# is set to its stated low and high with everything else at base; the
# outcome is cumulative grams 2027-2036. Bars carry the evidence class so the
# reader can see that the parameters at the top are assumptions, not
# measurements. Since the scenario variables were dropped (TORNADO_DROP and
# the removal of TORNADO_EXTRA, 12 Sep 2026) every bar is either a measurement
# or an elicitation, and the two classes are the whole of the legend.

# The two bispecific uptake plateaus (without and with belantamab) are paired
# by quantile in the simulation, so they share ONE bar: both are moved together
# between common ranks 0.025 and 0.975 of their fitted distributions, each
# quantile function evaluated directly on the rank, the same mapping as the
# simulation and the only movement it allows. Under the empirical fit of 9 Dec
# 2026 (decision 12(a)) the ends are (0.4575, 0.35) and (0.79, 0.78), and the
# deterministic pair (0.70, 0.40) is the same locus at rank 0.5. Every other
# bar, the two other survey inputs included, still runs between the row's low
# and high; for those two survey rows that is the whole support, the lowest
# to the highest best estimate, not an approximate 95% range. The figure
# therefore mixes two conventions and shows selected conditional contrasts,
# not variance contributions. A one-way bar for either alone would run
# through combinations the pairing forbids (the survey's highest with-belantamab
# answer exceeds the base no-belantamab plateau). The row's low and high hold
# the no-belantamab values and `range_label` prints both pairs (C059, Nov 2026).
TORNADO_PAIRED_ID <- "uptake_plateaus_bisp_paired"
TORNADO_PAIRED_Q  <- c(0.025, 0.975)

tornado <- function(psa, inputs) {
  pars <- inputs$pars
  ids  <- setdiff(psa$sampled, c(TORNADO_DROP, PAIRED_PARENT))
  p0   <- psa$p0
  pats <- inputs$patients
  scn  <- SCENARIOS$base
  f <- function(p) { ps <- scn$apply(p, default_settings()); cumulative(run_cascade(ps$p, ps$s, pats))[["grams_total"]] }
  base <- f(p0)
  rows <- lapply(ids, function(id) {
    r <- pars[pars$parameter_id == id, ]
    if (is.na(r$low_num) || is.na(r$high_num)) return(NULL)
    pl <- p0; pl[id] <- r$low_num
    ph <- p0; ph[id] <- r$high_num
    data.frame(parameter_id = id, label = r$label,
               evidence = r$evidence,
               low = r$low_num, high = r$high_num,
               grams_at_low = f(pl), grams_at_high = f(ph), base = base,
               range_label = NA_character_)
  })
  qq <- paired_plateau_quantiles(TORNADO_PAIRED_Q, inputs)
  q0 <- qq$parent
  q1 <- qq$paired
  pl <- p0; pl[PAIRED_PARENT] <- q0[1]; pl["uptake_plateau_bisp_belantamab"] <- q1[1]
  ph <- p0; ph[PAIRED_PARENT] <- q0[2]; ph["uptake_plateau_bisp_belantamab"] <- q1[2]
  rows[[length(rows) + 1]] <- data.frame(
    parameter_id = TORNADO_PAIRED_ID,
    label = "Bispecific uptake plateaus without and with belantamab, moved together between the 2.5th and 97.5th percentiles of their fitted distributions",
    evidence = "elicited", low = q0[1], high = q0[2],
    grams_at_low = f(pl), grams_at_high = f(ph), base = base,
    range_label = sprintf("%.0f%%, %.0f%% to %.0f%%, %.0f%%",
                          100 * q0[1], 100 * q1[1], 100 * q0[2], 100 * q1[2]))
  t <- do.call(rbind, rows)
  t$swing <- abs(t$grams_at_high - t$grams_at_low)
  t <- t[order(-t$swing), ]
  rownames(t) <- NULL
  t
}

# One-way sensitivity on the scenario variables (review finding R3, 16-18 Sep
# 2026). Each scenario variable held at its base in every run is set to its
# parameters.csv low, base and high, one at a time, inside the scenario that
# reads it; the scenario's own settings apply and everything else stays at
# base. Deterministic: no random draw is used, so the PSA stream is untouched.
# Feeds supplemental Table 6 through output/oneway_scenario_variables.csv.
# The bispecific plateau left this list in Nov 2026: it is sampled and sits in
# the tornado instead.
ONEWAY_SCENARIO_VARIABLES <- list(
  list(scenario = "base",         parameter_id = "uptake_plateau_cart"),
  list(scenario = "bisp_l3",      parameter_id = "dur_bisp_ontx_l3"),
  list(scenario = "bisp_l3_late", parameter_id = "dur_bisp_ontx_l3"))

oneway_scenario_variables <- function(psa, inputs) {
  pars <- inputs$pars
  pats <- inputs$patients
  j36  <- which(CFG$report_years == 2036)
  rows <- lapply(ONEWAY_SCENARIO_VARIABLES, function(v) {
    r <- pars[pars$parameter_id == v$parameter_id, ]
    stopifnot(nrow(r) == 1, !is.na(r$low_num), !is.na(r$base_num), !is.na(r$high_num))
    vals <- c(low = r$low_num, base = r$base_num, high = r$high_num)
    do.call(rbind, lapply(names(vals), function(s) {
      ps <- SCENARIOS[[v$scenario]]$apply(psa$p0, default_settings())
      p  <- ps$p; p[v$parameter_id] <- vals[[s]]
      out <- run_cascade(p, ps$s, pats)
      data.frame(scenario = v$scenario, parameter_id = v$parameter_id,
                 setting = s, value = vals[[s]],
                 cumulative_grams = sum(out$grams_total),
                 grams_2036 = out$grams_total[j36])
    }))
  })
  t <- do.call(rbind, rows)
  rownames(t) <- NULL
  stopifnot(nrow(t) == 3 * length(ONEWAY_SCENARIO_VARIABLES),
            !anyDuplicated(t[, c("scenario", "parameter_id", "setting")]),
            all(is.finite(t$cumulative_grams)), all(t$cumulative_grams > 0))
  t
}
