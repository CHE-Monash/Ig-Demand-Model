# 05_summarise.R -- tables: annual and cumulative results per scenario,
# per-patient increments, initiators, the distribution-fit diagnostic, and
# the delta-method cross-check.

qsum <- function(x) c(mean = mean(x), median = median(x),
                      q025 = unname(quantile(x, 0.025)),
                      q975 = unname(quantile(x, 0.975)))

# Share-of-issue sensitivity. The shares divide the increment by the NBA's own
# projection, so they move with the assumed growth of that projection and not with
# anything in the cascade. Reported for the base scenario at the baseline_growth
# base, low and high, using the same PSA draws of grams_total for the numerator.
summarise_share_sensitivity <- function(psa, inputs) {
  pr <- inputs$pars[inputs$pars$parameter_id == "baseline_growth", ]
  gs <- c(base = pr$base_num, low = pr$low_num, high = pr$high_num)
  b0 <- inputs$base[["baseline_grams_total"]]
  m0 <- inputs$base[["baseline_grams_mm"]]
  r  <- psa$results[["base"]]
  yrs <- CFG$report_years
  rows <- list()
  for (nm in names(gs)) {
    f <- (1 + gs[[nm]])^(yrs - CFG$baseline_year)
    for (j in seq_along(yrs)) {
      for (den in c("national", "mm")) {
        cf <- if (den == "national") b0 * f[j] else m0 * f[j]
        q <- qsum(r$annual[["grams_total"]][, j] / cf)
        rows[[length(rows) + 1]] <- data.frame(
          growth_role = nm, growth_rate = gs[[nm]], denominator = den,
          year = yrs[j], counterfactual_grams = cf,
          deterministic = r$deterministic[["grams_total"]][j] / cf,
          mean = q[["mean"]], median = q[["median"]],
          q025 = q[["q025"]], q975 = q[["q975"]])
      }
    }
  }
  do.call(rbind, rows)
}

# Secondary outcomes, base scenario only: plasma, donations, infusions and hospital
# administration cost. Reported in the manuscript text, not in a table or figure.
# Every quantity is a fixed rescaling of grams_total within each draw, so the
# interval is the grams interval rescaled: no resampling, and none of the
# conversion rows is sampled or enters the tornado. The conversion rows are
# published aggregates in parameters.csv (layer = secondary).
#
# Infusions: every infusion in the cascade, maintenance or loading, is
# dose_gkg x ddw_mean grams (g_py and load_g in 03_cascade.R), so
# grams_total / (dose_gkg x ddw_mean) is exactly the maintenance doses
# (patients_on_ig x doses_per_year) plus the loading doses, with each load in the
# year Ig starts, as the cascade books it. patients_on_ig x doses_per_year +
# ig_new_* would date the loads by the year therapy starts instead, the edge error
# review finding R6 removed from the grams; it differs by about 0.1% cumulatively.
# From 9 Dec 2026 (C081) the loading doses are loading_fraction x new Ig starters,
# not one per starter. The loading share printed in the infusions_cum note is
# computed here from the deterministic run, infusions less maintenance doses over
# infusions; it is not an assumed figure, and it is also the loading share of grams
# because every infusion is the same number of grams.
#
# Administration cost falls on the hospital and product cost on the national
# blood arrangements: they are reported separately and never summed.
summarise_secondary <- function(psa, inputs) {
  v  <- inputs$base
  r  <- psa$results[["base"]]
  yrs <- CFG$report_years
  j36 <- which(yrs == 2036)
  yields <- c(yield_2024_25 = v[["ig_yield_per_tonne_2425"]],
              yield_2023_24 = v[["ig_yield_per_tonne_2324"]])
  t_don  <- v[["plasma_t_per_donation"]]
  collected <- v[["plasma_supplied_t_2425"]]
  admin  <- c(direct = v[["admin_cost_per_infusion"]],
              direct_plus_indirect = v[["admin_cost_per_infusion"]] +
                                     v[["admin_indirect_per_infusion"]])

  g_draw <- r$annual[["grams_total"]]                     # [draw, year]
  g_det  <- r$deterministic[["grams_total"]]
  per_inf_draw <- psa$p0[["dose_gkg"]] * psa$draws[, "ddw_mean"]
  per_inf_det  <- psa$p0[["dose_gkg"]] * psa$p0[["ddw_mean"]]
  inf_draw <- g_draw / per_inf_draw
  inf_det  <- g_det / per_inf_det

  # Guard the identity: the loads it implies must match loading_fraction x the
  # new Ig starters to within the horizon-edge shift, or the cascade has stopped
  # dosing loads at the maintenance dose and this conversion is wrong. The
  # tolerance is 5% of the starters, as it was when the fraction was 1.
  maint_det <- r$deterministic[["patients_on_ig"]] * psa$p0[["doses_per_year"]]
  starters  <- r$deterministic[["ig_new_bisp"]] + r$deterministic[["ig_new_cart"]] +
               r$deterministic[["ig_new_up"]]
  loads_det <- inf_det - maint_det
  load_frac <- psa$p0[["loading_fraction"]]
  if (any(loads_det < -1e-6) ||
      abs(sum(loads_det) - load_frac * sum(starters)) > 0.05 * load_frac * sum(starters) + 1e-6)
    stop("secondary outcomes: infusions implied by grams do not reconcile with ",
         "maintenance doses plus loading_fraction x one load per new Ig starter")

  rows <- list()
  add <- function(q, variant, period, unit, det, x, note) {
    s <- qsum(x)
    rows[[length(rows) + 1]] <<- data.frame(
      quantity = q, variant = variant, period = period, unit = unit,
      deterministic = det, mean = s[["mean"]], median = s[["median"]],
      q025 = s[["q025"]], q975 = s[["q975"]], note = note)
  }
  cum <- function(m) rowSums(m)
  for (y in names(yields)) {
    k <- yields[[y]]
    add("tonnes_plasma_cum", y, "2027-2036", "tonnes", sum(g_det) / k, cum(g_draw) / k,
        sprintf("grams_total / %s g domestic Ig issued per tonne supplied", format(k)))
    add("tonnes_plasma_2036", y, "2036", "tonnes", g_det[j36] / k, g_draw[, j36] / k,
        sprintf("grams_total / %s g per tonne", format(k)))
  }
  for (y in names(yields)) {
    k <- yields[[y]] * t_don
    add("donations_cum", y, "2027-2036", "donations", sum(g_det) / k, cum(g_draw) / k,
        sprintf("ESTIMATE: plasmapheresis-donation equivalents at %s t (about 750 mL) per donation, %.2f g Ig per donation",
                format(t_don), k))
    add("donations_2036", y, "2036", "donations", g_det[j36] / k, g_draw[, j36] / k,
        sprintf("ESTIMATE: %.2f g Ig per donation", k))
  }
  add("infusions_cum", "maintenance_plus_loading", "2027-2036", "infusions",
      sum(inf_det), cum(inf_draw),
      sprintf("grams_total / (dose_gkg x ddw_mean); loading doses %.1f%% of the deterministic total",
              100 * sum(loads_det) / sum(inf_det)))
  add("infusions_2036", "maintenance_plus_loading", "2036", "infusions",
      inf_det[j36], inf_draw[, j36], "as above, annual")
  for (a in names(admin)) {
    add("admin_cost_cum", a, "2027-2036", "AUD 2023", sum(inf_det) * admin[[a]],
        cum(inf_draw) * admin[[a]],
        sprintf("infusions x AU$%s per infusion; hospital budget, NOT to be added to product cost", format(admin[[a]])))
    add("admin_cost_2036", a, "2036", "AUD 2023", inf_det[j36] * admin[[a]],
        inf_draw[, j36] * admin[[a]],
        sprintf("infusions x AU$%s per infusion; hospital budget", format(admin[[a]])))
  }
  for (y in names(yields)) {
    k <- yields[[y]]
    add("share_national_plasma_2036", y, "2036", "proportion",
        g_det[j36] / k / collected, g_draw[, j36] / k / collected,
        sprintf("2036 tonnes / %s t plasma supplied for fractionation in 2024-25", format(collected)))
  }
  do.call(rbind, rows)
}

summarise_annual <- function(psa) {
  keys <- c("grams_total", "grams_bisp", "grams_cart", "cost_total",
            "cost_bisp", "cost_cart", "share_national", "share_mm",
            "patients_on_ig", "n_bisp_init", "n_cart_init",
            "ig_new_bisp", "ig_new_cart", "carry_through", "inc_bisp", "inc_cart",
            "n_bisp_up_init", "ig_new_up", "up_share_of_l4", "n_cart_extended",
            "plateau_bisp_l4")
  rows <- list()
  for (nm in names(psa$results)) {
    r <- psa$results[[nm]]
    for (k in keys) {
      m <- r$annual[[k]]
      for (j in seq_along(CFG$report_years)) {
        q <- qsum(m[, j])
        rows[[length(rows) + 1]] <- data.frame(
          scenario = nm, year = CFG$report_years[j], quantity = k,
          deterministic = r$deterministic[[k]][j],
          mean = q[["mean"]], median = q[["median"]],
          q025 = q[["q025"]], q975 = q[["q975"]])
      }
    }
  }
  do.call(rbind, rows)
}

summarise_cumulative <- function(psa) {
  rows <- list()
  for (nm in names(psa$results)) {
    r <- psa$results[[nm]]
    det <- cumulative(r$deterministic)
    for (k in colnames(r$cumulative)) {
      q <- qsum(r$cumulative[, k])
      rows[[length(rows) + 1]] <- data.frame(
        scenario = nm, label = SCENARIOS[[nm]]$label, quantity = k,
        deterministic = det[[k]], mean = q[["mean"]], median = q[["median"]],
        q025 = q[["q025"]], q975 = q[["q975"]])
    }
  }
  do.call(rbind, rows)
}

# Cumulative path: for each scenario, cumulative demand and cost to the end of
# each report year. Each draw is cumulated FIRST and the quantiles are taken
# across draws at each year afterwards, so a year's interval is the interval of
# the cumulative total at that year, not a sum of annual quantiles. The 2027
# row therefore equals annual_by_scenario.csv and the 2036 row equals
# cumulative_by_scenario.csv; both identities are asserted in 00_run.R and
# re-checked by checks.py. Feeds Figure 3 (co-author comment C044, Nov 2026).
CUMULATIVE_PATH_QUANTITIES <- c("grams_total", "cost_total")

cumulate_draws <- function(m) {
  cm <- t(apply(m, 1, cumsum))
  dim(cm) <- dim(m)                      # keeps a one-draw matrix a matrix
  cm
}

summarise_cumulative_path <- function(psa) {
  rows <- list()
  for (nm in names(psa$results)) {
    r <- psa$results[[nm]]
    for (k in CUMULATIVE_PATH_QUANTITIES) {
      cm  <- cumulate_draws(r$annual[[k]])
      det <- cumsum(r$deterministic[[k]])
      for (j in seq_along(CFG$report_years)) {
        q <- qsum(cm[, j])
        rows[[length(rows) + 1]] <- data.frame(
          scenario = nm, label = SCENARIOS[[nm]]$label,
          year = CFG$report_years[j], quantity = k,
          deterministic = det[j],
          mean = q[["mean"]], median = q[["median"]],
          q025 = q[["q025"]], q975 = q[["q975"]])
      }
    }
  }
  t <- do.call(rbind, rows)
  rownames(t) <- NULL
  t
}

# Identities for the cumulative path. Called twice from 00_run.R: on the table
# as computed, and again on the file read back from disk, so what is checked is
# what was written. Every failure names what is wrong (reviewer finding, Nov
# 2026: the first version selected rows by scenario and quantity and looked
# only at the first and last year, so a wrong interior year key and a changed
# interior quantile both passed).
check_cumulative_path <- function(path, annual, cum) {
  stats <- c("deterministic", "mean", "median", "q025", "q975")
  want <- expand.grid(scenario = names(SCENARIOS), year = CFG$report_years,
                      quantity = CUMULATIVE_PATH_QUANTITIES, stringsAsFactors = FALSE)
  kf <- function(d) paste(d$scenario, d$year, d$quantity, sep = "|")
  if (anyDuplicated(kf(path)))
    stop("cumulative path: duplicated scenario-year-quantity key: ",
         paste(unique(kf(path)[duplicated(kf(path))]), collapse = ", "))
  miss  <- setdiff(kf(want), kf(path)); extra <- setdiff(kf(path), kf(want))
  if (length(miss) || length(extra))
    stop("cumulative path: keys are not the scenario x year x quantity grid; missing ",
         if (length(miss)) paste(miss, collapse = ", ") else "none", "; unexpected ",
         if (length(extra)) paste(extra, collapse = ", ") else "none")
  if (!all(is.finite(as.matrix(path[, stats]))))
    stop("cumulative path: non-finite value")
  near <- function(a, b) all(abs(a - b) <= 1e-9 * pmax(1, abs(b)))
  for (nm in names(SCENARIOS)) for (k in CUMULATIVE_PATH_QUANTITIES) {
    p  <- path[path$scenario == nm & path$quantity == k, ]
    a  <- annual[annual$scenario == nm & annual$quantity == k, ]
    cc <- cum[cum$scenario == nm & cum$quantity == k, ]
    p <- p[order(p$year), ]; a <- a[order(a$year), ]
    stopifnot(identical(as.integer(p$year), as.integer(CFG$report_years)),
              identical(as.integer(a$year), as.integer(CFG$report_years)))
    n <- nrow(p)
    if (!near(unlist(p[1, stats]), unlist(a[1, stats])))
      stop("cumulative path: first-year row differs from the annual table: ", nm, " ", k)
    if (!near(unlist(p[n, stats]), unlist(cc[1, stats])))
      stop("cumulative path: final-year row differs from the cumulative table: ", nm, " ", k)
    # deterministic and mean are additive across years, so every interior year
    # is pinned by the annual table; quantiles are not additive
    if (!near(p$deterministic, cumsum(a$deterministic)) || !near(p$mean, cumsum(a$mean)))
      stop("cumulative path: deterministic or mean is not the running sum of the annual table: ", nm, " ", k)
    # what the quantiles must still satisfy in every year: ordered within the
    # year, and non-decreasing across years, since annual demand is never negative
    tol <- 1e-9 * pmax(1, abs(p$median))
    if (any(p$q025 > p$median + tol) || any(p$median > p$q975 + tol))
      stop("cumulative path: quantiles out of order (q025 <= median <= q975): ", nm, " ", k)
    for (st in c("median", "q025", "q975"))
      if (any(diff(p[[st]]) < -1e-9 * pmax(1, abs(p[[st]][-1]))))
        stop("cumulative path: ", st, " falls from one year to the next: ", nm, " ", k)
  }
  invisible(TRUE)
}

# Per-patient increment, comparable to the sponsor's 5-10% (share of CAR-T
# recipients whose Ig use is new), and the grams-per-course figures that sit
# beside the NBA's observed 258 g per MM Ig patient-year (2023-24, the rebased baseline year).
summarise_per_patient <- function(psa, inputs) {
  rows <- list()
  bench <- inputs$pars[inputs$pars$parameter_id == "msac_ivig_increment", ]
  for (nm in names(psa$results)) {
    r <- psa$results[[nm]]
    add <- function(q, x, note = "") rows[[length(rows) + 1]] <<- data.frame(
      scenario = nm, quantity = q, mean = mean(x), median = median(x),
      q025 = unname(quantile(x, 0.025)), q975 = unname(quantile(x, 0.975)),
      note = note)
    add("new Ig starters per bispecific initiator", r$annual$inc_bisp[, 1],
        "min(tx_rate_bisp, elig_bisp) x (1 - prevalent_ig_rate)")
    add("new Ig starters per CAR-T recipient, 2027", r$annual$inc_cart[, 1],
        "min(tx_rate_cart, elig_cart); Liu incident rate, not netted again by the carry-through")
    add("new Ig starters per CAR-T recipient, 2036", r$annual$inc_cart[, length(CFG$report_years)],
        sprintf("as above at steady state; sponsor benchmark %s (%s-%s), applicant figure, not corroboration",
                bench$base, bench$low, bench$high))
    add("grams per Ig patient-year", r$scalar[, "grams_per_ig_patient_year"],
        "dose x dosing weight x doses per year; NBA observed 258 g per treated MM patient-year (2023-24, the baseline year) is a plausibility bound only")
    add("grams per bispecific Ig course", r$scalar[, "grams_per_course_bisp"], "")
    add("grams per CAR-T Ig course", r$scalar[, "grams_per_course_cart"], "")
  }
  do.call(rbind, rows)
}

# Distribution fit diagnostic: stated low/high versus implied 2.5/97.5%.
# `base` is the parameter row's base. For a beta or gamma that is also the
# distribution's mean; for an empirical (survey) row it is the median answer,
# and the mean differs: `sd` is that row's exact SD, and sampled_inputs.csv
# reports the mean of the values drawn.
summarise_fits <- function(inputs) {
  ids <- names(inputs$dists)[!vapply(inputs$dists, is.null, logical(1))]
  do.call(rbind, lapply(ids, function(id) {
    d <- inputs$dists[[id]]; r <- inputs$pars[inputs$pars$parameter_id == id, ]
    data.frame(parameter_id = id, family = d$family, evidence = r$evidence,
               sampled = id %in% sampled_parameters(inputs),
               paired = id %in% PAIRED_PLATEAUS,
               base = r$base_num, sd = d$sd, low_stated = r$low_num,
               high_stated = r$high_num, q025_implied = d$q[1],
               q975_implied = d$q[2])
  }))
}

# The values actually drawn, one row per sampled or paired input: what the
# simulation used, as opposed to what the fit implies (9 Dec 2026, C073).
summarise_draws <- function(psa, inputs) {
  do.call(rbind, lapply(colnames(psa$draws), function(id) {
    x <- psa$draws[, id]; r <- inputs$pars[inputs$pars$parameter_id == id, ]
    data.frame(parameter_id = id, family = inputs$dists[[id]]$family,
               drawn = id %in% psa$sampled, base = r$base_num,
               mean = mean(x), q025 = unname(quantile(x, 0.025)),
               median = median(x), q975 = unname(quantile(x, 0.975)),
               min = min(x), max = max(x))
  }))
}

# ---- first-order variance check, PRIMARY (9 Dec 2026, decision 12(a)) -----
# Gradient of cumulative output with respect to every sampled input, taken at
# the INPUT MEANS (fixed parameters at their existing values), combined with
# each input's exact marginal variance; the two bispecific plateaus enter as
# one joint block with their shared-rank covariance. The component derivatives
# are taken in parameter space and contracted with the joint covariance, so
# the pair is handled even though the mean pair lies off the pairing locus.
# The primary diagnostic is the ratio of RAW standard deviations, Monte Carlo
# over first order. Where a CV is shown, both sides are divided by the Monte
# Carlo mean. For a beta or gamma input the mean is the base; for the four
# survey inputs under the empirical fit it is not (0.6375, 0.48125, 1.75 and
# 0.1875 against bases of 0.70, 0.40, 2 and 0.175), which is why the
# base-point calculation in delta_check() below is no longer a first-order
# expansion of the simulated distribution and is kept as a local comparison.
# Agreement tests the propagation under the specified moments. It cannot
# validate the experts' bounds, the dependence assumption or the annual shape.
first_order_check <- function(psa, inputs) {
  P0 <- PAIRED_PARENT; P1 <- PAIRED_PLATEAUS[1]
  ids  <- c(psa$sampled, P1)
  pats <- inputs$patients
  scn  <- SCENARIOS$base
  f <- function(p) { ps <- scn$apply(p, default_settings()); cumulative(run_cascade(ps$p, ps$s, pats)) }
  means <- vapply(ids, function(id) inputs$dists[[id]]$mean, numeric(1))
  sds   <- vapply(ids, function(id) inputs$dists[[id]]$sd, numeric(1))
  pm <- psa$p0; pm[ids] <- means
  at <- f(pm)
  grad <- sapply(ids, function(id) {
    h <- 1e-4 * max(abs(pm[id]), 1e-3)
    pp <- pm; pn <- pm; pp[id] <- pm[id] + h; pn[id] <- pm[id] - h
    (f(pp) - f(pn)) / (2 * h)
  })
  cov01 <- paired_plateau_shapes(inputs)$paired[[P1]]$cov
  cross <- 2 * grad[, P0] * grad[, P1] * cov01
  var_fo <- ((grad^2) %*% (sds^2))[, 1] + cross
  mc <- psa$results$base$cumulative
  q  <- colnames(mc)
  out <- data.frame(
    quantity = q, value_at_input_means = at[q], mc_mean = colMeans(mc),
    mc_sd = apply(mc, 2, sd), first_order_sd = sqrt(var_fo[q]))
  out$ratio_sd_mc_to_first_order <- out$mc_sd / out$first_order_sd
  out$mc_cv <- out$mc_sd / out$mc_mean
  out$first_order_cv_on_mc_mean <- out$first_order_sd / out$mc_mean
  rownames(out) <- NULL
  own <- grad["grams_total", ]^2 * sds^2
  joint <- own[[P0]] + own[[P1]] + cross[["grams_total"]]
  keep <- setdiff(ids, c(P0, P1))
  contrib <- data.frame(parameter_id = c(keep, "uptake_plateaus_bisp_paired"),
                        share_of_first_order_variance_total_grams =
                          c(own[keep], joint) / var_fo[["grams_total"]])
  contrib <- contrib[order(-contrib$share_of_first_order_variance_total_grams), ]
  rownames(contrib) <- NULL
  stopifnot(abs(sum(contrib$share_of_first_order_variance_total_grams) - 1) < 1e-9)
  inp <- data.frame(parameter_id = ids, base = unname(psa$p0[ids]), mean = unname(means),
                    sd = unname(sds), stringsAsFactors = FALSE)
  list(table = out, contributions = contrib, inputs = inp, cov_paired = cov01)
}

# ---- delta-method cross-check at the BASE values: a LOCAL comparison ------
# From 9 Dec 2026 the primary check is first_order_check() above. This one
# differentiates at the deterministic base and divides by the deterministic
# output. It is kept, with its two output files unchanged in name and layout,
# so the SD-fit run still reproduces the 23 Nov 2026 files byte for byte; for
# that fit every mean is its base and the two calculations coincide.
# Two approximations, both against the Monte Carlo on the base scenario.
# (a) Multiplicative-chain rule from _notes.md: CV^2(product) ~ sum CV^2 of
#     the factors, for each component's cumulative grams. Duration enters as
#     ontx + tail, so its CV is that of the sum. Eligibility is a cap that
#     does not bind at the base, so it is not a factor in the chain.
# (b) General first-order delta method: numerical gradient of cumulative
#     grams with respect to each sampled parameter at the base, Var ~ sum
#     (df/dtheta)^2 Var(theta), assuming independence. This handles the
#     carry-through non-linearity and the factors shared between components.
delta_check <- function(psa, inputs) {
  # The independently sampled parameters, plus the with-belantamab plateau,
  # which is not drawn but moves with the no-belantamab plateau at a shared
  # quantile (PAIRED_PLATEAUS). The two plateaus therefore enter as one block
  # with their covariance: g0^2 Var0 + g1^2 Var1 + 2 g0 g1 Cov01 (C059).
  P0 <- PAIRED_PARENT; P1 <- "uptake_plateau_bisp_belantamab"
  ids <- c(psa$sampled, P1)
  p0  <- psa$p0
  pats <- inputs$patients
  scn <- SCENARIOS$base
  f <- function(p) { ps <- scn$apply(p, default_settings()); cumulative(run_cascade(ps$p, ps$s, pats)) }
  base <- f(p0)
  sds <- vapply(ids, function(id) inputs$dists[[id]]$sd, numeric(1))
  grad <- sapply(ids, function(id) {
    h <- 1e-4 * max(abs(p0[id]), 1e-3)
    pp <- p0; pm <- p0; pp[id] <- p0[id] + h; pm[id] <- p0[id] - h
    (f(pp) - f(pm)) / (2 * h)
  })                                       # rows: outputs, cols: params
  cov01 <- paired_plateau_shapes(inputs)$paired[[P1]]$cov
  cross <- 2 * grad[, P0] * grad[, P1] * cov01
  var_delta <- (grad^2) %*% (sds^2) + cross
  cv_delta  <- sqrt(var_delta[, 1]) / base

  # (a) the multiplicative-chain sum of CV^2
  cv <- function(id) inputs$dists[[id]]$sd / inputs$dists[[id]]$mean
  # Denominator comes from ig_course_bisp(), the same function the cascade uses,
  # so the two cannot drift apart again (review finding R4, 31 Aug 2026).
  dur_means <- c(dur_bisp_ontx = inputs$dists$dur_bisp_ontx$mean,
                 dur_bisp_tail = inputs$dists$dur_bisp_tail$mean)
  cv_dur_b <- sqrt(inputs$dists$dur_bisp_ontx$sd^2 + inputs$dists$dur_bisp_tail$sd^2) /
              ig_course_bisp(dur_means)
  cv_prev  <- inputs$dists$prevalent_ig_rate$sd / (1 - inputs$dists$prevalent_ig_rate$mean)
  chain_b <- sqrt(sum(cv("fitness_bisp")^2, cv("tx_rate_bisp")^2,
                      cv_prev^2, cv("dose_gkg")^2, cv("ddw_mean")^2, cv_dur_b^2))
  chain_c <- sqrt(sum(cv("fitness_cart_ecog")^2, cv("fitness_cart_renal_mrdr")^2,
                      cv("fitness_cart_hepatic")^2,
                      cv("tx_rate_cart")^2, cv("dose_gkg")^2, cv("ddw_mean")^2,
                      cv("dur_cart_total")^2))
  # the chain rule has no clean form for a sum (total) or for cost; left NA

  mc <- psa$results$base$cumulative
  out <- data.frame(
    quantity   = colnames(mc),
    base_value = base[colnames(mc)],
    mc_mean    = colMeans(mc),
    mc_sd      = apply(mc, 2, sd),
    mc_cv      = apply(mc, 2, sd) / colMeans(mc),
    delta_cv_gradient = cv_delta[colnames(mc)],
    # The multiplicative-chain comparison is retired from Nov 2026 and reported
    # as missing. Its premise was that each component's grams are a product of
    # the sampled factors. With bispecific uptake sampled, the plateau is a
    # factor but the speed is not, and bispecific uptake also moves CAR-T grams
    # through the carried and extended Ig courses, so neither chain is the
    # model any longer. chain_b and chain_c are still computed above, as the
    # conditional-on-uptake values, and are deliberately not written out. The
    # gradient comparison covers every sampled parameter, uptake included.
    chain_cv_sum_of_cv2 = rep(NA_real_, 4)
  )
  out$ratio_mc_to_gradient <- out$mc_cv / out$delta_cv_gradient
  out$ratio_mc_to_chain    <- out$mc_cv / out$chain_cv_sum_of_cv2
  # Contribution of each input to the delta variance of total grams. The two
  # plateaus are one row, their joint block; a split between them would be
  # arbitrary because the covariance term belongs to neither.
  own <- grad["grams_total", ]^2 * sds^2
  joint <- own[[P0]] + own[[P1]] + cross[["grams_total"]]
  keep <- setdiff(ids, c(P0, P1))
  contrib <- data.frame(parameter_id = c(keep, "uptake_plateaus_bisp_paired"),
                        share_of_delta_variance_total_grams =
                          c(own[keep], joint) / var_delta["grams_total", 1])
  contrib <- contrib[order(-contrib$share_of_delta_variance_total_grams), ]
  rownames(contrib) <- NULL
  stopifnot(abs(sum(contrib$share_of_delta_variance_total_grams) - 1) < 1e-9)
  list(table = out, contributions = contrib)
}
