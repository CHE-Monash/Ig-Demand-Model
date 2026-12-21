# 04_psa.R -- second-order Monte Carlo (probabilistic sensitivity analysis).
#
# Purely second order: the cascade is deterministic given its parameters, so
# the only uncertainty sampled is parameter uncertainty. Patient numbers are
# held fixed (forecast uncertainty belongs to the myeloma model and is kept
# apart, _notes.md -> What this analysis is called). Scenario switches are
# held at their scenario value; the same draws are reused across scenarios
# (common random numbers), so scenario differences are not blurred by
# sampling noise.

draw_parameters <- function(inputs, n, seed) {
  set.seed(seed)
  ids <- sampled_parameters(inputs)
  # A survey input under the empirical fit is drawn as a rank and then mapped
  # through its quantile function. The rank is kept, as the `ranks` attribute
  # (NA for every other column), because the paired plateau needs the parent's
  # rank and a flat segment makes it unrecoverable from the value. The carrier
  # draw inside draw_rank() consumes the random stream exactly as the SD-fit
  # draw does, in the same order (9 Dec 2026, decision 12(a)).
  ranks <- matrix(NA_real_, n, length(ids), dimnames = list(NULL, ids))
  draws <- sapply(ids, function(id) {
    d <- inputs$dists[[id]]
    if (is.null(d$draw_rank)) return(d$draw(n))
    ranks[, id] <<- d$draw_rank(n)
    d$qf(ranks[, id])
  })
  if (is.null(dim(draws))) draws <- matrix(draws, nrow = n, dimnames = list(NULL, ids))
  attr(draws, "ranks") <- ranks
  draws
}

# The paired plateaus, appended as columns AFTER the independent draws exist,
# so the random stream and every independent draw are exactly as they were
# before C059. See PAIRED_PLATEAUS in 02_scenarios.R.
add_paired_plateaus <- function(draws, inputs) {
  shapes <- paired_plateau_shapes(inputs)      # stops if the two fits cross
  # Empirical fit: both quantile functions on the parent's RETAINED rank.
  # SD fit: the paired beta at the quantile of the sampled parent value.
  extra <- sapply(PAIRED_PLATEAUS, function(id) {
    if (shapes$parent$family == "empirical") {
      u <- attr(draws, "ranks")[, PAIRED_PARENT]
      stopifnot(!is.null(u), !anyNA(u),
                identical(unname(shapes$parent$qf(u)), unname(draws[, PAIRED_PARENT])))
      shapes$paired[[id]]$d$qf(u)
    } else paired_plateau_value(draws[, PAIRED_PARENT], shapes, id)
  })
  if (is.null(dim(extra))) extra <- matrix(extra, nrow = nrow(draws),
                                           dimnames = list(NULL, PAIRED_PLATEAUS))
  if (any(extra > draws[, PAIRED_PARENT] + 1e-12))
    stop("a paired plateau exceeds the no-belantamab plateau in some draw")
  cbind(draws, extra)
}

# Run one scenario over all draws. Returns a list of matrices [draw, year]
# for each annual output, plus a matrix of cumulative outputs.
run_scenario_psa <- function(scn, p0, draws, pats) {
  n <- nrow(draws)
  ny <- length(CFG$report_years)
  annual_keys <- c("grams_bisp", "grams_cart", "grams_total", "cost_bisp",
                   "cost_cart", "cost_total", "share_national", "share_mm",
                   "patients_on_ig", "n_bisp_init", "n_cart_init",
                   "ig_new_bisp", "ig_new_cart", "carry_through",
                   "inc_bisp", "inc_cart", "n_bisp_up_init", "ig_new_up",
                   "up_share_of_l4", "n_cart_extended", "plateau_bisp_l4")
  out <- lapply(annual_keys, function(k) matrix(NA_real_, n, ny))
  names(out) <- annual_keys
  cum <- matrix(NA_real_, n, 4,
                dimnames = list(NULL, c("grams_bisp", "grams_cart",
                                        "grams_total", "cost_total")))
  scalar <- matrix(NA_real_, n, 3,
                   dimnames = list(NULL, c("grams_per_ig_patient_year",
                                           "grams_per_course_bisp",
                                           "grams_per_course_cart")))
  for (i in seq_len(n)) {
    p <- p0
    p[colnames(draws)] <- draws[i, ]
    ps <- scn$apply(p, default_settings())
    r  <- run_cascade(ps$p, ps$s, pats)
    for (k in annual_keys) out[[k]][i, ] <- r[[k]]
    cum[i, ] <- cumulative(r)
    scalar[i, ] <- c(r$grams_per_ig_patient_year, r$grams_per_course_bisp,
                     r$grams_per_course_cart)
  }
  # deterministic run at base values, for reference
  ps <- scn$apply(p0, default_settings())
  det <- run_cascade(ps$p, ps$s, pats)
  list(annual = out, cumulative = cum, scalar = scalar, deterministic = det)
}

run_all_scenarios <- function(inputs, n_draws, seed) {
  p0    <- build_parameter_vector(inputs)
  indep <- draw_parameters(inputs, n_draws, seed)
  draws <- add_paired_plateaus(indep, inputs)
  res <- lapply(names(SCENARIOS), function(nm) {
    message("  scenario: ", nm)
    run_scenario_psa(SCENARIOS[[nm]], p0, draws, inputs$patients)
  })
  names(res) <- names(SCENARIOS)
  list(results = res, draws = draws, p0 = p0, sampled = colnames(indep),
       ranks = attr(indep, "ranks"))
}
