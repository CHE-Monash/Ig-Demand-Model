# tools/test_model_behaviours.R -- three behaviours tested end to end (10 Dec 2026).
#
#   Rscript tools/test_model_behaviours.R [n_draws] [seed]   (defaults 40000, 20260828)
#
#   a. loading_fraction at 0, 0.147 and 1: grams move by the expected amount in
#      each therapy arm, and nothing else moves
#   b. patients whose Ig course is extended at cilta-cel are not among the new Ig
#      starts there, and their bispecific-course grams are counted once
#   c. the 2 bispecific uptake levels share one percentile through to the outputs,
#      and the covariance in the first-order check is the covariance of the draws
# Sources 01 to 05 unchanged; writes output/side_runs/model_behaviour_tests.csv
# and nothing 00_run.R writes. Exit status 1 if any test fails.
args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 40000L
SEED <- if (length(args) >= 2) as.integer(args[2]) else 20260828L
here <- local({ f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(sub("^--file=", "", f[1])))) else getwd() })
setwd(here)
for (f in c("01_load.R", "02_scenarios.R", "03_cascade.R", "04_psa.R", "05_summarise.R")) source(f)
inputs <- load_model_inputs(here, "empirical"); p0 <- build_parameter_vector(inputs); pats <- inputs$patients
LOG <- list(); fails <- 0
chk <- function(test, what, ok, detail) {
  if (!isTRUE(ok)) fails <<- fails + 1
  LOG[[length(LOG) + 1]] <<- data.frame(test = test, check = what, result = if (isTRUE(ok)) "pass" else "FAIL", detail = detail)
  cat(sprintf("%-4s %s  %s\n      %s\n", if (isTRUE(ok)) "pass" else "FAIL", test, what, detail))
}
run <- function(scn = "base", p = p0, pt = pats) { ps <- SCENARIOS[[scn]]$apply(p, default_settings()); run_cascade(ps$p, ps$s, pt) }
yrs <- CFG$report_years; rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-9))
EPS <- 1e-10   # relative tolerance for quantities that are equal up to floating-point order of operations

# ================= a. loading fraction =========================================
lf_base <- p0[["loading_fraction"]]; stopifnot(isTRUE(all.equal(lf_base, 0.147)))
load_g <- p0[["dose_gkg"]] * p0[["ddw_mean"]]; g_py <- load_g * p0[["doses_per_year"]]
R <- lapply(c(`0` = 0, `0.147` = lf_base, `1` = 1), function(lf) { p <- p0; p["loading_fraction"] <- lf; run("base", p) })
chk("a", "loading_fraction 0.147 is the base case", identical(R[["0.147"]], run()), "the run with 0.147 set by hand is identical to the base case")
# at 0, grams are maintenance only: patient-years on Ig x grams per patient-year
chk("a", "at 0 every gram is a maintenance gram", rel(R[["0"]]$grams_total, R[["0"]]$patients_on_ig * g_py) < EPS,
    sprintf("10-year total %.3f g = patient-years %.4f x %.3f g", sum(R[["0"]]$grams_total), sum(R[["0"]]$patients_on_ig), g_py))
# expected loading grams, counted independently of the cascade's own loading code: the patients
# beginning Ig in a calendar year are that year's new starters whose Ig begins the same year plus last
# year's whose Ig begins after the year end. On the model's monthly grid that carry-over is 1/12 for
# bispecific antibodies (Ig 1 month after the therapy) and 2/12 for cilta-cel (2 months). 2028 to 2036
# can be counted this way from the saved series; 2027 depends on 2026 starters, which no output holds,
# and is covered by the proportionality check below.
lagshare <- c(bisp = CFG$ig_lag_months[["bisp"]] / 12, cart = CFG$ig_lag_months[["cart"]] / 12)
j <- 2:length(yrs)
for (lf in c("0.147", "1")) for (arm in c("bisp", "cart")) {
  new <- R[[lf]][[paste0("ig_new_", arm)]]
  expect <- as.numeric(lf) * load_g * ((1 - lagshare[[arm]]) * new[j] + lagshare[[arm]] * new[j - 1])
  got <- (R[[lf]][[paste0("grams_", arm)]] - R[["0"]][[paste0("grams_", arm)]])[j]
  chk("a", sprintf("loading grams, %s arm, loading_fraction %s, 2028 to 2036", arm, lf), rel(got, expect) < EPS,
      sprintf("model %.4f g, expected %.4f g (starters beginning Ig x %s x %.2f g); largest relative difference in a year %.1e", sum(got), sum(expect), lf, load_g, rel(got, expect)))
}
for (arm in c("bisp", "cart")) {
  d1 <- R[["1"]][[paste0("grams_", arm)]] - R[["0"]][[paste0("grams_", arm)]]; d147 <- R[["0.147"]][[paste0("grams_", arm)]] - R[["0"]][[paste0("grams_", arm)]]
  chk("a", sprintf("loading grams proportional to loading_fraction, %s arm, all 10 years", arm), rel(d147, lf_base * d1) < EPS,
      sprintf("10-year loading grams %.4f at 0.147 and %.4f at 1; ratio %.6f", sum(d147), sum(d1), sum(d147) / sum(d1)))
}
gramlike <- c("grams_bisp", "grams_cart", "grams_total", "cost_bisp", "cost_cart", "cost_total", "share_national", "share_mm")
other <- setdiff(names(R[["0"]]), gramlike)
chk("a", "nothing else moves", all(vapply(other, function(k) identical(R[["0"]][[k]], R[["1"]][[k]]) && identical(R[["0"]][[k]], R[["0.147"]][[k]]), logical(1))),
    sprintf("%d other outputs identical at 0, 0.147 and 1: %s", length(other), paste(other, collapse = ", ")))
cons <- all(vapply(R, function(r) rel(r$grams_total, r$grams_bisp + r$grams_cart) < EPS && rel(r$cost_total, r$grams_total * p0[["price_per_gram"]]) < EPS &&
  rel(r$share_mm, r$grams_total / (p0[["baseline_grams_mm"]] * (1 + p0[["baseline_growth"]])^(yrs - CFG$baseline_year))) < EPS, logical(1)))
chk("a", "the gram-derived outputs follow the grams", cons, "total = bispecific + cilta-cel; cost = grams x price; percentage of Ig for MM = grams / counterfactual, at all 3 settings")
lin <- all(vapply(names(SCENARIOS), function(s) { r <- lapply(c(0, lf_base, 1), function(lf) { p <- p0; p["loading_fraction"] <- lf; run(s, p) })
  all(vapply(c("grams_bisp", "grams_cart"), function(k) rel(r[[2]][[k]] - r[[1]][[k]], lf_base * (r[[3]][[k]] - r[[1]][[k]])) < EPS, logical(1))) &&
    all(vapply(other, function(k) identical(r[[1]][[k]], r[[3]][[k]]), logical(1))) }, logical(1)))
chk("a", "the same in all 9 scenarios", lin, "loading grams proportional to loading_fraction in both arms, and no other output moves, in every scenario")

# ================= b. extended courses at cilta-cel ============================
E <- lapply(c(`0` = 0, `0.5` = 0.5, `1` = 1), function(x) { p <- p0; p["cart_extension_realised"] <- x; run("base", p) })
chk("b", "new Ig starts at cilta-cel do not depend on the extended share", identical(E[["0"]]$ig_new_cart, E[["1"]]$ig_new_cart) && identical(E[["0.5"]]$ig_new_cart, run()$ig_new_cart),
    sprintf("new starts 2036: %.3f with no, half or all carried courses extended; extended courses 2036: %.3f, %.3f, %.3f", E[["0"]]$ig_new_cart[10], E[["0"]]$n_cart_extended[10], E[["0.5"]]$n_cart_extended[10], E[["1"]]$n_cart_extended[10]))
b <- run()
chk("b", "extended courses are a share of the carried patients, not of the new starts",
    rel(b$n_cart_extended, b$n_cart_init * b$carry_through * p0[["cart_extension_realised"]]) < EPS && rel(b$ig_new_cart, b$n_cart_init * min(p0[["tx_rate_cart"]], p0[["elig_cart"]])) < EPS,
    sprintf("2036: %.2f recipients; %.2f%% already receiving Ig; %.2f extended (x %.1f); %.2f new starts (37%% of recipients)", b$n_cart_init[10], 100 * b$carry_through[10], b$n_cart_extended[10], p0[["cart_extension_realised"]], b$ig_new_cart[10]))
chk("b", "bispecific-course grams are the same whatever happens at cilta-cel", identical(E[["0"]]$grams_bisp, E[["1"]]$grams_bisp) &&
      identical(b$grams_bisp, { p <- p0; p["uptake_plateau_cart"] <- 0; run("base", p)$grams_bisp }),
    sprintf("10-year bispecific grams %.3f with no extension, with every carried course extended, and with no cilta-cel at all", sum(b$grams_bisp)))
# one cohort only: fifth-line patients in 2028 and no other year, so every extension finishes inside the horizon
pt <- pats; pt$starting["L5", ] <- 0; pt$prevalent["L5", ] <- 0; pt$starting["L5", "2028"] <- 1000
c1 <- { p <- p0; p["cart_extension_realised"] <- 1; run("base", p, pt) }; c0 <- { p <- p0; p["cart_extension_realised"] <- 0; run("base", p, pt) }
rem_b <- max(0, p0[["dur_bisp_tail"]] - CFG$bridging_months); ext_m <- CFG$ig_lag_months[["cart"]] + p0[["dur_cart_total"]] - rem_b
py_got <- sum(c1$patients_on_ig - c0$patients_on_ig); n_e <- sum(c1$n_cart_extended)
chk("b", "an extended course adds only the months after the bispecific course ends", abs(py_got / n_e - ext_m / 12) < 1e-9 && rel(sum(c1$grams_cart - c0$grams_cart), n_e * g_py * ext_m / 12) < EPS,
    sprintf("%.3f extended patients add %.4f patient-years, %.4f years each = (2 + %g - %g) / 12: the %g months the bispecific course still had to run are not added again; %.1f g = patient-years x %.2f g, no loading dose",
            n_e, py_got, py_got / n_e, p0[["dur_cart_total"]], rem_b, rem_b, sum(c1$grams_cart - c0$grams_cart), g_py))
chk("b", "that single cohort leaves bispecific grams untouched", identical(c1$grams_bisp, c0$grams_bisp) && identical(c1$grams_bisp, b$grams_bisp), "bispecific grams identical to the base case")

# ================= c. shared percentile of the 2 uptake levels =================
P0 <- PAIRED_PARENT; P1 <- PAIRED_PLATEAUS[1]
indep <- draw_parameters(inputs, N, SEED); draws <- add_paired_plateaus(indep, inputs)
u <- attr(indep, "ranks")[, P0]; n0 <- SURVEY_NODES[[P0]]; n1 <- SURVEY_NODES[[P1]]
chk("c", "both levels are read at one percentile in every draw", identical(unname(draws[, P0]), empirical_quantile(u, n0)) && identical(unname(draws[, P1]), empirical_quantile(u, n1)),
    sprintf("%d draws; each level equals its own ordered estimates read at the draw's single retained percentile; the level with belantamab exceeds the other in %d draws", N, sum(draws[, P1] > draws[, P0])))
res <- run_scenario_psa(SCENARIOS$base, p0, draws, pats)
pl <- res$annual$plateau_bisp_l4
chk("c", "the pair reaches the outputs", identical(pl[, 1], unname(draws[, P0])) && isTRUE(all.equal(pl[, 10], unname(draws[, P1]), tolerance = 1e-14)) && isTRUE(all.equal(pl[, 5], unname(draws[, P1]), tolerance = 1e-14)),
    sprintf("the long-term level in force in the cascade is the level without belantamab in 2027 and the paired level with it in 2031 and 2036, draw by draw; medians %.3f and %.3f", median(pl[, 1]), median(pl[, 10])))
cov_fo <- paired_plateau_shapes(inputs)$paired[[P1]]$cov; cov_s <- cov(draws[, P0], draws[, P1]); cov_out <- cov(pl[, 1], pl[, 10])
se <- sd((draws[, P0] - mean(draws[, P0])) * (draws[, P1] - mean(draws[, P1]))) / sqrt(N)
chk("c", "the covariance in the first-order check is the covariance of the draws", abs(cov_s - cov_fo) < 4 * se && abs(cov_out - cov_s) < 1e-12,
    sprintf("first-order check %.6f (analytic, from the ordered estimates); draws %.6f; outputs (2027 against 2036 level) %.6f; difference %.6f against a Monte Carlo standard error of %.6f; correlation %.3f, rank correlation %.3f",
            cov_fo, cov_s, cov_out, cov_s - cov_fo, se, cor(draws[, P0], draws[, P1]), cor(draws[, P0], draws[, P1], method = "spearman")))
if (N == 40000L && SEED == 20260828L) {
  ann <- read.csv(file.path(here, "output", "annual_by_scenario.csv")); a <- ann[ann$scenario == "base" & ann$quantity == "plateau_bisp_l4", ]; a <- a[order(a$year), ]
  ok <- isTRUE(all.equal(a$median, apply(pl, 2, median), tolerance = 1e-13)) && isTRUE(all.equal(a$q025, unname(apply(pl, 2, quantile, 0.025)), tolerance = 1e-13)) && isTRUE(all.equal(a$q975, unname(apply(pl, 2, quantile, 0.975)), tolerance = 1e-13))
  chk("c", "the saved run of record holds the same series", ok, sprintf("annual_by_scenario.csv, base, plateau_bisp_l4: 2027 median %.4f (%.4f-%.4f), 2036 median %.4f (%.4f-%.4f)", a$median[1], a$q025[1], a$q975[1], a$median[10], a$q025[10], a$q975[10]))
  psa <- list(results = list(base = res), draws = draws, p0 = p0, sampled = colnames(indep), ranks = attr(indep, "ranks"))
  fo <- first_order_check(psa, inputs); saved <- read.csv(file.path(here, "output", "first_order_check.csv")); tt <- fo$table[fo$table$quantity == "grams_total", ]; sv <- saved[saved$quantity == "grams_total", ]
  chk("c", "the first-order check is reproduced with that covariance", isTRUE(all.equal(tt$first_order_sd, sv$first_order_sd, tolerance = 1e-12)) && isTRUE(all.equal(tt$mc_sd, sv$mc_sd, tolerance = 1e-12)) && identical(fo$cov_paired, cov_fo),
      sprintf("first-order SD %.1f g and simulation SD %.1f g, as first_order_check.csv; ratio %.4f", tt$first_order_sd, tt$mc_sd, tt$ratio_sd_mc_to_first_order))
  # what the check would give if the pair were treated as independent, or drawn independently
  ids <- c(psa$sampled, P1); means <- vapply(ids, function(id) inputs$dists[[id]]$mean, numeric(1)); sds <- vapply(ids, function(id) inputs$dists[[id]]$sd, numeric(1))
  pm <- p0; pm[ids] <- means; f <- function(p) cumulative(run_cascade(p, default_settings(), pats))[["grams_total"]]
  grad <- vapply(ids, function(id) { h <- 1e-4 * max(abs(pm[id]), 1e-3); pp <- pm; pn <- pm; pp[id] <- pm[id] + h; pn[id] <- pm[id] - h; (f(pp) - f(pn)) / (2 * h) }, numeric(1))
  sd_nocov <- sqrt(sum(grad^2 * sds^2))
  # The covariance term is not decoration: with it the first-order SD is closer to
  # the simulation SD than without it. (Stated as a comparison, not a threshold.)
  chk("c", "the first-order check is closer to the simulation with the covariance than without it",
      abs(tt$ratio_sd_mc_to_first_order - 1) < abs(tt$mc_sd / sd_nocov - 1),
      sprintf("first-order SD with the covariance set to 0: %.1f g; simulation SD / first-order SD is %.3f without the covariance and %.3f with it; the covariance term is %.1f%% of the first-order variance",
              sd_nocov, tt$mc_sd / sd_nocov, tt$ratio_sd_mc_to_first_order, 100 * (1 - sd_nocov^2 / tt$first_order_sd^2)))
}
out <- do.call(rbind, LOG)
dir.create(file.path(here, "output", "side_runs"), recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(here, "output", "side_runs", "model_behaviour_tests.csv"), row.names = FALSE)
cat(sprintf("\n%d checks, %d failed\n", nrow(out), fails)); quit(status = if (fails) 1 else 0)
