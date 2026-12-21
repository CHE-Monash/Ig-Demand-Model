# tools/supplement_side_runs.R -- the supplement's separate runs (10 Dec 2026).
#
#   Rscript tools/supplement_side_runs.R [n_draws] [seed]   (defaults 40000, 20260828)
#
# Three figures in the supplement come from runs that 00_run.R does not make
# and that no saved output held. This script makes them on the run of record's
# code and inputs and writes one csv each under output/side_runs/. It sources
# 01 to 04 unchanged and writes nothing 00_run.R writes.
#   cart_joint_fitness.csv   S3: bounds on the joint cilta-cel fitness fraction
#   loading_dose.csv         S3 and S5: loading share; dose rescaling factors
#   fifth_line_uplift.csv    S4: fifth-line starts up 20%
#   independent_uptake_levels.csv  S3: how often the level with belantamab would
#                            exceed the level without it if drawn independently
#   survey_inputs.csv        S3 and supplemental Table 1: the 5 ordered best
#                            estimates of each survey input, with the mean and SD
#                            of its sampling distribution worked from them, and
#                            the covariance of the 2 uptake levels
#   per_recipient_scale.csv  S3: Ig per 100 recipients at an earlier line,
#                            bispecific antibody against cilta-cel (arithmetic
#                            on the base-case inputs, not a model run)
args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 40000L
SEED <- if (length(args) >= 2) as.integer(args[2]) else 20260828L
here <- local({ f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(sub("^--file=", "", f[1])))) else getwd() })
setwd(here)
for (f in c("01_load.R", "02_scenarios.R", "03_cascade.R", "04_psa.R")) source(f)
inputs <- load_model_inputs(here, "empirical"); p0 <- build_parameter_vector(inputs); pats <- inputs$patients
det <- function(p = p0, pt = pats) run_cascade(p, default_settings(), pt)
tot <- function(...) cumulative(det(...))[["grams_total"]]
b <- det(); B <- sum(b$grams_total)
out_dir <- file.path(here, "output", "side_runs"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
w <- function(d, f) { write.csv(d, file.path(out_dir, f), row.names = FALSE); print(d, row.names = FALSE, digits = 8) }

# ---- a. cilta-cel joint fitness -----------------------------------------------
# The base case multiplies the three marginal proportions. Whatever their
# dependence, the joint fraction lies between the Frechet bounds
# max(0, sum - 2) and min. Each is run by putting the joint value on the ECOG
# input and 1 on the other two. The ECOG-kidney association is an odds ratio
# on those two marginals (Plackett), with the liver criterion independent.
m <- p0[c("fitness_cart_ecog", "fitness_cart_renal_mrdr", "fitness_cart_hepatic")]
fj <- function(j) { p <- p0; p["fitness_cart_ecog"] <- j; p["fitness_cart_renal_mrdr"] <- 1; p["fitness_cart_hepatic"] <- 1; tot(p) }
p11 <- function(a, c, or) { if (or == 1) return(a * c); s <- 1 + (a + c) * (or - 1); (s - sqrt(s^2 - 4 * or * (or - 1) * a * c)) / (2 * (or - 1)) }
stopifnot(isTRUE(all.equal(fj(prod(m)), B)))          # the product reproduces the base case
cases <- list(c("product of the 3 proportions (base case)", unname(prod(m))), c("lower bound, max(0, sum - 2)", max(0, sum(m) - 2)), c("upper bound, min", unname(min(m))))
for (or in c(0.65, 1.74, 4.66)) cases[[length(cases) + 1]] <- c(sprintf("ECOG-kidney odds ratio %.2f, liver independent", or), unname(p11(m[1], m[2], or) * m[3]))
A <- do.call(rbind, lapply(cases, function(x) { j <- as.numeric(x[2]); g <- fj(j)
  data.frame(case = x[1], joint_fitness = j, cumulative_grams_deterministic = g, change_from_base_pct = 100 * (g / B - 1)) }))
cat("\na. cilta-cel joint fitness\n"); w(A, "cart_joint_fitness.csv")

# ---- b. loading dose ----------------------------------------------------------
# Loading share: 1 - maintenance grams / all grams, deterministic, where
# maintenance grams are patient-years on Ig x doses per year x dose x weight.
# It is also the loading share of infusions, since every dose is dose x weight.
# With the loading dose held at 0.4 g/kg, only the maintenance part scales.
maint <- sum(b$patients_on_ig) * p0[["doses_per_year"]] * p0[["dose_gkg"]] * p0[["ddw_mean"]]
L <- 1 - maint / B; per_inf <- p0[["dose_gkg"]] * p0[["ddw_mean"]]
p_no <- p0; p_no["loading_fraction"] <- 0
stopifnot(isTRUE(all.equal(tot(p_no), maint)))        # maintenance grams = the run with no loading dose
rows <- list(data.frame(quantity = c("cumulative grams, deterministic", "maintenance grams", "loading grams", "loading share of grams", "infusions", "loading infusions", "loading share of infusions"),
                        value = c(B, maint, B - maint, L, B / per_inf, (B - maint) / per_inf, ((B - maint) / per_inf) / (B / per_inf))))
for (dd in c(0.5, 0.6)) { p <- p0; p["dose_gkg"] <- dd; f <- tot(p) / B
  rows[[length(rows) + 1]] <- data.frame(quantity = c(sprintf("factor at %.1f g/kg, maintenance and loading together", dd), sprintf("factor at %.1f g/kg, loading fixed at 0.4 g/kg", dd)),
                                         value = c(f, 1 + (dd / p0[["dose_gkg"]] - 1) * (1 - L))) }
cat("\nb. loading dose\n"); w(do.call(rbind, rows), "loading_dose.csv")

# ---- c. fifth-line starts up 20% ----------------------------------------------
pt <- pats; pt$starting["L5", ] <- pt$starting["L5", ] * 1.2
pt2 <- pt; pt2$prevalent["L5", ] <- pt2$prevalent["L5", ] * 1.2
C <- data.frame(case = c("base", "fifth-line starts x 1.2", "fifth-line starts and patients on fifth line at 1 January x 1.2"),
                statistic = "deterministic", cumulative_grams = c(B, tot(pt = pt), tot(pt = pt2)))
if (N > 0) {
  dr <- add_paired_plateaus(draw_parameters(inputs, N, SEED), inputs)
  g <- sapply(list(pats, pt, pt2), function(P) run_scenario_psa(SCENARIOS$base, p0, dr, P)$cumulative[, "grams_total"])
  C <- rbind(C, data.frame(case = C$case, statistic = sprintf("median of %d draws, seed %d", N, SEED), cumulative_grams = apply(g, 2, median)))
  if (N == 40000L && SEED == 20260828L) {
    saved <- read.csv(file.path(here, "output", "cumulative_by_scenario.csv")); saved <- saved[saved$scenario == "base" & saved$quantity == "grams_total", ]
    stopifnot(abs(median(g[, 1]) - saved$median) < 1e-6, abs(B - saved$deterministic) < 1e-6)
    cat("\nbase median and deterministic total reproduce cumulative_by_scenario.csv\n")
  }
}
C$change_from_base_pct <- 100 * (C$cumulative_grams / ave(C$cumulative_grams, C$statistic, FUN = function(x) x[1]) - 1)
cat("\nc. fifth-line starts up 20%\n"); w(C, "fifth_line_uplift.csv")

# ---- d. the 2 uptake levels drawn independently ---------------------------------
# In the model both levels are read at one percentile, so the level with
# belantamab never exceeds the other. Drawn at independent percentiles it would:
# the probability is computed on a 4000 x 4000 grid of percentile midpoints, and
# again by simulation with its own seed (it uses none of the model's draws).
n0 <- SURVEY_NODES[[PAIRED_PARENT]]; n1 <- SURVEY_NODES[[PAIRED_PLATEAUS[1]]]
g <- (seq_len(4000) - 0.5) / 4000
q0 <- empirical_quantile(g, n0); q1 <- empirical_quantile(g, n1)
p_grid <- mean(outer(q1, q0, ">"))
D <- data.frame(method = "grid of percentile midpoints, 4000 x 4000", draws = NA, probability_with_exceeds_without = p_grid)
if (N > 0) { set.seed(SEED + 1L)
  D <- rbind(D, data.frame(method = sprintf("simulation, seed %d", SEED + 1L), draws = N,
                           probability_with_exceeds_without = mean(empirical_quantile(runif(N), n1) > empirical_quantile(runif(N), n0)))) }
cat("\nd. uptake levels drawn independently\n"); w(D, "independent_uptake_levels.csv")

# ---- e. Ig per 100 recipients at an earlier line --------------------------------
# New Ig starters per 100 recipients x (maintenance grams over the course +
# loading grams x loading proportion). Bispecific antibody: the third-line time
# on therapy plus Ig after stopping, less the 1-month lag. No extended course.
g_py <- p0[["dose_gkg"]] * p0[["ddw_mean"]] * p0[["doses_per_year"]]; lg <- p0[["loading_fraction"]] * per_inf
st_b <- 100 * min(p0[["tx_rate_bisp"]], p0[["elig_bisp"]]) * (1 - p0[["prevalent_ig_rate"]])
mo_b <- p0[["dur_bisp_ontx_l3"]] + p0[["dur_bisp_tail"]] - CFG$ig_lag_months[["bisp"]]
st_c <- 100 * min(p0[["tx_rate_cart"]], p0[["elig_cart"]]); mo_c <- p0[["dur_cart_total"]]
E <- data.frame(therapy = c("bispecific antibody at an earlier line", "cilta-cel"), new_ig_starters_per_100 = c(st_b, st_c), ig_course_months = c(mo_b, mo_c),
                grams_per_100_recipients = c(st_b * (g_py * mo_b / 12 + lg), st_c * (g_py * mo_c / 12 + lg)))
E$ratio_to_bispecific <- E$grams_per_100_recipients / E$grams_per_100_recipients[1]
cat("\ne. Ig per 100 recipients at an earlier line\n"); w(E, "per_recipient_scale.csv")

# ---- f. the survey inputs --------------------------------------------------------
# Not a run: the ordered estimates as 01_load.R holds them, and the moments of
# the interpolated distribution each is sampled from (analytic, not simulated).
Fs <- do.call(rbind, lapply(names(SURVEY_NODES), function(id) { n <- SURVEY_NODES[[id]]; m <- empirical_moments(n)
  data.frame(parameter_id = id, t(setNames(n, paste0("estimate_", 1:5))), mean = m[["mean"]], sd = sqrt(m[["var"]]),
             covariance_with_uptake_plateau_bisp = if (id %in% c(PAIRED_PARENT, PAIRED_PLATEAUS)) empirical_covariance(SURVEY_NODES[[PAIRED_PARENT]], n) else NA) }))
cat("\nf. survey inputs\n"); w(Fs, "survey_inputs.csv")

