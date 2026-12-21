# tools/cart_by_year.R -- cilta-cel demand by year, base case (10 Dec 2026).
#
#   Rscript tools/cart_by_year.R [n_draws] [seed]      (defaults 40000, 20260828)
#
# A side run on the run of record's draws: it sources 01 to 04 unchanged, draws
# the same parameters as 00_run.R and writes output/cart_by_year.csv. It changes
# no pipeline file and no file 00_run.R writes.
#
# Grams from extended courses are not returned by run_cascade(), so they are
# obtained by difference: each draw is run a second time with
# cart_extension_realised = 0, which removes the extended courses and nothing
# else (the script checks that), and
#   extended-course grams = grams_cart - grams_cart with no extension.
# Counts (recipients, new Ig starters, extended courses) are by year of
# cilta-cel infusion. Grams are by calendar year of Ig use, so they include Ig
# given in 2027 onward to patients infused in 2026.
args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args) >= 1) as.integer(args[1]) else 40000L
SEED <- if (length(args) >= 2) as.integer(args[2]) else 20260828L
here <- local({ f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(sub("^--file=", "", f[1])))) else getwd() })
setwd(here)
for (f in c("01_load.R", "02_scenarios.R", "03_cascade.R", "04_psa.R")) source(f)
inputs <- load_model_inputs(here, "empirical")
p0 <- build_parameter_vector(inputs); pats <- inputs$patients
draws <- add_paired_plateaus(draw_parameters(inputs, N, SEED), inputs)
yrs <- CFG$report_years; ny <- length(yrs)
keys <- c("n_cart_init", "ig_new_cart", "n_cart_extended", "grams_cart", "grams_bisp")
one <- function(p, ext = TRUE) { if (!ext) p["cart_extension_realised"] <- 0; run_cascade(p, default_settings(), pats) }
A <- lapply(keys, function(k) matrix(NA_real_, N, ny)); names(A) <- keys
G0 <- matrix(NA_real_, N, ny)
for (i in seq_len(N)) {
  p <- p0; p[colnames(draws)] <- draws[i, ]
  r <- one(p); r0 <- one(p, FALSE)
  for (k in keys) A[[k]][i, ] <- r[[k]]
  G0[i, ] <- r0$grams_cart
  # removing the extension must change cilta-cel grams only
  stopifnot(identical(r$grams_bisp, r0$grams_bisp), identical(r$ig_new_cart, r0$ig_new_cart),
            identical(r$n_cart_init, r0$n_cart_init), all(r0$n_cart_extended == 0),
            all(r$grams_cart - r0$grams_cart >= -1e-9))
}
d <- one(p0); d0 <- one(p0, FALSE)
EXT <- A$grams_cart - G0; ext_det <- d$grams_cart - d0$grams_cart
rows <- list()
add <- function(q, unit, det_y, M, det_tot = sum(det_y), tot = rowSums(M)) {
  st <- function(x) c(median = median(x), q025 = unname(quantile(x, 0.025)), q975 = unname(quantile(x, 0.975)))
  for (j in seq_len(ny)) rows[[length(rows) + 1]] <<- data.frame(quantity = q, unit = unit, year = as.character(yrs[j]), deterministic = det_y[j], t(st(M[, j])))
  rows[[length(rows) + 1]] <<- data.frame(quantity = q, unit = unit, year = "2027-2036", deterministic = det_tot, t(st(tot)))
}
add("cart_recipients", "patients", d$n_cart_init, A$n_cart_init)
add("cart_new_ig_starters", "patients", d$ig_new_cart, A$ig_new_cart)
add("cart_extended_courses", "patients", d$n_cart_extended, A$n_cart_extended)
add("grams_cart", "grams", d$grams_cart, A$grams_cart)
add("grams_cart_extended", "grams", ext_det, EXT)
# percentage: extended-course grams over all cilta-cel grams, same year, within each draw
add("pct_grams_cart_extended", "percent", 100 * ext_det / d$grams_cart, 100 * EXT / A$grams_cart,
    det_tot = 100 * sum(ext_det) / sum(d$grams_cart), tot = 100 * rowSums(EXT) / rowSums(A$grams_cart))
out <- do.call(rbind, rows)
dir.create(file.path(here, "output"), showWarnings = FALSE)
write.csv(out, file.path(here, "output", "cart_by_year.csv"), row.names = FALSE)

# ---- does the side run reproduce the saved run of record? --------------------
if (N == 40000L && SEED == 20260828L) {
  ann <- read.csv(file.path(here, "output", "annual_by_scenario.csv")); cum <- read.csv(file.path(here, "output", "cumulative_by_scenario.csv"))
  worst <- 0
  for (pr in list(c("cart_recipients", "n_cart_init"), c("cart_new_ig_starters", "ig_new_cart"), c("cart_extended_courses", "n_cart_extended"), c("grams_cart", "grams_cart"))) {
    s <- ann[ann$scenario == "base" & ann$quantity == pr[2], ]; s <- s[order(s$year), ]
    m <- out[out$quantity == pr[1] & out$year != "2027-2036", ]
    for (col in c("deterministic", "median", "q025", "q975")) {
      same <- identical(as.numeric(m[[col]]), as.numeric(s[[col]])) || isTRUE(all.equal(as.numeric(m[[col]]), as.numeric(s[[col]]), tolerance = 1e-13))
      worst <- max(worst, max(abs(m[[col]] - s[[col]]) / pmax(abs(s[[col]]), 1e-12)))
      cat(sprintf("  %-22s %-13s annual_by_scenario.csv, 10 years: %s\n", pr[1], col, if (same) "reproduced" else "DIFFERS"))
      if (!same) quit(status = 1)
    }
  }
  s <- cum[cum$scenario == "base" & cum$quantity == "grams_cart", ]; m <- out[out$quantity == "grams_cart" & out$year == "2027-2036", ]
  d_ <- max(abs(c(m$deterministic - s$deterministic, m$median - s$median, m$q025 - s$q025, m$q975 - s$q975)))
  cat(sprintf("  cumulative grams_cart (deterministic, median, q025, q975): largest absolute difference from cumulative_by_scenario.csv %.3g g\n", d_))
  cat(sprintf("  largest relative difference in any annual cell: %.3g (the csv stores 15 significant digits)\n", worst))
  if (d_ > 1e-6) quit(status = 1)
  cat("SIDE RUN REPRODUCES THE SAVED BASE CASE\n")
}
