# 00_run.R -- entry point for the novel-therapies Ig demand pipeline.
#
#   Rscript 00_run.R [n_draws] [seed] [survey_fit] [cart_speed]
#
# survey_fit (9 Dec 2026, comment C073, decision 12(a)) is `empirical`, the
# default and the run of record (the four survey inputs sampled from the
# quantile function through the five best estimates, 01_load.R), or `sd`,
# which restores their SD-based beta and gamma fits as a sensitivity run and
# writes everything to output/sensitivity_sd_fit/ so the main outputs are not
# touched.
#
# cart_speed (10 Dec 2026, decision 15) is `shared`, the default and the run
# of record (cilta-cel uptake reads the sampled bispecific speed), or
# `fixed_historical`, the retired fixed 8.2 years, kept for the identity
# check against the run of record of 9 Dec 2026 and written to
# output/identity_cart_fixed_historical/.
#
# Load parameters -> build scenario grid -> run cascade per draw ->
# summarise -> tornado -> delta-method cross-check -> figures.
# Base R only. Outputs go to output/ beside the scripts. Tables and figures
# carry no provenance stamp (removed 1 Sep 2026); the run log records the
# parameter-file date, the patient-count source and the run settings.

args <- commandArgs(trailingOnly = TRUE)
N_DRAWS <- if (length(args) >= 1) as.integer(args[1]) else 5000L
SEED    <- if (length(args) >= 2) as.integer(args[2]) else 20260828L
SURVEY_FIT <- if (length(args) >= 3) args[3] else "empirical"

this_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
setwd(this_dir)
for (f in c("01_load.R", "02_scenarios.R", "03_cascade.R", "04_psa.R",
            "05_summarise.R", "06_tornado.R", "07_figures.R")) source(f)

CART_SPEED <- if (length(args) >= 4) args[4] else "shared"
if (!CART_SPEED %in% c("shared", "fixed_historical"))
  stop("cart_speed must be 'shared' or 'fixed_historical'")
CFG$cart_speed <- CART_SPEED
MAIN_RUN <- identical(SURVEY_FIT, "empirical") && identical(CART_SPEED, "shared")
out_dir <- if (MAIN_RUN) file.path(this_dir, "output") else
  if (identical(CART_SPEED, "shared")) file.path(this_dir, "output", "sensitivity_sd_fit") else
  file.path(this_dir, "output", "identity_cart_fixed_historical")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading inputs")
inputs <- load_model_inputs(this_dir, SURVEY_FIT)   # stops here on any PLACEHOLDER
message("  survey inputs: ", SURVEY_FIT, " fit; loading fraction ",
        inputs$base[["loading_fraction"]])
message("  ", inputs$stamp$parameters)
message("  ", inputs$stamp$patients)

# ---- runtime invariants -------------------------------------------------------
# Cheap assertions that fail the run rather than producing a quietly wrong file.
# Static equivalents, plus the document-side checks, are in checks.py; these are
# the ones that must hold on the data actually loaded.
local({
  probe <- run_cascade(inputs$base, default_settings(), inputs$patients)
  keys  <- c("grams_bisp", "grams_cart", "grams_total", "cost_bisp", "cost_cart",
             "cost_total", "share_national", "share_mm", "patients_on_ig",
             "n_bisp_init", "n_cart_init", "ig_new_bisp", "ig_new_cart",
             "carry_through", "inc_bisp", "inc_cart", "n_bisp_up_init",
             "ig_new_up", "up_share_of_l4", "n_cart_extended", "plateau_bisp_l4")
  absent <- setdiff(keys, names(probe))
  if (length(absent))
    stop("cascade does not return: ", paste(absent, collapse = ", "))
  # Any annual series the cascade returns must be carried into a saved table,
  # or a claim can rest on a number no output file holds (review finding R6).
  ny <- length(CFG$report_years)
  annual <- names(probe)[vapply(probe, function(v) length(v) == ny, logical(1))]
  orphan <- setdiff(annual, c(keys, "years"))
  if (length(orphan))
    stop("cascade returns annual series that reach no output: ",
         paste(orphan, collapse = ", "),
         ". Add them to annual_keys in 04_psa.R and keys in 05_summarise.R.")
  # Belantamab displacement (C059): landmarks of the phase-in on the mid-year
  # clock, the plateau the base case reports, and the two switches that must
  # return the pre-C059 model.
  l3 <- (inputs$base[["dur_bisp_ontx_l3"]] + CFG$bridging_months) / 12
  l2 <- (inputs$base[["dur_bisp_ontx_l2"]] + CFG$bridging_months) / 12
  A  <- as.Date("2027-01-01")
  D  <- function(t_mid) belantamab_displacement(t_mid - 0.5, A, l3, l2)
  stopifnot(D(2027) == 0, D(2027 + l3 - 1e-6) == 0, abs(D(2027 + l3)) < 1e-9,
            abs(D(2027 + l3 + l2 / 2) - 0.5) < 1e-9,
            abs(D(2027 + l3 + l2) - 1) < 1e-9, D(2040) == 1,
            all(diff(D(seq(2026, 2036, by = 0.05))) >= 0))
  P0 <- inputs$base[["uptake_plateau_bisp"]]; P1 <- inputs$base[["uptake_plateau_bisp_belantamab"]]
  Dy <- belantamab_displacement(CFG$report_years, CFG$belantamab_available, l3, l2)
  if (!isTRUE(all.equal(probe$plateau_bisp_l4, P0 - (P0 - P1) * Dy)))
    stop("base case: the fourth-line plateau is not P0 - (P0 - P1) x D")
  off <- default_settings(); off$belantamab <- FALSE
  same <- inputs$base; same["uptake_plateau_bisp_belantamab"] <- P0
  r_off  <- run_cascade(inputs$base, off, inputs$patients)
  r_same <- run_cascade(same, default_settings(), inputs$patients)
  if (!identical(r_off, r_same))
    stop("belantamab switched off and P1 set to P0 do not give the same model")
  if (!all(r_off$plateau_bisp_l4 == P0) || !(sum(probe$grams_total) < sum(r_off$grams_total)))
    stop("belantamab displacement does not lower base demand below the no-belantamab model")
  # dur_bisp_total is a reference row read by no script; keep it honest.
  tot <- inputs$base[["dur_bisp_total"]]
  if (!is.na(tot) &&
      abs(tot - (inputs$base[["dur_bisp_ontx"]] + inputs$base[["dur_bisp_tail"]])) > 1e-9)
    stop("parameters.csv: dur_bisp_total is not the sum of dur_bisp_ontx and dur_bisp_tail")
})

message("Running PSA: ", N_DRAWS, " draws x ", length(SCENARIOS), " scenarios")
psa <- run_all_scenarios(inputs, N_DRAWS, SEED)

message("Summarising")
annual  <- summarise_annual(psa)
cum     <- summarise_cumulative(psa)
cumpath <- summarise_cumulative_path(psa)
check_cumulative_path(cumpath, annual, cum)
perpat  <- summarise_per_patient(psa, inputs)
fits    <- summarise_fits(inputs)
shares  <- summarise_share_sensitivity(psa, inputs)
second  <- summarise_secondary(psa, inputs)
torn    <- tornado(psa, inputs)
oneway  <- oneway_scenario_variables(psa, inputs)
delta   <- delta_check(psa, inputs)
fo      <- first_order_check(psa, inputs)

wcsv <- function(d, name) write.csv(d, file.path(out_dir, name), row.names = FALSE)
wcsv(annual, "annual_by_scenario.csv")
wcsv(cum,    "cumulative_by_scenario.csv")
wcsv(cumpath, "cumulative_path_by_scenario.csv")
# Check the path again as written, and record its checksum in the run log, so a
# later change to an interior value of the saved file cannot pass unnoticed:
# the endpoint and running-sum identities pin the deterministic and mean
# columns in every year, and the checksum pins the interior quantiles.
cumpath_file <- file.path(out_dir, "cumulative_path_by_scenario.csv")
check_cumulative_path(read.csv(cumpath_file, stringsAsFactors = FALSE), annual, cum)
wcsv(perpat, "per_patient_increment.csv")
wcsv(fits,   "distribution_fit.csv")
wcsv(summarise_draws(psa, inputs), "sampled_inputs.csv")
wcsv(shares, "share_sensitivity.csv")
wcsv(second, "secondary_outcomes.csv")
wcsv(torn,   "tornado_base.csv")
wcsv(oneway, "oneway_scenario_variables.csv")
wcsv(delta$table, "delta_method_check.csv")
wcsv(delta$contributions, "delta_method_contributions.csv")
wcsv(fo$table, "first_order_check.csv")
wcsv(fo$contributions, "first_order_contributions.csv")

message("Figures")
growth <- psa$p0[["baseline_growth"]]
# File names carry the manuscript's figure numbers. Figure 1 is the cascade
# schematic, which is drawn outside this pipeline, so the generated set starts
# at Figure 2 (changed 1 Sep 2026; the generated captions and the manuscript
# previously numbered the same four figures differently).
files <- list(
  annual    = fig_annual(annual, file.path(fig_dir, "fig2_annual_grams_base.png"), psa$p0[["price_per_gram"]]),
  # The share-of-counterfactual figure was removed from the manuscript on 21 Sep
  # 2026 (Adam): it has the shape of Figure 2 by construction, and its headline
  # shares are reported in the text from annual_by_scenario.csv and
  # share_sensitivity.csv. fig_share() is kept in 07_figures.R, uncalled.
  scenarios = fig_scenarios(cumpath, file.path(fig_dir, "fig3_scenarios_cumulative.png"), psa$p0[["price_per_gram"]]),
  # Figure 4 carries the TORNADO_MAIN_N largest swings; every row, including the
  # remainder, is printed in supplemental Table 3 from tornado_base.csv. The
  # separate supplemental tornado figure was removed on 21 Sep 2026 when the
  # supplement was cut to critical material for Blood.
  tornado   = fig_tornado(torn, file.path(fig_dir, "fig4_tornado_base.png")))
write_captions(files, cum, growth, file.path(fig_dir, "captions.md"), torn, annual)

# ---- run log -----------------------------------------------------------------
b <- cum[cum$scenario == "base", ]
bt <- b[b$quantity == "grams_total", ]
dm <- delta$table
log_lines <- c(
  "# Run log",
  "",
  sprintf("- Run: %s, %s, %d draws, seed %d", inputs$stamp$run_time, R.version.string, N_DRAWS, SEED),
  sprintf("- Model input digest: %s", model_input_digest(this_dir)),
  sprintf("- Pipeline source digest: %s", source_digest(this_dir, PIPELINE_SOURCES)),
  sprintf("- %s", inputs$stamp$parameters),
  sprintf("- %s", inputs$stamp$patients),
  sprintf("- Patient-count caveat: %s", inputs$stamp$caveat),
  sprintf("- Sampled parameters (%d): %s", length(psa$sampled), paste(psa$sampled, collapse = ", ")),
  sprintf("- Paired plateaus, not drawn (read at the quantile of %s): %s", PAIRED_PARENT, paste(PAIRED_PLATEAUS, collapse = ", ")),
  sprintf("- Survey inputs (%s): %s fit%s", paste(names(SURVEY_SD_FAMILY), collapse = ", "), SURVEY_FIT,
          if (MAIN_RUN) "" else if (identical(CART_SPEED, "shared")) "; SENSITIVITY RUN, not the run of record" else
            "; IDENTITY RUN (cilta-cel uptake at the retired fixed 8.2 years), not the run of record"),
  sprintf("- Paired plateau: %s; no cap; the run stops if the two fitted distributions cross. Draws with the with-belantamab plateau above the no-belantamab one: %d; equal: %d",
          if (identical(SURVEY_FIT, "empirical")) "both quantile functions evaluated on the parent's retained rank" else
            "read off its beta at the quantile of the sampled parent value",
          sum(psa$draws[, PAIRED_PLATEAUS[1]] > psa$draws[, PAIRED_PARENT]),
          sum(psa$draws[, PAIRED_PLATEAUS[1]] == psa$draws[, PAIRED_PARENT])),
  sprintf("- Uptake speed: %s", if (identical(CART_SPEED, "shared"))
    "bispecific antibodies and cilta-cel both read uptake_time_to_plateau_bisp, each from its own listing date" else
    "cilta-cel fixed at the retired uptake_time_to_plateau; bispecific antibodies read uptake_time_to_plateau_bisp"),
  sprintf("- Loading fraction (share of new Ig starters given a loading dose): %s", format(inputs$base[["loading_fraction"]])),
  sprintf("- Belantamab assumed available from %s; in every draw the with-belantamab plateau is at or below the no-belantamab one (largest ratio %.4f)",
          format(CFG$belantamab_available), max(psa$draws[, "uptake_plateau_bisp_belantamab"] / psa$draws[, PAIRED_PARENT])),
  sprintf("- Scenarios (%d): %s", length(SCENARIOS), paste(names(SCENARIOS), collapse = ", ")),
  sprintf("- cumulative_path_by_scenario.csv checksum: %s", file_checksum(cumpath_file)),
  "",
  "## Headline, base scenario, cumulative 2027-2036",
  "",
  sprintf("- Total: median %.2f million grams (95%% interval %.2f to %.2f), mean %.2f; deterministic %.2f",
          bt$median / 1e6, bt$q025 / 1e6, bt$q975 / 1e6, bt$mean / 1e6, bt$deterministic / 1e6),
  sprintf("- Cost: median $%.0f million (95%% interval %.0f to %.0f)",
          b[b$quantity == "cost_total", "median"] / 1e6, b[b$quantity == "cost_total", "q025"] / 1e6,
          b[b$quantity == "cost_total", "q975"] / 1e6),
  "",
  "## First-order variance check at the input means (base scenario, cumulative): primary",
  "",
  "| quantity | value at input means | MC mean | MC SD | first-order SD | MC SD / first-order SD | MC CV | first-order CV on the MC mean |",
  "|---|---|---|---|---|---|---|---|",
  sprintf("| %s | %.4g | %.4g | %.4g | %.4g | %.3f | %.3f | %.3f |", fo$table$quantity, fo$table$value_at_input_means,
          fo$table$mc_mean, fo$table$mc_sd, fo$table$first_order_sd, fo$table$ratio_sd_mc_to_first_order,
          fo$table$mc_cv, fo$table$first_order_cv_on_mc_mean),
  "",
  sprintf("Gradients are taken at the input means, with each input's exact variance and the two bispecific plateaus as one block with their shared-rank covariance (%.6f). Inputs whose mean differs from the base: %s. Raw standard deviations are compared; both CVs use the Monte Carlo mean.",
          fo$cov_paired,
          { d <- fo$inputs[abs(fo$inputs$mean - fo$inputs$base) > 1e-9, ]
            if (nrow(d)) paste(sprintf("%s %s (base %s)", d$parameter_id, format(d$mean), format(d$base)), collapse = "; ") else "none" }),
  "",
  "## Delta-method cross-check at the deterministic base values (base scenario, cumulative): local comparison",
  "",
  "| quantity | MC CV | gradient delta CV | chain sum-CV2 | MC/gradient | MC/chain |",
  "|---|---|---|---|---|---|",
  sprintf("| %s | %.3f | %.3f | %s | %.2f | %s |", dm$quantity, dm$mc_cv, dm$delta_cv_gradient,
          ifelse(is.na(dm$chain_cv_sum_of_cv2), "-", sprintf("%.3f", dm$chain_cv_sum_of_cv2)),
          dm$ratio_mc_to_gradient,
          ifelse(is.na(dm$ratio_mc_to_chain), "-", sprintf("%.2f", dm$ratio_mc_to_chain))),
  "",
  "The multiplicative-chain column is blank from November 2026: with bispecific uptake sampled, the grams are no longer a simple product of the sampled factors (the time to plateau is not a multiplier, and bispecific uptake also moves CAR-T grams through carried and extended Ig courses), so only the gradient comparison is reported.",
  "",
  "The gradient column is a first-order delta method: the numerical gradient of cumulative grams with respect to each sampled parameter at the base values, combined with each parameter's variance under independence, except that the two bispecific uptake plateaus (without and with belantamab) enter with the covariance their shared quantile implies. Both it and the Monte Carlo use the same parameter distributions and the same pairing, so this comparison verifies the propagation, not the independence assumption: a covariance omitted from the model is omitted from both sides and cannot show up in the ratio. A ratio near 1 means the Monte Carlo spread is what a first-order expansion around the base values implies. A material departure in either direction warrants investigation rather than identifying a specific cause: curvature, the eligibility cap and other truncation, and approximation error in the first-order expansion can all move it, in either direction.",
  ""
)
writeLines(log_lines, file.path(out_dir, "run_log.md"))

# Figure 1 is rendered by 08_cascade_figure.R, which is not called from here and
# reads output/annual_by_scenario.csv, just rewritten. Any main-pipeline run
# therefore leaves the committed fig1_cascade.png unattested. Say so in the
# provenance record rather than leaving a stale CURRENT one behind: the record is
# overwritten, not deleted, so the reason is legible and the file can be carried
# back to the vault by a path that writes files and cannot remove them
# (review finding R9, 2 Sep 2026).
if (MAIN_RUN) writeLines(c(
  "# Figure 1 provenance",
  "",
  "- Status: SUPERSEDED",
  sprintf("- Superseded at: %s by a main-pipeline run (%s)",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "- Figure 1 has not been re-rendered against the outputs now in output/.",
  "- Run `Rscript 08_cascade_figure.R` to render it and restore a CURRENT record.",
  ""), file.path(this_dir, FIG1_PROVENANCE))

message("Done. Outputs in ", out_dir)
if (MAIN_RUN) message("Figure 1 provenance marked SUPERSEDED - run 08_cascade_figure.R next.")
