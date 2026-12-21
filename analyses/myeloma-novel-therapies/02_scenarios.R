# 02_scenarios.R -- build assumptions that are structure rather than
# parameters, and the scenario grid.
#
# Policy states are SCENARIOS, not distributions (_notes.md -> Uncertainty,
# qualification 1). Each scenario is a separate run; the Monte Carlo samples
# inside each. Parameters with scenario_switch = yes are held at their base
# value within a run and moved only by the scenario definition.

# ---- structural constants (build assumptions; not in parameters.csv) -------
# Every value here is a modelling choice made at build time and is listed in
# the README under "Build assumptions". Change them here, nowhere else.
CFG <- list(
  report_years   = 2027:2036,   # the paper's horizon
  init_years     = 2026:2036,   # initiation years simulated (2026 = spill-over)
  listing_bisp   = as.Date("2026-04-01"),  # elranatamab PBS listing
  listing_cart   = as.Date("2026-05-05"),  # cilta-cel funded
  # Uptake S-curve: logistic in years since listing, reaching 95% of the
  # plateau at the time to plateau. From 10 Dec 2026 (decision 15) both
  # therapies read ONE speed, uptake_time_to_plateau_bisp (co-author survey,
  # median 2 y, sampled), each counted from its own listing date. The
  # clinicians were asked about bispecific antibodies only; applying their
  # answers to cilta-cel is the authors' assumption. The cilta-cel plateau is
  # still read as the capacity cap.
  uptake_frac_at_plateau = 0.95,
  # cart_speed: "shared" is the model. "fixed_historical" restores the
  # behaviour up to the run of record of 9 Dec 2026 (cilta-cel at the retired
  # uptake_time_to_plateau row, 8.2 years, whatever the sampled bispecific
  # speed) and exists only for the identity check; 00_run.R sets it from its
  # fourth argument and never writes such a run to output/.
  cart_speed = "shared",
  # Prevalent stock at listing (PBAC Guidelines 4.2.1, prevalent population):
  # patients already on the line's treatment spell on 1 January of the listing
  # year, read directly as the `prevalent` measure of patients_myeloma_model.csv
  # (extracted by upstream/extract_patient_counts.do from the myeloma model's output;
  # spell end filled by date of death, so a patient on treatment at 1 Jan who
  # dies later that year still counts). Patients in the treatment-free interval
  # after a line are excluded, because they re-enter through `starting` at the
  # next line. Offered over three years with these weights, then exhausted.
  prevalent_weights = c(`2026` = 0.5, `2027` = 0.3, `2028` = 0.2),
  # Carry-through bispecific -> CAR-T (endogenous, _notes.md -> Patient
  # numbers): a patient moves from bispecific stop to CAR-T infusion after
  # this many months of bridging; still on Ig if the post-stop tail exceeds it.
  bridging_months = 2,
  # Ig starts this many months after the therapy starts. Source: Portuguese
  # 2026, median IVIg initiation 0.97 months after elranatamab starts; Liu,
  # hypogammaglobulinaemia by day 60-90 after CAR-T infusion. REALiTEC's
  # median start of 78.0 days is the reactive-era comparator; the held
  # REALiTEC-2 abstract reports no start day, so the day-22 figure previously
  # quoted here has been removed (review finding R6, 31 Aug 2026).
  ig_lag_months  = c(bisp = 1, cart = 2),
  # Constants for the branches in 03_cascade.R that are kept live but have no
  # scenario definition, so the quantities stay reproducible if a referee asks.
  # long_tail_months and bisp_long_tail_months were removed with their scenarios
  # on 12 Sep 2026 and RESTORED on 14 Sep: removing them did not disable those
  # branches, it made them silently wrong. `CFG$long_tail_months / 12` is
  # numeric(0) when the entry is absent, which propagates through
  # spread_person_years() to one full person-year in every year to the horizon,
  # i.e. an Ig course that never ends. The branches carry stopifnot() guards so
  # a future removal fails loudly rather than quietly (audit 2026-09-14).
  #
  # Ig capped at one 12-month authorisation, the case where the NBA cessation
  # review binds. Its scenario (fixed_course_12mo) was cut on 12 Sep 2026.
  cessation_cap_months = 12,
  long_tail_months = 60,        # CAR-T durable responders stay on Ig this long
  bisp_long_tail_months = 30,   # bispecific courses running on after cessation
  # Bispecifics listed at THIRD line (scenario): the two assumed PBS listing
  # dates the paper carries. PBAC rejected elranatamab at 3L in July 2024 on
  # place in therapy, MajesTEC-3 (Dec 2025) is the evidence a resubmission
  # would carry, and a 2026-27 submission lands mid-2028 at the earliest; the
  # `_late` date is the case where it slips a submission and committee cycle.
  # A second-line date was carried until 14 Sep 2026 and was cut, on the view
  # that a bispecific would reach third line before second. It was REINSTATED
  # on 15 Oct 2026 at a co-author's request (comment C007; implemented Nov
  # 2026) as a separate stress test: a direct second-line listing from the same
  # date as the third-line one, with fourth-line access continuing. It is not
  # a sequential rollout and is not combined with the third-line scenarios.
  listing_bisp_l3      = as.Date("2028-07-01"),
  listing_bisp_l3_late = as.Date("2030-07-01"),
  listing_bisp_l2      = as.Date("2028-07-01"),
  # Second line at the later date (Adam, 23 Nov 2026): completes the line by
  # date set, so that both earlier-line listings are shown at both dates.
  listing_bisp_l2_late = as.Date("2030-07-01"),
  # Belantamab mafodotin (comment C059, Nov 2026). PBAC recommended it in July
  # 2026 after at least one prior therapy; the base case ASSUMES PBS
  # availability from this date, with use at second or third line and the
  # prior-BCMA exclusion on bispecifics retained. The date is an assumption,
  # not a listing date. It was 1 January 2027 until 19 Nov 2026, when Adam
  # moved it to 1 July 2027 (comment C063): the PBS Medicine Status page,
  # current at 1 November 2026, showed agreement to listing arrangements still
  # in progress and the Government processes not started.
  belantamab_available = as.Date("2027-07-01"),
  # Counterfactual: the baseline_grams_* rows are FY2023-24 (NBA report
  # 2023-24), treated as calendar 2024. Change with the parameter rows.
  # Rebased from FY2024-25 on 11 Sep 2026: the haematologist co-authors
  # attribute the 21.7% jump in MM Ig issue that year to bispecific trial
  # activity, so FY2024-25 is contaminated as a pre-therapy baseline.
  baseline_year  = 2024
)

# ---- scenario grid -----------------------------------------------------------
# Each scenario is a function that edits (p = parameter vector, s = settings)
# and returns them. `settings` carries switches the cascade reads.
# `loading` is TRUE in the base from 11 Sep 2026. Until 9 Dec 2026 every new Ig
# starter received one loading dose, on the haematologist co-authors' report
# that it is given routinely. From 9 Dec 2026 (Adam; comment C081) the share of
# new starters given one is the parameter `loading_fraction`, fixed at the
# BloodSTAR figure and not sampled, in every scenario; a value of 1 is the
# earlier model. `no_loading` priced the assumption until it was cut on 12 Sep
# 2026. The loading share of all administrations is computed at each run and
# written to output/secondary_outcomes.csv (the infusions_cum note). The
# supplementary dose the Criteria also permit stays unmodelled.
# `l5_multiplier` is retained at its inert default: the scenarios that set it
# (l5_uplift_10/20) were cut on 8 Sep 2026 as an exact rescaling, and the branch
# is kept so the quantity stays reproducible if a referee asks.
default_settings <- function() {
  list(cessation_cap = FALSE, long_tail = FALSE, bisp_long_tail = FALSE,
       l5_multiplier = 1,
       treat_all = FALSE, upline = NA_character_, up_listing = NA,
       loading = TRUE, overlap = "aligned",
       # Belantamab displacement of fourth-line bispecific uptake is in the base
       # from Nov 2026 (C059); see plateau_l4() in 03_cascade.R.
       belantamab = TRUE)
}

SCENARIOS <- list(
  base = list(
    label = "Base case",
    apply = function(p, s) list(p = p, s = s)),
  bisp_l3 = list(
    label = "Bispecifics at line 3 from 2028",
    apply = function(p, s) { s$upline <- "L3"; s$up_listing <- CFG$listing_bisp_l3; list(p = p, s = s) }),
  bisp_l3_late = list(
    label = "Bispecifics at line 3 from 2030",
    apply = function(p, s) { s$upline <- "L3"; s$up_listing <- CFG$listing_bisp_l3_late; list(p = p, s = s) }),
  bisp_l2 = list(
    label = "Bispecifics at line 2 from 2028",
    apply = function(p, s) { s$upline <- "L2"; s$up_listing <- CFG$listing_bisp_l2; list(p = p, s = s) }),
  bisp_l2_late = list(
    label = "Bispecifics at line 2 from 2030",
    apply = function(p, s) { s$upline <- "L2"; s$up_listing <- CFG$listing_bisp_l2_late; list(p = p, s = s) }),
  elig_universal = list(
    label = "Universal prophylaxis (all not already on Ig)",
    apply = function(p, s) {
      p["elig_bisp"] <- p["elig_universal"]; p["elig_cart"] <- p["elig_universal"]
      s$treat_all <- TRUE
      list(p = p, s = s) }),
  # uptake_historical (bispecific uptake at Dunn's 8.2 years) was removed on
  # 10 Dec 2026 (decision 16).
  # Belantamab (C059, Nov 2026). The base case carries the phased fall of the
  # fourth-line plateau from P0 to P1, and every other scenario inherits it.
  # no_belantamab switches the displacement off, which is the base case as it
  # stood before C059. Adam, 18 Nov 2026: no immediate-displacement scenario
  # and no sensitivity runs on the specification of the displacement.
  no_belantamab = list(
    label = "Without belantamab displacement",
    apply = function(p, s) { s$belantamab <- FALSE; list(p = p, s = s) }),
  overlap_subtractive = list(
    label = "Prior Ig users inside the reported any-use rate (subtractive)",
    apply = function(p, s) { s$overlap <- "subtractive"; list(p = p, s = s) }),
  overlap_independent = list(
    label = "Ig receipt independent of Criteria eligibility",
    apply = function(p, s) { s$overlap <- "independent"; list(p = p, s = s) })
)

# Scenarios drawn in the manuscript's scenario figure (Figure 3): the base case
# and the two decisions still to be made, the line and date of an earlier
# bispecific listing and who receives prophylaxis (Adam, 23 Nov 2026).
#
# Two further kinds of scenario are run and reported in full but not drawn:
# - no_belantamab prices a decision already taken. It is the top row of
#   Figure 2 and a row of Table 2.
# - the two overlap constructions price a construction of the treatment-rate
#   layer rather than a state of the world. Reported in the supplement; the
#   main text points at them in one sentence because they remain the largest
#   downside structural uncertainty.
MAIN_SCENARIOS <- c("base", "bisp_l3", "bisp_l3_late", "bisp_l2", "bisp_l2_late",
                    "elig_universal")

# The parameter vector handed to the cascade: the base values.
build_parameter_vector <- function(inputs) inputs$base

# The plateau paired with the no-belantamab bispecific plateau (C059, Nov 2026).
# It is NOT drawn, and no random number is added for it, so every pre-C059
# draw is unchanged and the two are perfectly rank dependent (an assumption).
#
# Empirical fit (9 Dec 2026, decision 12(a)): BOTH plateau quantile functions
# are evaluated directly on the parent's retained rank (the `ranks` attribute
# draw_parameters() sets). The rank is never recovered from the sampled parent
# value: the parent is flat at 0.70 for ranks 0.50 to 0.75, where the paired
# plateau runs from 0.40 to 0.60, and a recovered rank would collapse that
# interval to one point.
#
# SD fit (the sensitivity run, and the model as it stood on 23 Nov 2026): the
# paired value is read off its fitted beta at the quantile the drawn parent
# occupies in its own beta, as it always was. A beta has no flat segment, so
# the recovery is exact there.
#
# Ordering: there is no cap in either branch. paired_plateau_shapes() stops
# the run if the paired distribution exceeds the parent at any common rank,
# and add_paired_plateaus() stops if it does in any draw.
PAIRED_PLATEAUS <- c("uptake_plateau_bisp_belantamab")
PAIRED_PARENT   <- "uptake_plateau_bisp"

paired_plateau_shapes <- function(inputs) {
  d0 <- inputs$dists[[PAIRED_PARENT]]
  stopifnot(!is.null(d0), d0$family %in% c("beta", "empirical"))
  u <- seq(1e-5, 1 - 1e-5, length.out = 100001)
  q0 <- d0$qf(u)
  out <- lapply(PAIRED_PLATEAUS, function(id) {
    d1 <- inputs$dists[[id]]
    if (is.null(d1) || d1$family != d0$family)
      stop("paired plateau ", id, " has no fitted distribution of the same family as ",
           PAIRED_PARENT, call. = FALSE)
    q1 <- d1$qf(u)
    # For the empirical fit the two functions are linear between the same
    # ranks, so they are ordered everywhere if and only if they are ordered at
    # every node; the grid is checked as well.
    crossing <- any(q1 > q0 + 1e-12) ||
      (d0$family == "empirical" && any(d1$nodes > d0$nodes + 1e-12))
    if (crossing)
      stop("paired plateau ", id, " exceeds ", PAIRED_PARENT,
           " at some common quantile; the fitted distributions are not ordered", call. = FALSE)
    # Covariance under the shared quantile: exact for the empirical fit, by
    # quadrature on the grid for the betas (as it always was).
    cov <- if (d0$family == "empirical") empirical_covariance(d0$nodes, d1$nodes) else
      mean(q0 * q1) - mean(q0) * mean(q1)
    list(d = d1, cov = cov,
         var0_grid = mean(q0^2) - mean(q0)^2, var1_grid = mean(q1^2) - mean(q1)^2)
  })
  names(out) <- PAIRED_PLATEAUS
  list(parent = d0, paired = out)
}

# SD fit only: the paired value from the sampled parent value.
paired_plateau_value <- function(x0, shapes, id) {
  d0 <- shapes$parent; d1 <- shapes$paired[[id]]$d
  stopifnot(d0$family == "beta")
  d1$qf(d0$p(x0))
}

# The pair at a common rank u, evaluated directly. One definition, used by the
# simulation (empirical fit) and by the tornado's shared bar (both fits).
paired_plateau_quantiles <- function(u, inputs) {
  list(parent = inputs$dists[[PAIRED_PARENT]]$qf(u),
       paired = inputs$dists[[PAIRED_PLATEAUS[1]]]$qf(u))
}

# Parameters the cascade actually uses and that are sampled in the PSA:
# distribution beta, gamma or empirical, not a scenario switch, evidence
# estimated or elicited. Everything else in parameters.csv is context, a switch, or a
# derived quantity.
CASCADE_PARAMS <- c(
  "uptake_plateau_bisp", "uptake_time_to_plateau_bisp",
  "fitness_bisp", "fitness_cart_ecog", "fitness_cart_renal_mrdr",
  "fitness_cart_hepatic", "elig_bisp", "elig_cart", "tx_rate_bisp",
  "tx_rate_cart", "prevalent_ig_rate", "dose_gkg", "ddw_mean",
  "dur_bisp_ontx", "dur_bisp_tail", "dur_cart_total", "cart_extension_realised",
  "price_per_gram")

sampled_parameters <- function(inputs) {
  pars <- inputs$pars
  ok <- pars$parameter_id %in% CASCADE_PARAMS &
        pars$distribution %in% c("beta", "gamma", "empirical") &
        pars$scenario_switch != "yes" &
        !(pars$parameter_id %in% PAIRED_PLATEAUS) &
        !vapply(inputs$dists[pars$parameter_id], is.null, logical(1))
  pars$parameter_id[ok]
}

# Tornado configuration (12 Sep 2026; revised Nov 2026). The tornado carries
# every sampled parameter. From Nov 2026 that includes the bispecific uptake
# plateau and speed, which are sampled from the co-author survey and are no
# longer scenario variables; their bars run between the survey's extremes. The
# CAR-T plateau and speed and counterfactual growth remain scenario variables
# and stay out. Two sampled
# parameters are dropped for having no swing at all: price is applied after
# grams, so it cannot move a grams outcome, and the elig_cart cap never binds
# within its range.
TORNADO_DROP <- c("elig_cart", "price_per_gram")
# The manuscript's Figure 5 carries the first this-many bars in swing order;
# the remainder go to the supplement.
TORNADO_MAIN_N <- 10
