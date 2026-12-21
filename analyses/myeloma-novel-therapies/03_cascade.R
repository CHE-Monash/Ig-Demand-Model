# 03_cascade.R -- the demand cascade, deterministic given its parameters.
#
# _notes.md -> Model structure: six layers, multiplicative, on aggregate
# counts. This is arithmetic on a parameter vector, not a simulation of
# people, which is why the PSA in 04 is purely second order.
#
#   patients reaching L4 / L5 (+ prevalent stock at listing)
#     x fitness (funded criteria)            x uptake S-curve
#     x treatment rate (bispecific: any Ig receipt among initiators, from which
#       the incident start fraction is derived; CAR-T: incident starts as reported),
#       capped by eligibility (IgG < 4 g/L, the Criteria gate)
#     x grams per patient-year x duration    -> grams, cost, share

# Uptake share of eligible starters in year y (mid-year), given plateau and
# time to plateau. Logistic reaching CFG$uptake_frac_at_plateau at T.
uptake_share <- function(years, plateau, t_plateau, listing) {
  tau <- (years + 0.5) - (as.numeric(format(listing, "%Y")) +
          (as.numeric(format(listing, "%j")) - 1) / 365.25)
  k <- 2 * log(CFG$uptake_frac_at_plateau / (1 - CFG$uptake_frac_at_plateau)) / t_plateau
  f <- 1 / (1 + exp(-k * (tau - t_plateau / 2)))
  f[tau < 0] <- 0
  plateau * f
}

# Fraction of year y during which the therapy was available
availability <- function(years, listing) {
  ly <- as.numeric(format(listing, "%Y"))
  doy <- as.numeric(format(listing, "%j"))
  a <- ifelse(years > ly, 1, ifelse(years < ly, 0, 1 - (doy - 1) / 365.25))
  a
}

# Person-years of Ig falling in calendar year (y0 + k), k = 0, 1, 2, ..., for
# one patient starting therapy uniformly within the available window of y0,
# with Ig beginning `lag` years later and lasting `dur` years.
# Monthly grid integration; exact enough and easy to read.
spread_person_years <- function(dur, lag, avail, kmax) {
  s0 <- 1 - avail                      # window of possible start times in y0
  starts <- seq(s0 + 1 / 24, 1 - 1 / 24, by = 1 / 12)
  starts <- starts[starts >= s0 & starts <= 1]
  if (!length(starts)) starts <- (s0 + 1) / 2
  out <- numeric(kmax + 1)
  for (s in starts) {
    a <- s + lag; b <- a + dur
    for (k in 0:kmax) {
      out[k + 1] <- out[k + 1] + max(0, min(b, k + 1) - max(a, k))
    }
  }
  out / length(starts)
}

# Calendar-year distribution of a ONE-TIME event for one patient starting therapy
# uniformly within the available window of y0, with the event occurring `lag` years
# after that start. Zero duration, so each patient's unit lands whole in a single
# year; element k is the share falling in year (y0 + k). Deliberately shares the
# monthly start grid and availability window with spread_person_years, so a loading
# dose and the maintenance course it accompanies use one convention.
#
# Review finding R6, 1 Sep 2026: loads were previously booked in the therapy-start
# year, ignoring the one- or two-month lag to the start of Ig. That mis-stated both
# horizon edges, and the edges do not cancel because initiator counts grow across
# the horizon.
spread_one_time <- function(lag, avail, kmax) {
  s0 <- 1 - avail
  starts <- seq(s0 + 1 / 24, 1 - 1 / 24, by = 1 / 12)
  starts <- starts[starts >= s0 & starts <= 1]
  if (!length(starts)) starts <- (s0 + 1) / 2
  out <- numeric(kmax + 1)
  for (st in starts) {
    k <- floor(st + lag)
    if (k >= 0 && k <= kmax) out[k + 1] <- out[k + 1] + 1
  }
  out / length(starts)
}

# The bispecific Ig course, in months. Defined once because it was previously
# written out in two places and they disagreed: the cascade subtracted the Ig
# start lag and the chain-rule check did not, which put the reported chain CV
# 4% out (review finding R4, 31 Aug 2026). Any consumer of this quantity must
# call this function rather than recompute the expression.
ig_course_bisp <- function(p) {
  unname(p["dur_bisp_ontx"] + p["dur_bisp_tail"] - CFG$ig_lag_months[["bisp"]])
}

# Fraction of the eventual belantamab reduction in fourth-line bispecific
# uptake that is in effect in year y (mid-year clock, as uptake_share()).
# Zero until `l3_years` after availability, linear over the next `l2_years`,
# then one. Top-level so 00_run.R can test its landmarks directly.
belantamab_displacement <- function(years, available, l3_years, l2_years) {
  A <- as.numeric(format(available, "%Y")) +
       (as.numeric(format(available, "%j")) - 1) / 365.25
  pmin(1, pmax(0, ((years + 0.5) - A - l3_years) / l2_years))
}

run_cascade <- function(p, s, pats) {
  yrs  <- CFG$init_years
  rep  <- CFG$report_years
  ny   <- length(yrs)
  yidx <- match(yrs, pats$years)

  # --- layer 1: patients reaching the line, incident flow + prevalent stock
  starts_l4 <- pats$starting["L4", yidx]
  starts_l5 <- pats$starting["L5", yidx] * s$l5_multiplier
  stock <- function(line, listing_year = 2026) {
    ly <- as.character(listing_year)
    S <- pats$prevalent[line, ly]
    w <- numeric(ny); names(w) <- yrs
    wy <- as.character(listing_year + 0:(length(CFG$prevalent_weights) - 1))
    w[wy[wy %in% names(w)]] <- unname(CFG$prevalent_weights)[wy %in% names(w)]
    S * w
  }
  stock_l4 <- stock("L4")
  stock_l5 <- stock("L5") * s$l5_multiplier

  # --- layer 2: uptake (S-curve) and availability
  av_b <- availability(yrs, CFG$listing_bisp)
  av_c <- availability(yrs, CFG$listing_cart)
  # One speed from 10 Dec 2026 (decision 15): every bispecific stream, at any
  # line, the lagged bispecific terms below AND the cilta-cel curve read the
  # co-author survey's time to plateau (uptake_time_to_plateau_bisp, sampled),
  # the cilta-cel curve counted from its own listing. No draw is added.
  # CFG$cart_speed = "fixed_historical" restores the retired fixed 8.2 years
  # for the identity check only.
  t_cart <- switch(CFG$cart_speed,
                   shared = p["uptake_time_to_plateau_bisp"],
                   fixed_historical = p["uptake_time_to_plateau"],
                   stop("CFG$cart_speed must be 'shared' or 'fixed_historical'"))
  # Line transits, defined before the first fourth-line call because the
  # belantamab displacement below is timed by them. A step is the transit from
  # entry at one line to entry at the next, taken as time on therapy at that
  # line plus bridging; LINE_STEP holds the time-on-therapy term for each line
  # that can carry a stream. It is used as the spell-length proxy for every
  # patient at that line, treated or not.
  LINE_ORDER <- c("L2", "L3", "L4", "L5")
  LINE_STEP <- c(L2 = unname(p["dur_bisp_ontx_l2"]),
                 L3 = unname(p["dur_bisp_ontx_l3"]),
                 L4 = unname(p["dur_bisp_ontx"]))
  step_years <- function(line) (LINE_STEP[[line]] + CFG$bridging_months) / 12
  # The lines whose spells are traversed going from entry at `from` to entry
  # at `to`: steps_between("L2", "L4") is c("L2", "L3"), two steps.
  steps_between <- function(from, to)
    LINE_ORDER[match(from, LINE_ORDER):(match(to, LINE_ORDER) - 1)]

  # Fourth-line bispecific plateau, by evaluation time (comment C059, Nov 2026).
  # Belantamab is assumed available from CFG$belantamab_available and used at
  # second or third line only; prior BCMA-directed therapy excludes a
  # bispecific, so fourth-line bispecific uptake falls from the no-belantamab
  # plateau P0 (survey Q1) to the with-belantamab plateau P1 (survey Q3).
  # D is the fraction of that eventual reduction in effect: zero until one
  # third-line transit after availability (the first third-line-treated
  # patients reaching fourth line), then linear, complete one second-line
  # transit later (the first second-line-treated patients arriving). It is NOT
  # the share of fourth-line entrants exposed to belantamab. The clock is the
  # mid-year convention of uptake_share(), and the lagged carry-through term
  # calls this at its lagged time. With s$belantamab FALSE, or P1 equal to P0,
  # the plateau is P0 at every time and the model is the pre-C059 one.
  plateau_l4 <- function(years) {
    P0 <- p[["uptake_plateau_bisp"]]
    if (!isTRUE(s$belantamab)) return(rep(P0, length(years)))
    D <- belantamab_displacement(years, CFG$belantamab_available,
                                 step_years("L3"), step_years("L2"))
    P0 - (P0 - p[["uptake_plateau_bisp_belantamab"]]) * D
  }
  u_b  <- uptake_share(yrs, plateau_l4(yrs), p["uptake_time_to_plateau_bisp"],
                       CFG$listing_bisp)
  u_c  <- uptake_share(yrs, p["uptake_plateau_cart"], t_cart,
                       CFG$listing_cart)

  # --- fitness (funded criteria), then initiators of each modality
  fit_b <- p["fitness_bisp"]
  fit_c <- p["fitness_cart_ecog"] * p["fitness_cart_renal_mrdr"] *
           p["fitness_cart_hepatic"]
  n_bisp <- (starts_l4 + stock_l4) * av_b * fit_b * u_b

  # --- optional: bispecifics listed at an EARLIER line (scenario).
  # s$upline names that line ("L2" or "L3") and s$up_listing its assumed PBS
  # listing date; the base fourth-line stream continues alongside it.
  #
  # The stream is drawn from the upstream line's own incident starts and
  # prevalent stock, and carries the same uptake curve, plateau, fitness
  # fraction, Ig-start fraction and prevalent netting as the fourth-line one.
  #
  # Patients who had a bispecific upstream are excluded from a bispecific at
  # EVERY line below it (prior BCMA exposure), so the exclusion is carried down
  # one line at a time: L3 reaches L4 in one step, L2 in two (L2 -> L3 -> L4).
  # The steps are LINE_STEP and step_years(), defined above.
  #
  # The three upstream evaluations (starts, share of L4 entrants, share of L5
  # entrants) all read one plateau, plateau_up. With belantamab in the model
  # that is the with-belantamab plateau P1 throughout (Adam, 18 Nov 2026): the
  # earlier-line listings start in mid-2028 or later, at the lines where
  # belantamab is by then in direct use. This EXTRAPOLATES the survey's
  # fourth-line answer to second and third line; the reviewer's pre-flight
  # preferred P0 there, and the choice is recorded as Adam's. With belantamab
  # off it is P0. The fourth-line stream beside it carries the phased plateau,
  # applied to the remainder not treated upstream (the residual-pool
  # convention): N4 = eligible x uptake4(t) x (1 - upstream(t)).
  plateau_up <- if (isTRUE(s$belantamab))
    p[["uptake_plateau_bisp_belantamab"]] else p[["uptake_plateau_bisp"]]
  n_bisp_up <- numeric(ny); up_at_l4 <- numeric(ny)
  up <- if (is.null(s$upline)) NA_character_ else s$upline
  if (!is.na(up)) {
    up_listing <- as.Date(s$up_listing)
    up_year    <- as.numeric(format(up_listing, "%Y"))
    starts_up  <- pats$starting[up, yidx]
    stock_up   <- stock(up, up_year)
    av_u <- availability(yrs, up_listing)
    u_u  <- uptake_share(yrs, plateau_up, p["uptake_time_to_plateau_bisp"], up_listing)
    n_bisp_up <- (starts_up + stock_up) * av_u * fit_b * u_u
    # Cumulative lag from the upstream line's entry to entry at L4: one step per
    # intervening line. For upline = L3 this is the single L3 step the model
    # has always used; for L2 it is the L2 step followed by the L3 step.
    lag_up_l4 <- 0
    for (ln in steps_between(up, "L4")) lag_up_l4 <- lag_up_l4 + step_years(ln)
    up_at_l4 <- fit_b * uptake_share(yrs - lag_up_l4, plateau_up,
                                     p["uptake_time_to_plateau_bisp"], up_listing) *
                availability(floor(yrs - lag_up_l4), up_listing)
    n_bisp <- n_bisp * (1 - up_at_l4)
  }
  n_cart <- (starts_l5 + stock_l5) * av_c * fit_c * u_c

  # --- layers 3-4: treatment rate capped by eligibility (audit 2026-08-29,
  # finding 1, option A). tx_rate_* are shares of ALL initiators who start
  # Ig, as the sources report them; elig_* is the Australian Criteria gate
  # (IgG < 4 g/L), which the treatment rate cannot exceed here because Ig
  # above threshold is not funded. Universal prophylaxis (s$treat_all)
  # puts every recipient not already on Ig onto it.
  start_bisp <- if (isTRUE(s$treat_all)) 1 else min(p["tx_rate_bisp"], p["elig_bisp"])
  start_cart <- if (isTRUE(s$treat_all)) 1 else min(p["tx_rate_cart"], p["elig_cart"])
  # Bispecific increment: net of the pre-novel-era prevalent Ig users, who
  # generate no new demand.
  # Three constructions of the overlap between any-Ig-use, Criteria eligibility
  # and prior use are consistent with the marginals the sources report
  # (review finding R3, 31 Aug 2026). The base is upper alignment: the cap,
  # then netting prior users out of the remainder. The alternatives are
  # subtractive (prior users are inside the reported any-use rate) and
  # independent (receipt and threshold eligibility are unrelated).
  ig_rate_bisp <- switch(
    if (is.null(s$overlap)) "aligned" else s$overlap,
    aligned     = start_bisp * (1 - p["prevalent_ig_rate"]),
    # Capped by elig_bisp like the aligned branch: funded Ig cannot be started
    # by more initiators than qualify under the Criteria. Without the cap the
    # branch exceeded elig_bisp in about 2% of draws (review finding R3,
    # 31 Aug 2026); the cap moves the branch mean by about 0.3%.
    subtractive = min(max(0, p["tx_rate_bisp"] - p["prevalent_ig_rate"]),
                      p["elig_bisp"]),
    independent = p["tx_rate_bisp"] * p["elig_bisp"] * (1 - p["prevalent_ig_rate"]))
  ig_new_bisp  <- n_bisp * ig_rate_bisp
  ig_new_up    <- n_bisp_up * ig_rate_bisp   # same rate; the upstream prevalent rate is if anything lower

  # Carry-through bispecific -> CAR-T, computed endogenously: share of L5
  # entrants who had a bispecific at L4 (lagged by time on bispecific plus
  # bridging) x share of those put on Ig x share still on Ig at infusion.
  lag_years <- (p["dur_bisp_ontx"] + CFG$bridging_months) / 12
  u_b_lag   <- uptake_share(yrs - lag_years, plateau_l4(yrs - lag_years),
                            p["uptake_time_to_plateau_bisp"], CFG$listing_bisp) *
               availability(floor(yrs - lag_years), CFG$listing_bisp)
  still_on  <- exp(-CFG$bridging_months / p["dur_bisp_tail"])
  carry     <- fit_b * u_b_lag * start_bisp * still_on
  if (!is.na(up)) {
    # Upstream-treated patients reach L5 one line later than they reach L4, so
    # their share of L5 entrants is the L4-entrant share lagged a further L4
    # step: two steps in all from L3, three from L2. Add them to the L4-era
    # carry-through on the non-upstream remainder.
    # Subtracted one step at a time, in the order the lines are traversed, so
    # the L3 case is bit-identical to the two-term expression it replaces.
    yrs_l5 <- yrs - lag_up_l4 - step_years("L4")
    up_at_l5 <- fit_b * uptake_share(yrs_l5, plateau_up,
                                     p["uptake_time_to_plateau_bisp"], up_listing) *
                availability(floor(yrs_l5), up_listing)
    # Their gap from stopping the bispecific to CAR-T infusion is the whole of
    # the spells at the intervening lines plus bridging, not bridging alone, so
    # the tail-survival factor is longer-dated than the L4-era one (audit
    # 2026-08-30, finding 27). From L3 that is the L4 spell; from L2, the L3
    # spell and the L4 spell.
    gap_up <- sum(LINE_STEP[steps_between(up, "L5")][-1]) + CFG$bridging_months
    still_on_up <- exp(-gap_up / p["dur_bisp_tail"])
    carry <- carry * (1 - up_at_l5) + up_at_l5 * start_bisp * still_on_up
  }
  carry     <- pmin(carry, 1)
  # CAR-T increment. Liu's incident rate (55/147) is new starters per
  # recipient in a cohort where 38.8% were already on Ig, above the
  # carry-through this model reaches (about 33% by 2036), so it is NOT
  # netted again by (1 - carry) (audit 2026-08-29, finding 10). The
  # carry-through is still computed and reported, and it nets the
  # universal-prophylaxis ceiling, where every recipient not already on
  # Ig starts it.
  ig_rate_cart <- if (isTRUE(s$treat_all)) {
    1 - pmax(carry, p["prevalent_ig_rate"])
  } else {
    rep(start_cart, length(yrs))
  }
  ig_new_cart  <- n_cart * ig_rate_cart

  # --- layer 5: grams per patient-year and duration
  g_py <- p["dose_gkg"] * p["ddw_mean"] * p["doses_per_year"]
  # dur_bisp_ontx runs from therapy start and dur_bisp_tail from therapy stop,
  # so their sum is a duration measured from therapy start. Ig begins
  # ig_lag_months later, so the Ig course is that much shorter; otherwise it
  # would end a month after "stop plus tail" (review finding R5, 31 Aug 2026).
  dur_b <- ig_course_bisp(p)
  dur_c <- p["dur_cart_total"]
  if (isTRUE(s$cessation_cap)) {
    dur_b <- min(dur_b, CFG$cessation_cap_months)
    dur_c <- min(dur_c, CFG$cessation_cap_months)
  }
  dur_u <- if (!is.na(up)) LINE_STEP[[up]] + p["dur_bisp_tail"] - CFG$ig_lag_months[["bisp"]] else NA
  if (isTRUE(s$cessation_cap) && !is.na(up)) dur_u <- min(dur_u, CFG$cessation_cap_months)
  kmax <- length(yrs) + 6
  py_b <- spread_person_years(dur_b / 12, CFG$ig_lag_months["bisp"] / 12, 1, kmax)
  py_c <- spread_person_years(dur_c / 12, CFG$ig_lag_months["cart"] / 12, 1, kmax)
  # First-year window: 2026 initiators start only after listing
  py_b0 <- spread_person_years(dur_b / 12, CFG$ig_lag_months["bisp"] / 12, av_b[1], kmax)
  py_c0 <- spread_person_years(dur_c / 12, CFG$ig_lag_months["cart"] / 12, av_c[1], kmax)

  # Long-tail BISPECIFIC scenario (review finding R1, 1 Sep 2026). An elicited
  # share of courses runs to CFG$bisp_long_tail_months after cessation instead of
  # dur_bisp_tail, measured from the same origin and with the Ig lag applied once,
  # exactly as the base course is. Vega 2026 shows supplementation continuing well
  # past the sampled 3-12 month range in a selected stopping cohort; the share is
  # elicited because that cohort's late risk set is not reported, and the course is
  # modelled as continuous where the observation is intermittent window use, which
  # makes this arm an UPPER reading of grams rather than a measurement.
  #
  # SCOPED DELIBERATELY to the bispecific maintenance course. dur_bisp_tail also
  # drives carry-through (still_on), its line-3 variant, the carried-user remainder
  # rem_b that sets the CAR-T extension geometry, and the delta-method chain CV;
  # none of those is touched, so the scenario isolates the post-cessation tail and
  # cannot move the CAR-T arm. The invariant that makes this a claim rather than an
  # assumption: carry_through, n_cart_extended and grams_cart are identical between
  # base and this scenario.
  if (isTRUE(s$bisp_long_tail)) {
    # A missing constant here does not error: NULL/12 is numeric(0), which reaches
    # spread_person_years() as a zero-length duration and returns a course that
    # never ends. Fail loudly instead (audit 2026-09-14).
    stopifnot(length(CFG$bisp_long_tail_months) == 1L)
    dur_b_long <- unname(p["dur_bisp_ontx"]) + CFG$bisp_long_tail_months -
                  CFG$ig_lag_months[["bisp"]]
    if (isTRUE(s$cessation_cap)) dur_b_long <- min(dur_b_long, CFG$cessation_cap_months)
    lt_b       <- unname(p["dur_bisp_long_tail"])
    py_b_long  <- spread_person_years(dur_b_long / 12, CFG$ig_lag_months["bisp"] / 12, 1, kmax)
    py_b0_long <- spread_person_years(dur_b_long / 12, CFG$ig_lag_months["bisp"] / 12,
                                      av_b[1], kmax)
  }
  if (!is.na(up)) {
    py_u  <- spread_person_years(dur_u / 12, CFG$ig_lag_months["bisp"] / 12, 1, kmax)
    ju    <- match(up_year, yrs)
    py_u0 <- spread_person_years(dur_u / 12, CFG$ig_lag_months["bisp"] / 12, av_u[ju], kmax)
  }

  # One-time loading doses, allocated at the Ig-course origin. Each branch takes
  # its own availability window and its own Ig lag, applied exactly once: the
  # third-line stream has a different listing date from the fourth-line one, so it
  # must not borrow av_b (review finding R6, 1 Sep 2026).
  ld_b  <- spread_one_time(CFG$ig_lag_months["bisp"] / 12, 1, kmax)
  ld_c  <- spread_one_time(CFG$ig_lag_months["cart"] / 12, 1, kmax)
  ld_b0 <- spread_one_time(CFG$ig_lag_months["bisp"] / 12, av_b[1], kmax)
  ld_c0 <- spread_one_time(CFG$ig_lag_months["cart"] / 12, av_c[1], kmax)
  if (!is.na(up)) {
    ld_u  <- spread_one_time(CFG$ig_lag_months["bisp"] / 12, 1, kmax)
    ld_u0 <- spread_one_time(CFG$ig_lag_months["bisp"] / 12, av_u[ju], kmax)
  }

  # R6 (31 Aug 2026): a patient carried onto CAR-T while still on Ig from a
  # fourth-line bispecific does not start a new course, so they are outside
  # ig_new_cart, but their existing course is extended. At infusion the
  # bispecific-era course has dur_bisp_tail minus bridging months left to run;
  # CAR-T carries Ig to ig_lag + dur_cart_total after infusion. The difference
  # is demand this model would otherwise miss. The geometry uses only existing
  # parameters; how much of it is realised is elicited and deliberately wide.
  rem_b  <- max(0, p["dur_bisp_tail"] - CFG$bridging_months)
  ext_m  <- max(0, (CFG$ig_lag_months[["cart"]] + dur_c) - rem_b)
  py_ext <- spread_person_years(ext_m / 12, rem_b / 12, 1, kmax)
  n_ext  <- n_cart * carry * p["cart_extension_realised"]

  # Long-tail scenario (review finding R5, 1 Sep 2026). The durable responders who
  # never recover immunoglobulin production are a share of CAR T-cell RECIPIENTS,
  # which is the level the CARTITUDE-1 anchor is measured at, not a share of new Ig
  # starters. They are all Ig-treated by construction, because a patient who never
  # recovers is permanently below the Criteria threshold; the scenario therefore
  # asserts that this group sits inside the treated population rather than being a
  # random slice of it. Distribute them proportionally across the two Ig arms, new
  # post-infusion starters and carried users whose bispecific-era course is extended,
  # and cap at 1 so the share can never exceed the treated pool.
  # Previously the blend applied lt to the new-starter curve alone, which made the
  # scenario 5% of ig_new_cart (about 1.9% of recipients) and left carried users out.
  if (isTRUE(s$long_tail)) {
    stopifnot(length(CFG$long_tail_months) == 1L)   # see the note on bisp_long_tail
    lt      <- p["dur_cart_long_tail"]
    treated <- ig_new_cart + n_ext
    lt_arm  <- pmin(1, lt * n_cart / pmax(treated, 1e-9))
    py_c_long   <- spread_person_years(CFG$long_tail_months / 12,
                                       CFG$ig_lag_months["cart"] / 12, 1, kmax)
    # A carried patient's long tail runs to the same 60-month endpoint measured from
    # the CAR-T Ig origin, so the extension is that endpoint less the bispecific-era
    # remainder already counted.
    ext_m_long  <- max(0, (CFG$ig_lag_months[["cart"]] + CFG$long_tail_months) - rem_b)
    py_ext_long <- spread_person_years(ext_m_long / 12, rem_b / 12, 1, kmax)
  }

  # --- layer 6: person-years and grams by calendar year
  all_years <- min(yrs):(max(yrs) + kmax)
  py_year_b <- py_year_c <- setNames(numeric(length(all_years)), all_years)
  load_year_b <- load_year_c <- setNames(numeric(length(all_years)), all_years)
  for (i in seq_along(yrs)) {
    wb <- if (i == 1) py_b0 else py_b
    if (isTRUE(s$bisp_long_tail)) {
      wb_long <- if (i == 1) py_b0_long else py_b_long
      wb <- (1 - lt_b) * wb + lt_b * wb_long
    }
    wc <- if (i == 1) py_c0 else py_c
    idx <- match(yrs[i] + 0:kmax, all_years)
    py_year_b[idx] <- py_year_b[idx] + ig_new_bisp[i] * wb
    if (!is.na(up) && ig_new_up[i] > 0) {
      wu <- if (i == ju) py_u0 else py_u
      py_year_b[idx] <- py_year_b[idx] + ig_new_up[i] * wu
    }
    wc_i <- if (isTRUE(s$long_tail)) (1 - lt_arm[i]) * wc + lt_arm[i] * py_c_long else wc
    py_year_c[idx] <- py_year_c[idx] + ig_new_cart[i] * wc_i
    pe_i <- if (isTRUE(s$long_tail)) (1 - lt_arm[i]) * py_ext + lt_arm[i] * py_ext_long else py_ext
    py_year_c[idx] <- py_year_c[idx] + n_ext[i] * pe_i
    if (isTRUE(s$loading)) {
      # NBA Criteria v3.5 permit one loading dose of 0.4 g/kg in the first
      # month of Ig therapy, in addition to maintenance, when IgG is below
      # 4 g/L, which is this model's eligibility gate. `loading` is TRUE in
      # the base from 11 Sep 2026 (review finding R5, 31 Aug 2026; corrected
      # 14 Sep 2026). This block books one load per new Ig starter; the share
      # of starters who actually receive one, `loading_fraction`, is applied
      # once, where the loads are turned into grams below (9 Dec 2026, C081).
      #
      # The load is a one-time event at the START OF IG, not in the year the
      # therapy began, so it uses the same start window and lag as the course
      # it accompanies and spills across the year boundary with it (review
      # finding R6, 1 Sep 2026).
      lb <- if (i == 1) ld_b0 else ld_b
      load_year_b[idx] <- load_year_b[idx] + ig_new_bisp[i] * lb
      if (!is.na(up) && ig_new_up[i] > 0) {
        luw <- if (i == ju) ld_u0 else ld_u
        load_year_b[idx] <- load_year_b[idx] + ig_new_up[i] * luw
      }
      lc <- if (i == 1) ld_c0 else ld_c
      load_year_c[idx] <- load_year_c[idx] + ig_new_cart[i] * lc
    }
  }
  ri <- match(rep, all_years)
  # The load is dosed at dose_gkg, so it scales with the maintenance dose if
  # dose_gkg is moved; the Criteria fix the loading dose at 0.4 g/kg, under
  # which the 0.5/0.6 g/kg factors would be slightly below 1.25/1.50 (by the
  # loading share of grams, which output/secondary_outcomes.csv reports). No
  # scenario runs another dose (review finding R5, 16 Sep 2026).
  #
  # loading_fraction (9 Dec 2026, comment C081): the share of new Ig starters
  # given a loading dose, a fixed row of parameters.csv, not sampled. It
  # multiplies the loads, and so loading grams and loading infusions, in every
  # stream and every scenario. At 1 it is the model as it stood before, one
  # load per starter, bit for bit.
  load_frac <- unname(p["loading_fraction"])
  if (!is.finite(load_frac) || load_frac < 0 || load_frac > 1)
    stop("loading_fraction must be a proportion between 0 and 1")
  load_g  <- p["dose_gkg"] * p["ddw_mean"]
  grams_b <- py_year_b[ri] * g_py + load_year_b[ri] * load_frac * load_g
  grams_c <- py_year_c[ri] * g_py + load_year_c[ri] * load_frac * load_g
  grams_t <- grams_b + grams_c

  # --- counterfactuals: NBA fixed-growth trajectory
  growth <- (1 + p["baseline_growth"])^(rep - CFG$baseline_year)
  cf_national <- p["baseline_grams_total"] * growth
  cf_mm       <- p["baseline_grams_mm"] * growth

  ii <- match(rep, yrs)
  list(
    years          = rep,
    grams_bisp     = unname(grams_b),
    grams_cart     = unname(grams_c),
    grams_total    = unname(grams_t),
    cost_bisp      = unname(grams_b * p["price_per_gram"]),
    cost_cart      = unname(grams_c * p["price_per_gram"]),
    cost_total     = unname(grams_t * p["price_per_gram"]),
    share_national = unname(grams_t / cf_national),
    share_mm       = unname(grams_t / cf_mm),
    patients_on_ig = unname(py_year_b[ri] + py_year_c[ri]),
    n_bisp_init    = unname(n_bisp[ii]),
    n_bisp_up_init = unname(n_bisp_up[ii]),
    ig_new_up      = unname(ig_new_up[ii]),
    up_share_of_l4 = unname(up_at_l4[ii]),
    # the fourth-line bispecific plateau in force in each year (P0 falling to P1)
    plateau_bisp_l4 = unname(plateau_l4(rep)),
    n_cart_init    = unname(n_cart[ii]),
    ig_new_bisp    = unname(ig_new_bisp[ii]),
    ig_new_cart    = unname(ig_new_cart[ii]),
    carry_through  = unname(carry[ii]),
    n_cart_extended = unname(n_ext[ii]),
    # per-patient increments: new Ig starters per therapy initiator
    inc_bisp       = unname(rep(ig_rate_bisp, length(rep))),
    inc_cart       = unname(ig_rate_cart[ii]),
    grams_per_ig_patient_year = unname(g_py),
    grams_per_course_bisp = unname(g_py * dur_b / 12),
    grams_per_course_cart = unname(g_py * dur_c / 12)
  )
}

# Cumulative summary of one cascade run over the report horizon
cumulative <- function(r) {
  c(grams_bisp = sum(r$grams_bisp), grams_cart = sum(r$grams_cart),
    grams_total = sum(r$grams_total), cost_total = sum(r$cost_total))
}
