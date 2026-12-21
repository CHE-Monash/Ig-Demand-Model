# 01_load.R -- read the parameter file and the patient counts, apply the
# PLACEHOLDER guard, and build the run-log provenance description.
#
# Governing design: papers/2027 novel_therapies/_notes.md -> Analysis
# architecture, Uncertainty, Parameter files. If this code and that note
# disagree, the note wins.

read_parameters <- function(path) {
  raw <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("", "NA"))
  stopifnot(all(c("parameter_id", "base", "low", "high", "distribution",
                  "evidence", "scenario_switch", "status") %in% names(raw)))
  num <- function(x) suppressWarnings(as.numeric(x))
  raw$base_num <- num(raw$base)
  raw$low_num  <- num(raw$low)
  raw$high_num <- num(raw$high)
  # Optional explicit standard deviation (Nov 2026). Blank on every row whose
  # spread is read from low/high; set where the spread was elicited directly
  # (the between-respondent SD of the co-author survey). A value that is
  # present must be a positive number: a typo here would otherwise fall back
  # silently to the low/high rule and change the simulation without a trace.
  if ("sd" %in% names(raw)) {
    raw$sd_num <- num(raw$sd)
    bad <- !is.na(raw$sd) & (is.na(raw$sd_num) | !is.finite(raw$sd_num) | raw$sd_num <= 0)
    if (any(bad))
      stop("parameters.csv: explicit sd is not a finite positive number for: ",
           paste(raw$parameter_id[bad], collapse = ", "), call. = FALSE)
  } else {
    raw$sd_num <- NA_real_
  }
  raw$scenario_switch <- ifelse(is.na(raw$scenario_switch), "",
                                tolower(trimws(raw$scenario_switch)))
  raw$status <- ifelse(is.na(raw$status), "", raw$status)
  raw
}

# The pipeline must refuse to produce a headline number while any row is a
# PLACEHOLDER, or still marked TO SET / TO COMPUTE. Hard stop, not a warning.
guard_placeholders <- function(pars, prov) {
  bad <- grepl("PLACEHOLDER|TO SET|TO COMPUTE", pars$status, ignore.case = FALSE)
  if (any(bad)) {
    stop(sprintf(
      "REFUSING TO RUN: %d parameter row(s) not settled: %s",
      sum(bad), paste(pars$parameter_id[bad], collapse = ", ")), call. = FALSE)
  }
  if (toupper(prov[["placeholder"]]) == "TRUE") {
    stop("REFUSING TO RUN: patient counts are flagged placeholder = TRUE",
         call. = FALSE)
  }
  for (k in c("model_version", "run_date")) {
    if (is.na(prov[[k]]) || !nzchar(prov[[k]]))
      stop(sprintf("REFUSING TO RUN: patient provenance lacks '%s'", k),
           call. = FALSE)
  }
  invisible(TRUE)
}

read_provenance <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE, na.strings = "")
  setNames(as.list(x$value), x$key)
}

# Patient counts: wide CSV (measure, line, 2026..2036) -> list of matrices
read_patients <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  yrs <- as.integer(grep("^[0-9]{4}$", names(x), value = TRUE))
  get <- function(measure) {
    m <- as.matrix(x[x$measure == measure, as.character(yrs)])
    rownames(m) <- x$line[x$measure == measure]
    colnames(m) <- yrs
    m
  }
  list(years = yrs, starting = get("starting"), prevalent = get("prevalent"))
}

# Provenance description for the run log and console. File hashes were removed
# on 1 Sep 2026: they made every output stale after a note or label was edited,
# and the outputs no longer carry a stamp of any kind.
make_stamp <- function(par_path, pat_path, prov) {
  par_date <- format(file.info(par_path)$mtime, "%Y-%m-%d")
  list(
    parameters = sprintf("parameters.csv dated %s", par_date),
    patients   = sprintf("patient counts: %s v%s, %s, model run %s",
                         prov$source, prov$model_version, prov$analysis,
                         prov$run_date),
    caveat     = prov$caveat,
    run_time   = format(Sys.time(), "%Y-%m-%d %H:%M %Z")
  )
}

# Digest of the values the model reads, and nothing else: the numeric and
# switch columns of parameters.csv plus the patient counts. Labels, status notes
# and notes_anchor are excluded, so editing a note does not invalidate a run,
# which is what made the old md5-of-the-whole-file stamp unusable. Recomputed by
# checks.py and compared with the value in run_log.md, so a parameter value that
# changes without a re-run is caught (1 Sep 2026).
# Fields of patients_provenance.csv that bear on the run: every one the loader
# guards on or the run log records. extracted_by is provenance-of-provenance,
# consumed by nothing, and is excluded so editing it cannot invalidate a run
# (review finding R9, 2 Sep 2026).
PROVENANCE_FIELDS <- c("source", "model_version", "analysis", "run_date",
                       "placeholder", "caveat")

model_input_digest <- function(dir) {
  pars <- read.csv(file.path(dir, "parameters.csv"), stringsAsFactors = FALSE,
                   colClasses = "character")
  keep <- c("parameter_id", "base", "low", "high", "distribution", "scenario_switch")
  # The explicit-SD column is part of what the model reads, so it is part of
  # the digest. It is appended only when the file has it, so a file with the
  # pre-November header keeps the digest it always had.
  if ("sd" %in% names(pars)) keep <- c(keep, "sd")
  vals <- paste(apply(pars[order(pars$parameter_id), keep], 1, paste, collapse = "|"),
                collapse = ";")
  pats <- paste(readLines(file.path(dir, "patients_myeloma_model.csv")), collapse = ";")
  prov <- read.csv(file.path(dir, "patients_provenance.csv"), stringsAsFactors = FALSE,
                   colClasses = "character")
  pv <- setNames(prov$value, prov$key)
  prv <- paste(vapply(PROVENANCE_FIELDS,
                      function(k) paste0(k, "=", if (is.na(pv[[k]])) "" else pv[[k]]),
                      character(1)), collapse = ";")
  substr(digest_string(paste0(vals, "||", pats, "||", prv)), 1, 12)
}

# --- source and file provenance (review finding R9, 2 Sep 2026) ----------------
# The input digest above says the INPUTS have not moved. It says nothing about
# the code that turned them into outputs, so a change to 03_cascade.R once left
# the gate green against outputs built by earlier code. These two helpers close
# that hole and are the single implementation: 08_cascade_figure.R sources this
# file rather than carrying its own copy.

# Normalise R source before hashing: drop whole-line comments and trailing
# whitespace, nothing else. Trailing comments are NOT stripped, because
# 07_figures.R and 08_cascade_figure.R carry hex colour literals such as
# "#2a78d6"; cutting at the first # would corrupt them and could make two
# different palettes hash alike. A line starting with # in R is always a comment,
# so dropping those is safe, and it means a comment-only edit does not force a
# re-run and a document refresh.
normalise_r_source <- function(path) {
  ln <- readLines(path, warn = FALSE)
  ln <- ln[!grepl("^[[:space:]]*#", ln)]
  ln <- sub("[[:space:]]+$", "", ln)
  # Drop trailing blank lines, so whether the file ends with a newline cannot
  # change the digest. Without this R and Python disagree by one empty line,
  # because readLines() drops a final newline and Python's split("\n") keeps it;
  # the parity harness caught exactly that (review finding R9, 2 Sep 2026).
  while (length(ln) && !nzchar(ln[length(ln)])) ln <- ln[-length(ln)]
  paste(ln, collapse = "\n")
}

source_digest <- function(dir, files) {
  txt <- vapply(sort(files),
                function(f) paste0(f, "\u0001", normalise_r_source(file.path(dir, f))),
                character(1))
  substr(digest_string(paste(txt, collapse = "\u0002")), 1, 12)
}

# Raw checksum of a file exactly as it sits on disk, for generated artefacts
# where every byte matters (a CSV another script reads, a rendered PNG).
file_checksum <- function(path) {
  raw <- readBin(path, "raw", n = file.info(path)$size)
  substr(digest_string(paste(as.integer(raw), collapse = ",")), 1, 12)
}

# The producer manifests. The main pipeline writes the tables, captions.md,
# Figures 2-5 and the run log; 08_cascade_figure.R renders Figure 1 alone.
# checks.py, the mapping files, the README, estimates.csv and the MRDR
# aggregates are not producers and are deliberately absent.
PIPELINE_SOURCES <- c("00_run.R", "01_load.R", "02_scenarios.R", "03_cascade.R",
                      "04_psa.R", "05_summarise.R", "06_tornado.R", "07_figures.R")
FIGURE1_SOURCES  <- c("08_cascade_figure.R")
FIG1_PROVENANCE  <- file.path("output", "figures", "fig1_provenance.md")

# Small non-cryptographic digest; base R only, no packages.
digest_string <- function(x) {
  b <- utf8ToInt(x)
  h <- 5381
  for (i in seq_along(b)) h <- (h * 33 + b[i]) %% 1e12
  sprintf("%012.0f", h)      # decimal, not hex: %x needs an integer and this exceeds it
}

stamp_line <- function(stamp) {
  paste0(stamp$parameters, "; ", stamp$patients, ".")
}

# ---- distribution fitting (Briggs TF-6: beta on proportions, gamma on
# positive quantities). low/high are read as an approximate 95% interval;
# SD = (high - low) / 3.92, then method of moments. The implied 2.5 and 97.5
# percentiles are written out so a poor fit is visible, not silent.
# Where the row carries an explicit sd (sd_num), that is the SD and low/high
# are only the range displayed and used in one-way sensitivity analysis. An
# explicit sd that no beta can carry is an error, not something to shrink.
#
# Survey inputs (9 Dec 2026, comment C073, decision 12(a)): the four
# survey-elicited rows carry distribution = empirical. Each is sampled from a
# piecewise-linear quantile function through the five sorted best estimates
# of the co-author survey at ranks 0, 1/4, 1/2, 3/4 and 1 (SURVEY_NODES), so
# its median is the median answer, which is the row's base, and no draw falls
# outside the lowest and highest best estimate. Tied answers are kept: a flat
# segment is a point mass of 25%. No jitter and no smoothing.
#
# The row's sd column is kept and still fits the family named in
# SURVEY_SD_FAMILY, the "carrier", for two purposes. (1) survey_fit = "sd"
# restores that fit as the sampled distribution, the model as it stood on 23
# Nov 2026, for the sensitivity run. (2) Under the empirical fit the carrier
# is still what is drawn, and the draw is turned into its rank in the carrier
# (its continuous CDF) and the quantile function applied to that rank. The
# random stream is therefore consumed exactly as before: every other
# parameter's draws are identical in the main run, the sensitivity run and
# the 23 Nov 2026 run of record, and a survey input sits at the same rank in
# all three. The rank is RETAINED (draw_parameters in 04_psa.R) and never
# recovered from the sampled value, which a flat segment makes impossible;
# an empirical distribution therefore has a quantile function and no CDF.
#
# A triangular fit (minimum low, mode base, maximum high) was run once, on
# 9 Dec 2026 at 14:09, and superseded the same day; its branch has been
# removed. Outputs: output_2026-12-09_triangular_superseded/.
SURVEY_FITS <- c("empirical", "sd")
SURVEY_SD_FAMILY <- c(uptake_plateau_bisp            = "beta",
                      uptake_plateau_bisp_belantamab = "beta",
                      uptake_time_to_plateau_bisp    = "gamma",
                      prevalent_ig_rate              = "beta")
SURVEY_RANKS <- c(0, 0.25, 0.5, 0.75, 1)
SURVEY_NODES <- list(
  uptake_plateau_bisp            = c(0.45, 0.525, 0.70, 0.70, 0.80),
  uptake_plateau_bisp_belantamab = c(0.35, 0.35, 0.40, 0.60, 0.80),
  uptake_time_to_plateau_bisp    = c(1, 1, 2, 2, 3),
  prevalent_ig_rate              = c(0.15, 0.15, 0.175, 0.20, 0.30))

# The piecewise-linear quantile function and its exact moments. Each linear
# segment from a to b over a rank width w contributes w(a + b)/2 to the mean
# and w(a^2 + ab + b^2)/3 to the second moment.
empirical_quantile <- function(u, nodes, ranks = SURVEY_RANKS) {
  stopifnot(all(is.finite(u)), all(u >= 0), all(u <= 1))
  approx(ranks, nodes, xout = u, ties = "ordered")$y
}
empirical_moments <- function(nodes, ranks = SURVEY_RANKS) {
  a <- head(nodes, -1); b <- tail(nodes, -1); w <- diff(ranks)
  m <- sum(w * (a + b) / 2)
  c(mean = m, var = sum(w * (a^2 + a * b + b^2) / 3) - m^2)
}
# Exact covariance of two such functions evaluated at one shared rank.
empirical_covariance <- function(n0, n1, ranks = SURVEY_RANKS) {
  a0 <- head(n0, -1); b0 <- tail(n0, -1); a1 <- head(n1, -1); b1 <- tail(n1, -1)
  w <- diff(ranks)
  sum(w * ((a0 * a1 + b0 * b1) / 3 + (a0 * b1 + a1 * b0) / 6)) -
    empirical_moments(n0, ranks)[["mean"]] * empirical_moments(n1, ranks)[["mean"]]
}
empirical_distribution <- function(nodes, carrier, ranks = SURVEY_RANKS) {
  stopifnot(length(nodes) == length(ranks), all(is.finite(nodes)), !is.unsorted(nodes))
  mo <- empirical_moments(nodes, ranks)
  d <- list(family = "empirical", nodes = nodes, ranks = ranks)
  d$qf <- function(u) empirical_quantile(u, nodes, ranks)
  d$q  <- d$qf(c(0.025, 0.975))
  # rank first, value second; draw_parameters() keeps the rank
  d$draw_rank <- function(n) carrier$p(carrier$draw(n))
  d$draw <- function(n) d$qf(d$draw_rank(n))
  # The mean is NOT the base: the base is the median answer. d$mean and d$sd
  # are the distribution's own exact moments; the deterministic run uses the base.
  d$mean <- mo[["mean"]]
  d$sd   <- sqrt(mo[["var"]])
  d
}

fit_distribution <- function(row, survey_fit = "empirical") {
  m <- row$base_num; lo <- row$low_num; hi <- row$high_num
  fam <- row$distribution
  if (is.na(m) || is.na(lo) || is.na(hi) ||
      !(fam %in% c("beta", "gamma", "empirical")) || hi <= lo) {
    return(NULL)
  }
  if (fam == "empirical") {
    id <- row$parameter_id
    if (!(id %in% names(SURVEY_SD_FAMILY)) || !(id %in% names(SURVEY_NODES)) ||
        is.null(row$sd_num) || is.na(row$sd_num))
      stop("parameters.csv: empirical row ", id, " needs an sd and entries in ",
           "SURVEY_SD_FAMILY and SURVEY_NODES (01_load.R)", call. = FALSE)
    nodes <- SURVEY_NODES[[id]]
    if (!isTRUE(all.equal(nodes[3], m)))
      stop("parameters.csv: the base of ", id, " is not the median of its survey nodes",
           call. = FALSE)
    carrier <- row; carrier$distribution <- SURVEY_SD_FAMILY[[id]]
    carrier <- fit_distribution(carrier)
    if (survey_fit == "sd") return(carrier)
    return(empirical_distribution(nodes, carrier))
  }
  explicit <- !is.null(row$sd_num) && !is.na(row$sd_num)
  s <- if (explicit) row$sd_num else (hi - lo) / (2 * qnorm(0.975))
  if (fam == "beta") {
    vmax <- m * (1 - m)
    if (explicit && s^2 >= vmax)
      stop("parameters.csv: explicit sd for ", row$parameter_id,
           " is too large for a beta distribution with that mean", call. = FALSE)
    if (s^2 >= vmax) s <- 0.9 * sqrt(vmax)   # keep the fit proper
    k <- m * (1 - m) / s^2 - 1
    d <- list(family = "beta", shape1 = m * k, shape2 = (1 - m) * k)
    d$q <- qbeta(c(0.025, 0.975), d$shape1, d$shape2)
    d$draw <- function(n) rbeta(n, d$shape1, d$shape2)
    d$p  <- function(x) pbeta(x, d$shape1, d$shape2)
    d$qf <- function(u) qbeta(u, d$shape1, d$shape2)
  } else {
    d <- list(family = "gamma", shape = (m / s)^2, rate = m / s^2)
    d$q <- qgamma(c(0.025, 0.975), d$shape, d$rate)
    d$draw <- function(n) rgamma(n, d$shape, d$rate)
    d$p  <- function(x) pgamma(x, d$shape, d$rate)
    d$qf <- function(u) qgamma(u, d$shape, d$rate)
  }
  # A fit whose shape or rate is not finite and positive draws nonsense without
  # an error (an explicit sd of 1e200 gives implied quantiles of 0 and 0), so it
  # is refused here by name (reviewer finding, Nov 2026).
  shp <- if (fam == "beta") c(d$shape1, d$shape2) else c(d$shape, d$rate)
  if (any(!is.finite(shp)) || any(shp <= 0) || any(!is.finite(d$q)))
    stop("parameters.csv: the ", fam, " fitted to ", row$parameter_id,
         " has no finite positive shape; check its base, range and sd", call. = FALSE)
  d$mean <- m; d$sd <- s
  d
}

load_model_inputs <- function(dir, survey_fit = "empirical") {
  if (!(survey_fit %in% SURVEY_FITS))
    stop("survey_fit must be one of: ", paste(SURVEY_FITS, collapse = ", "), call. = FALSE)
  par_path  <- file.path(dir, "parameters.csv")
  pat_path  <- file.path(dir, "patients_myeloma_model.csv")
  prov_path <- file.path(dir, "patients_provenance.csv")
  pars <- read_parameters(par_path)
  prov <- read_provenance(prov_path)
  guard_placeholders(pars, prov)
  pats <- read_patients(pat_path)
  base <- setNames(pars$base_num, pars$parameter_id)
  dists <- lapply(seq_len(nrow(pars)), function(i) fit_distribution(pars[i, ], survey_fit))
  names(dists) <- pars$parameter_id
  list(pars = pars, base = base, dists = dists, patients = pats, survey_fit = survey_fit,
       prov = prov, stamp = make_stamp(par_path, pat_path, prov))
}
