# 08_cascade_figure.R -- Figure 1: the demand cascade, drawn with the
# base-case values the pipeline actually produces.
#
#   Rscript 08_cascade_figure.R
#
# Reads parameters.csv, patients_myeloma_model.csv and
# output/annual_by_scenario.csv, so the numbers on the figure cannot drift
# from the model. Rewritten on 9 Dec 2026 in the main text's terms, with the
# worked example of Methods M5 and the loading dose as a proportion (C081). Base R only, palette and type conventions from 07_figures.R.
#
# Sources 01_load.R for the shared digest and checksum helpers: the provenance
# logic has ONE implementation, and this script must not carry a second copy of
# it (review finding R9, 2 Sep 2026). 01_load.R defines functions only and has
# no top-level side effects, so sourcing it is safe here.
#
# Run this AFTER 00_run.R. That script rewrites output/annual_by_scenario.csv,
# which this figure reads, and marks the provenance record SUPERSEDED; this
# script re-renders Figure 1 and writes a CURRENT record attesting the exact
# inputs, sources and rendered file it produced.

this_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
setwd(this_dir)
source("01_load.R")

PAL <- list(bisp = "#2a78d6", cart = "#eb6834", total = "#52514e",
            scen = "#9a9891", surface = "#ffffff", grid = "#e6e5e1",
            text = "#0b0b0b", text2 = "#52514e", text3 = "#8a8983")
wash <- function(hex, a = 0.10) adjustcolor(hex, alpha.f = a)

YR <- "2036"

# ---- values ------------------------------------------------------------------
par_tab <- read.csv("parameters.csv", stringsAsFactors = FALSE)
pv <- function(id) as.numeric(par_tab$base[par_tab$parameter_id == id])

pats <- read.csv("patients_myeloma_model.csv", check.names = FALSE,
                 stringsAsFactors = FALSE)
pat <- function(measure, line) as.numeric(pats[pats$measure == measure & pats$line == line, YR])

ann <- read.csv("output/annual_by_scenario.csv", stringsAsFactors = FALSE)
av <- function(q) {
  v <- ann$deterministic[ann$scenario == "base" & ann$quantity == q & ann$year == as.integer(YR)]
  as.numeric(v[1])
}

fit_c   <- pv("fitness_cart_ecog") * pv("fitness_cart_renal_mrdr") * pv("fitness_cart_hepatic")
g_py    <- pv("dose_gkg") * pv("ddw_mean") * pv("doses_per_year")
dur_b   <- pv("dur_bisp_ontx") + pv("dur_bisp_tail") - 1   # ig_lag_months[["bisp"]]
start_b <- min(pv("tx_rate_bisp"), pv("elig_bisp"))
start_c <- min(pv("tx_rate_cart"), pv("elig_cart"))
# Grams per course, base case (deterministic): maintenance and the loading dose
# are shown separately. From 9 Dec 2026 a loading dose is given to
# loading_fraction of patients newly starting Ig, not to every one (C081).
load_g    <- pv("dose_gkg") * pv("ddw_mean")
load_frac <- pv("loading_fraction")
maint_b   <- g_py * dur_b / 12
maint_c   <- g_py * pv("dur_cart_total") / 12
# Worked example of Methods M5, per 100 patients starting fourth line in YR,
# taken from the deterministic run and not retyped. By YR the patients already
# on treatment at the start of 2026 have all entered, so the run's counts are
# those of patients starting the line.
ex_fit    <- 100 * pv("fitness_bisp")
ex_recip  <- 100 * av("n_bisp_init") / pat("starting", "L4")
ex_ig     <- 100 * av("ig_new_bisp") / pat("starting", "L4")
ex_uptake <- ex_recip / ex_fit
stopifnot(abs(ex_ig / ex_recip - av("inc_bisp")) < 1e-9)
k <- function(x) format(round(x, -2), big.mark = ",", scientific = FALSE, trim = TRUE)
n <- function(x) format(round(x), big.mark = ",", trim = TRUE)

# ---- canvas ------------------------------------------------------------------
png("output/figures/fig1_cascade.png", width = 7.4, height = 9.5, units = "in",
    res = 300, type = "cairo", bg = PAL$surface)
par(mar = c(0.4, 0.4, 0.4, 0.4), family = "sans", xaxs = "i", yaxs = "i")
plot(NA, xlim = c(0, 100), ylim = c(-8, 100), axes = FALSE, xlab = "", ylab = "")

LX <- 10.5; MID <- 52.5; RX <- 94.5          # lane geometry
bx <- c(LX, MID - 1.6); cx <- c(MID + 1.6, RX)
tx <- function(l) mean(l)

band <- function(y0, y1, col = NA, border = NA, lwd = 1) {
  rect(LX, y0, RX, y1, col = col, border = border, lwd = lwd)
}
box2 <- function(l, y0, y1, col, fill, lwd = 1.4) {
  rect(l[1], y0, l[2], y1, col = fill, border = col, lwd = lwd)
}
ctext <- function(l, y, s, cex = 0.72, col = PAL$text, font = 1) {
  text(tx(l), y, s, cex = cex, col = col, font = font, adj = c(0.5, 0.5))
}
arrow_down <- function(x, y0, y1, col) {
  arrows(x, y0, x, y1, length = 0.07, angle = 22, lwd = 1.6, col = col)
}
step_label <- function(y, s, cex = 0.68) {
  text(LX - 1.6, y, s, cex = cex, col = PAL$text3, adj = c(1, 0.5), font = 2)
}

# ---- lane headings -----------------------------------------------------------
ctext(bx, 97.2, "Bispecific antibody (fourth line)", 0.8, PAL$bisp, 2)
ctext(cx, 97.2, "Cilta-cel (fifth line)", 0.8, PAL$cart, 2)

# ---- row 1: patients ---------------------------------------------------------
y1 <- c(88.5, 95.0)
box2(bx, y1[1], y1[2], PAL$bisp, wash(PAL$bisp))
box2(cx, y1[1], y1[2], PAL$cart, wash(PAL$cart))
ctext(bx, 93.4, "Patients starting fourth line, plus those", 0.68)
ctext(bx, 91.6, "already on fourth line at the start of 2026", 0.68)
ctext(bx, 89.6, sprintf("%s in %s  (example: 100)", n(pat("starting", "L4")), YR), 0.74, PAL$bisp, 2)
ctext(cx, 93.4, "Patients starting fifth line, plus those", 0.68)
ctext(cx, 91.6, "already on fifth line at the start of 2026", 0.68)
ctext(cx, 89.6, sprintf("%s in %s", n(pat("starting", "L5")), YR), 0.74, PAL$cart, 2)
step_label(91.8, "MONASH\nMYELOMA\nMODEL")

# ---- multiplier rows ---------------------------------------------------------
mult_row <- function(y0, y1, lab, bl, cl, note = NULL) {
  band(y0, y1, col = "#f4f3f0", border = PAL$grid)
  ctext(c(LX, RX), y1 - 1.35, lab, 0.70, PAL$text, 2)
  ctext(bx, y0 + 1.35, bl, 0.66, PAL$text2)
  ctext(cx, y0 + 1.35, cl, 0.66, PAL$text2)
  if (!is.null(note)) ctext(c(LX, RX), (y0 + y1) / 2 - 0.1, note, 0.62, PAL$text3)
}
gap <- function(ytop, ybot) {
  arrow_down(tx(bx), ytop, ybot, PAL$bisp); arrow_down(tx(cx), ytop, ybot, PAL$cart)
}

# Fitness comes before uptake, the order of Methods M5 (9 Dec 2026); the product
# is the same either way.
gap(88.5, 86.2)
mult_row(80.0, 86.2, "x  Proportion meeting the fitness criteria for funded therapy",
         sprintf("ECOG 0-2: %.0f%%  (%.0f of the 100)", 100 * pv("fitness_bisp"), ex_fit),
         sprintf("ECOG 0-1, kidney and liver function: %.0f%%", 100 * fit_c))

gap(80.0, 77.7)
mult_row(71.5, 77.7, "x  Long-term uptake, reached along an S-shaped curve from funding",
         sprintf("%.0f%%, then %.0f%% with belantamab; %s years to 95%%",
                 100 * pv("uptake_plateau_bisp"), 100 * pv("uptake_plateau_bisp_belantamab"),
                 format(pv("uptake_time_to_plateau_bisp"))),
         sprintf("%.0f%%; %s years to 95%%",
                 100 * pv("uptake_plateau_cart"), format(pv("uptake_time_to_plateau_bisp"))),
         "Proportion of fitness-eligible patients. Levels: clinician survey (bispecific), capacity limit (cilta-cel). Years: the survey, applied to both")

gap(71.5, 69.2)
y3 <- c(62.7, 69.2)
box2(bx, y3[1], y3[2], PAL$bisp, wash(PAL$bisp))
box2(cx, y3[1], y3[2], PAL$cart, wash(PAL$cart))
ctext(bx, 67.4, "Patients starting a bispecific antibody", 0.72, PAL$text, 2)
ctext(bx, 64.6, sprintf("%s in %s  (about %.0f of the 100; uptake %.0f%%)",
                        n(av("n_bisp_init")), YR, ex_recip, 100 * ex_uptake), 0.74, PAL$bisp, 2)
ctext(cx, 67.4, "Cilta-cel recipients", 0.72, PAL$text, 2)
ctext(cx, 64.6, sprintf("%s in %s", n(av("n_cart_init")), YR), 0.78, PAL$cart, 2)
step_label(65.9, "THIS\nSTUDY")

gap(62.7, 60.4)
# With "immunoglobulin" spelled out (16 Dec 2026) the bispecific line no longer
# fits its lane on one line, so it is broken in two and the note is drawn
# separately, a little higher, to leave room for it.
mult_row(51.0, 60.4, "x  Proportion of recipients newly starting immunoglobulin",
         sprintf("already receiving immunoglobulin = %.0f%%", 100 * av("inc_bisp")),
         sprintf("%.0f%% newly start immunoglobulin after infusion", 100 * start_c),
         NULL)
ctext(bx, 54.0,
      sprintf("%.0f%% receive immunoglobulin x %.1f%% not",
              100 * start_b, 100 * (1 - pv("prevalent_ig_rate"))), 0.66, PAL$text2)
ctext(c(LX, RX), 56.7,
      sprintf("Immunoglobulin use cannot exceed the proportion with IgG below 4 g/L (bispecific %.0f%%, cilta-cel %.0f%%), the eligibility on IgG level",
              100 * pv("elig_bisp"), 100 * pv("elig_cart")), 0.62, PAL$text3)

gap(51.0, 48.7)
y5 <- c(42.2, 48.7)
box2(bx, y5[1], y5[2], PAL$bisp, wash(PAL$bisp))
box2(cx, y5[1], y5[2], PAL$cart, wash(PAL$cart))
ctext(bx, 46.9, "Patients newly starting immunoglobulin", 0.72, PAL$text, 2)
ctext(bx, 44.1, sprintf("%s in %s  (%.0f of the 100)", n(av("ig_new_bisp")), YR, ex_ig), 0.78, PAL$bisp, 2)
ctext(cx, 46.9, "Patients newly starting immunoglobulin", 0.72, PAL$text, 2)
ctext(cx, 44.1, sprintf("%s in %s", n(av("ig_new_cart")), YR), 0.78, PAL$cart, 2)

gap(42.2, 39.9)
mult_row(33.5, 39.9, "x  Maintenance grams per year on immunoglobulin",
         sprintf("%.1f g/kg x %.1f kg x %d doses = %.0f g",
                 pv("dose_gkg"), pv("ddw_mean"), round(pv("doses_per_year")), g_py),
         sprintf("%.1f g/kg x %.1f kg x %d doses = %.0f g",
                 pv("dose_gkg"), pv("ddw_mean"), round(pv("doses_per_year")), g_py),
         "Dosing weight is calculated under the adjusted body weight rule; one dose every 4 weeks")

gap(33.5, 31.2)
mult_row(21.8, 31.2, "x  Length of the immunoglobulin course, allocated to calendar years",
         sprintf("%.0f months = %.0f g maintenance per course", dur_b, maint_b),
         sprintf("%.0f months = %.0f g maintenance per course", pv("dur_cart_total"), maint_c),
         NULL)
# The first note is on two lines from 16 Dec 2026: with "immunoglobulin"
# spelled out it ran past both edges of the band.
ctext(c(LX, RX), 28.0,
      sprintf("Bispecific: %.0f months on therapy + %.0f after stopping, with immunoglobulin starting %.0f month after the therapy.",
              pv("dur_bisp_ontx"), pv("dur_bisp_tail"), 1), 0.62, PAL$text3)
ctext(c(LX, RX), 26.5, "Cilta-cel: from the start of immunoglobulin", 0.62, PAL$text3)
ctext(c(LX, RX), 25.0,
      sprintf("Loading dose: %.0f g for %.1f%% of patients newly starting immunoglobulin (average %.0f g per course). Base-case values",
              load_g, 100 * load_frac, load_frac * load_g), 0.62, PAL$text3)

# Extension side note: patients reaching cilta-cel while still receiving Ig
rect(cx[1], 13.4, cx[2], 19.8, col = wash(PAL$cart, 0.06), border = PAL$cart,
     lwd = 1, lty = 3)
ctext(cx, 18.4, sprintf("plus %s patients in %s whose immunoglobulin course", n(av("n_cart_extended")), YR), 0.62, PAL$text2)
ctext(cx, 16.8, "after a bispecific antibody is extended, not started again", 0.62, PAL$text2)
ctext(cx, 15.0, "(no new course, but more grams)", 0.62, PAL$text3)
arrows(tx(cx), 21.8, tx(cx), 20.0, length = 0.05, angle = 22, lwd = 1.2,
       col = PAL$cart, code = 1)

# ---- result ------------------------------------------------------------------
arrow_down(tx(bx), 21.8, 11.0, PAL$bisp)
arrows(tx(cx), 13.4, tx(cx), 11.0, length = 0.07, angle = 22, lwd = 1.6, col = PAL$cart)
rect(LX, 4.4, RX, 11.0, col = wash(PAL$total, 0.07), border = PAL$total, lwd = 1.6)
text(mean(c(LX, RX)), 9.1,
     sprintf("Additional immunoglobulin demand in %s:  %s g  +  %s g  =  %s g",
             YR, k(av("grams_bisp")), k(av("grams_cart")), k(av("grams_total"))),
     cex = 0.86, font = 2, col = PAL$text)
text(mean(c(LX, RX)), 6.3,
     "Base case (deterministic): every input at its base value. The simulation median differs (Figure 2)",
     cex = 0.60, col = PAL$text2)

# ---- worked example and uncertainty strip --------------------------------------
rect(LX, -6.3, RX, 3.4, col = "#f4f3f0", border = PAL$grid)
text(mean(c(LX, RX)), 1.7,
     sprintf("Worked example, %s base-case values: of every 100 patients starting fourth line, %.0f meet the fitness criteria,",
             YR, ex_fit),
     cex = 0.60, col = PAL$text2)
text(mean(c(LX, RX)), 0.2,
     sprintf("about %.0f receive a bispecific antibody (uptake %.0f%%), and %.0f newly start immunoglobulin (%.0f%% of recipients).",
             ex_recip, 100 * ex_uptake, ex_ig, 100 * av("inc_bisp")),
     cex = 0.60, col = PAL$text2)
# The draw count is read from the run log, never typed: the label said 5000
# beside a 40,000-draw run until the reviewer caught it (regression of C068,
# 20 Nov 2026). A comma groups thousands, as in the other numbers on the figure.
n_draws <- local({
  log <- readLines(file.path("output", "run_log.md"), warn = FALSE)
  head <- grep("^- Run: .*, [0-9]+ draws, seed [0-9]+[[:space:]]*$", log, value = TRUE)
  counts <- unlist(regmatches(log, gregexpr("[0-9]+ draws\\b", log, perl = TRUE)))
  if (length(head) != 1 || length(counts) != 1)
    stop("08_cascade_figure.R: run_log.md must state the number of draws once, in its run header")
  format(as.integer(sub(" draws", "", counts)), big.mark = ",", scientific = FALSE)
})
# Footer reworded on 23 Nov 2026: the list of
# policy states it carried named CAR T-cell uptake as a scenario, which it is
# not (it is varied one way, supplemental Table 6), and a list has to be kept
# in step with the scenario grid. Reworded again on 9 Dec 2026 in the main
# text's terms ("simulations", not "draws").
text(mean(c(LX, RX)), -3.0,
     sprintf("The uncertainty analysis runs %s simulations to estimate the median and 95%% uncertainty interval (Figure 2),", n_draws),
     cex = 0.60, col = PAL$text2)
text(mean(c(LX, RX)), -4.5,
     "including uncertainty in bispecific uptake. Each scenario is run separately.",
     cex = 0.60, col = PAL$text2)

invisible(dev.off())            # the PNG is closed and complete only after this
cat("wrote output/figures/fig1_cascade.png\n")

# ---- provenance --------------------------------------------------------------
# Written ONLY now, after the device is closed and the PNG is on disk. Writing it
# from 00_run.R would have recorded this script's source digest while the old PNG
# was still in place, and every value would have agreed while Figure 1 was stale.
#
# The record binds five things: the inputs, the pipeline that made the CSV this
# figure reads, this script, the CSV itself and the rendered PNG. Any one of them
# moving makes Figure 1 stale. Written atomically through a temporary file, so an
# interrupted write cannot leave a half-record that reads as CURRENT.
fig1_png <- file.path("output", "figures", "fig1_cascade.png")
stopifnot(file.exists(fig1_png), file.info(fig1_png)$size > 0)

prov_lines <- c(
  "# Figure 1 provenance",
  "",
  "- Status: CURRENT",
  sprintf("- Model input digest: %s", model_input_digest(this_dir)),
  sprintf("- Pipeline source digest: %s", source_digest(this_dir, PIPELINE_SOURCES)),
  sprintf("- Figure 1 source digest: %s", source_digest(this_dir, FIGURE1_SOURCES)),
  sprintf("- annual_by_scenario.csv checksum: %s",
          file_checksum(file.path("output", "annual_by_scenario.csv"))),
  sprintf("- fig1_cascade.png checksum: %s", file_checksum(fig1_png)),
  sprintf("- Rendered: %s, %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "")

tmp <- paste0(FIG1_PROVENANCE, ".tmp")
writeLines(prov_lines, file.path(this_dir, tmp))
ok <- file.rename(file.path(this_dir, tmp), file.path(this_dir, FIG1_PROVENANCE))
if (!ok) stop("could not move the Figure 1 provenance record into place")
cat("wrote", FIG1_PROVENANCE, "(CURRENT)\n")
