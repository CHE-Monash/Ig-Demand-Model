# Inputs and where they come from

Everything the model reads is in this repository. No file here holds individual-level data.

## `parameters.csv`: what the model reads

One row per parameter.

| Column | Meaning |
|---|---|
| `parameter_id` | Name used in the code |
| `label` | Plain description |
| `layer` | Step of the cascade the parameter belongs to (population, fitness, uptake, eligibility, treatment, dose, duration, cost, baseline, secondary, validation) |
| `base`, `low`, `high` | Base value and range |
| `sd` | Optional standard deviation. Where given, it sets the spread of the distribution, and `low` and `high` are only the range displayed and used in the one-way sensitivity analysis. Where blank, `low` to `high` is read as an approximate 95% interval |
| `unit`, `distribution` | Unit, and beta, gamma or fixed |
| `evidence` | `estimated` (read from published counts or a registry), `elicited` (a judgement), `policy`, `applicant` (asserted by a sponsor in a reimbursement submission) or `model` |
| `scenario_switch` | `yes` if the parameter is held at base within a run and varied only across scenarios |
| `status` | Source note: where the value and its range come from, and whether the row is sampled, held fixed, scenario-only or not used. The loader stops if any status contains PLACEHOLDER, TO SET or TO COMPUTE |

Some rows are kept as a record although no reported run uses them; their `status` says so. The article's Table 1 and supplemental Table 1 give the principal inputs with full references.

## `estimates.csv`: the evidence behind the parameters

One row per estimate considered, including those not used, with its population, definition, source and the role it played (`used_for`: base, low, high, supporting, scenario, separate, superseded or excluded, with the reason in `note`). No script reads this file. It is here so that each parameter's value and range can be audited against the alternatives.

## Clinician survey

Four inputs come from a structured survey of five haematologist co-authors in October and November 2026, each answering independently: settled fourth-line bispecific uptake, years to reach it, uptake once belantamab is available at an earlier line, and the share of patients already receiving immunoglobulin when a bispecific is started. The base value of each input is the median of the five best estimates, and the simulation interpolates between the five ordered estimates (see Sampling in `MODEL.md`).

**What is published.** The five best estimates for each question, in two places: `estimates.csv` (rows named "Co-author survey, ordered best estimate 1 of 5" to "5 of 5", with one summary row per question) and `output/side_runs/survey_inputs.csv`. They carry no name, initials or comment. They are sorted from lowest to highest within each question, so the position of a value says nothing about who gave it, and the answers of one respondent cannot be linked from one question to the next. Where a clinician gave a range as a best estimate, its midpoint was used.

**What is not published.** Names against answers, the order in which respondents appear, their comments, and each respondent's own lowest and highest plausible values. For settled uptake without belantamab the files give only the lowest of the five "lowest plausible" answers (0.30) and the highest of the five "highest plausible" answers (0.90); these are displayed and are not sampled.

## Loading-dose proportion (BloodSTAR)

`loading_fraction` (14.7%) is the only model input estimated from BloodSTAR, the National Blood Authority's national system for authorising and dispensing immunoglobulin. The National Blood Authority provided the data for this project. No BloodSTAR record or count is in this repository. Only this proportion is reported, with the median dose of immunoglobulin infusions for myeloma, 0.4 g/kg (interquartile range 0.4 to 0.4), which is given in the `dose_gkg` note in `parameters.csv`.

How it was derived:

- The analysis covered immunoglobulin dispensed to patients with myeloma from 1 January 2023 to 30 June 2026.
- A loading dose was counted when it was dispensed within 3 weeks of a maintenance dose.
- The denominator was new courses of maintenance immunoglobulin, so a patient with more than one course was counted more than once.
- 14.7% of these new courses included such a loading dose. The proportion is per course, not per patient.

These were patients with myeloma in general, not recipients of a bispecific antibody or CAR T-cell therapy, so the proportion may not transfer to them. The model gives one 0.4 g/kg loading dose to this proportion of patients newly starting immunoglobulin, in both therapy classes and every scenario, and holds it fixed.

## Patient numbers

`patients_myeloma_model.csv` gives, by line of therapy and calendar year 2026 to 2036, the patients starting the line in the year (`starting`) and those on the line's treatment on 1 January (`prevalent`). It was extracted from the current-practice projection of the Monash Myeloma Model, version 3.0 (https://github.com/CHE-Monash/Myeloma-Model), by `upstream/extract_patient_counts.do`; `upstream/patient_counts_point.csv` is that script's output and `patients_provenance.csv` records the model version and run date. The extraction needs the model's simulated output and cannot be rerun from this repository alone. Patient numbers are held fixed in the uncertainty analysis.

## Registry summaries

Several inputs are aggregates from the Australia and New Zealand Myeloma and Related Diseases Registry (MRDR): body weight and dose-determining weight, and performance status and renal function at diagnosis, for all diagnosed patients and for those who reached fourth and fifth line. The values the model uses, with their sample sizes, are in `parameters.csv` and `estimates.csv`. `ddw_summary.do` is the Stata script that produced them from the individual-level records. Its output file of registry summaries is not published, and the individual-level records are not public. Access is by application to the MRDR Steering Committee (https://www.mrdr.net.au/).

## Outputs

`output/` holds the tables and figures of the run reported in the article, and `output/run_log.md` records its date, R version, number of draws, seed and input digest. Rerunning `Rscript 00_run.R 40000` reproduces the tables exactly.

| File | Contents |
|---|---|
| `annual_by_scenario.csv` | Grams, cost, shares, patients and per-patient rates by scenario and year |
| `cumulative_by_scenario.csv` | Cumulative grams and cost, 2027 to 2036, by scenario |
| `cumulative_path_by_scenario.csv` | Cumulative grams and cost to the end of each year |
| `per_patient_increment.csv` | Grams per patient-year and per course |
| `secondary_outcomes.csv` | Plasma and donation equivalents, infusions and administration cost |
| `share_sensitivity.csv` | Shares under the alternative reference year |
| `tornado_base.csv` | One-way sensitivity analysis, base scenario |
| `oneway_scenario_variables.csv` | One-way analysis of the variables held fixed within runs |
| `distribution_fit.csv` | Fitted distributions and their implied percentiles |
| `sampled_inputs.csv` | Mean, percentiles, minimum and maximum of each sampled input across the simulations |
| `first_order_check.csv`, `first_order_contributions.csv` | First-order cross-check of the simulated variance and each input's contribution (the `delta_method_*` files hold the same check and are kept for compatibility) |
| `cart_by_year.csv` | Cilta-cel recipients, new immunoglobulin starts, extended courses and their grams by year, base case |
| `sensitivity_sd_fit/` | The whole run repeated with the survey inputs sampled from fitted distributions |
| `side_runs/` | Separate calculations quoted in the article's supplement (listed in `MODEL.md`) |
| `figures/` | Figures 1 to 4 as PNG, with their captions |
