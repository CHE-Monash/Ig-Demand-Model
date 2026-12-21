# Immunoglobulin demand from novel myeloma therapies in Australia

Part of the [Ig Demand Model](../../README.md) repository. Code, inputs and outputs for the article *Forecasting immunoglobulin demand and costs from bispecific antibodies and CAR T-cell therapy in myeloma* (Irving A, Wight J, Kamel K, et al.).

The model estimates the additional immunoglobulin that BCMA-directed bispecific antibodies and CAR T-cell therapy for multiple myeloma will require in Australia from 2027 to 2036, in grams and in dollars, with scenarios for earlier listing, universal prophylaxis and belantamab mafodotin.

## Running it

The model is written in base R with no packages. The reported run used R 4.5.2.

```
Rscript 00_run.R 40000        # the reported run: 40,000 draws, seed 20260828; about 12 minutes
Rscript 08_cascade_figure.R   # Figure 1, after the main run
Rscript 00_run.R              # quick check: 5,000 draws, same seed; about 90 seconds
```

Run the commands from this folder, or give the path to the script from anywhere; outputs are written to `output/` beside the scripts. The first command reproduces the tables in this repository exactly.

The quick check overwrites the tables in `output/` with 5,000-draw results, and Figure 1 must then be redrawn. To test the code, run `Rscript tools/test_model_behaviours.R` on the files as published. After a quick check, give it the same draws and seed (`Rscript tools/test_model_behaviours.R 5000 20260828`); without them it compares 40,000-draw results with the overwritten tables and reports 2 failures.

## How the model works

Patient numbers at each line of therapy come from the Monash Myeloma Model and are read from `patients_myeloma_model.csv`. For each year the model then applies, in order:

1. **Fitness**: the share of patients meeting the funded restrictions.
2. **Uptake**: the share of fit patients who receive the therapy, rising to a plateau.
3. **Eligibility and treatment**: the share who start immunoglobulin, net of those already receiving it.
4. **Dose and duration**: grams per patient per month, and months on immunoglobulin during and after therapy.
5. **Price**: dollars per gram.

Bispecific antibodies and CAR T-cell therapy are separate arms. They are linked in one direction: immunoglobulin courses begun on a bispecific can run into a later CAR T-cell course. Once belantamab is assumed available at an earlier line, fourth-line bispecific uptake falls gradually as belantamab-exposed patients reach fourth line.

Uncertainty is a second-order Monte Carlo simulation over the sampled parameters. Scenarios are separate runs that reuse the same draws, so differences between scenarios are not simulation noise.

## Model detail

`MODEL.md` gives the mechanics behind the article's Methods and supplement: the clocks for each immunoglobulin course, the evidence behind the durations, extended courses at cilta-cel, the patient pools, uptake and the belantamab phase, sampling, the first-order check, the separate calculations, and the counterfactual.

## Files

| File | What it is |
|---|---|
| `00_run.R` | Entry point. Runs the steps below in order and writes the tables, Figures 2 to 4 and `output/run_log.md` |
| `01_load.R` | Reads the inputs, fits the distributions, and stops if any parameter is unset |
| `02_scenarios.R` | Structural settings (dates, lags, the belantamab assumption) and the scenario definitions |
| `03_cascade.R` | The demand cascade, deterministic given one set of parameter values |
| `04_psa.R` | The Monte Carlo simulation |
| `05_summarise.R` | Annual and cumulative tables, secondary outcomes and the variance cross-check |
| `06_tornado.R` | One-way sensitivity analyses |
| `07_figures.R` | Figures 2 to 4 and their captions |
| `08_cascade_figure.R` | Figure 1 |
| `parameters.csv` | One row per model parameter: base value, range, distribution. This is what the model reads |
| `estimates.csv` | One row per published or elicited estimate considered for each parameter, including those not used and why. Nothing reads it |
| `patients_myeloma_model.csv`, `patients_provenance.csv` | Patient numbers by line and year, and the model version they came from |
| `upstream/` | The Stata script that extracted the patient numbers from the Monash Myeloma Model, and its output |
| `ddw_summary.do` | The Stata script that produced the registry aggregates used for dose and fitness. Its output file is not published; the values the model uses are in `parameters.csv` (see `DATA.md`) |
| `output/` | Tables, figures and the run log of the reported run, and the separate calculations in `output/side_runs/` |
| `tools/` | Three R scripts for the separate calculations and the end-to-end tests (see Separate calculations in `MODEL.md`) |

`DATA.md` describes every input and output file and where the inputs come from. `MODEL.md` gives the mechanics of the model in detail.

## Scenarios

| Name in the code | Scenario |
|---|---|
| `base` | Base case: bispecifics at fourth line, CAR T-cell therapy at fifth line, belantamab available from 1 July 2027 |
| `no_belantamab` | No displacement of bispecific use by belantamab |
| `bisp_l3`, `bisp_l3_late` | Bispecifics listed at third line from 1 July 2028 or 1 July 2030 |
| `bisp_l2`, `bisp_l2_late` | Bispecifics listed at second line from 1 July 2028 or 1 July 2030 (stress tests) |
| `elig_universal` | Universal immunoglobulin prophylaxis |
| `overlap_subtractive`, `overlap_independent` | Alternative treatments of patients already receiving immunoglobulin |

To add a scenario, add a function in `02_scenarios.R` that edits the parameter vector or the settings.

## A note on the comments

The comments in the scripts are the authors' working record. They refer to dated decisions, internal review findings and co-author comment numbers (for example "C059") that are not part of this repository. They explain why the code is as it is and can be ignored when running it.

## Data availability

All inputs are aggregates. The clinicians' survey answers are published without names, in ascending order within each question (see `DATA.md`). The BloodSTAR data were provided by the National Blood Authority and are not public; only the loading-dose proportion and the median dose with its interquartile range are published. Individual-level MRDR records are not public and are available on application to the MRDR Steering Committee (https://www.mrdr.net.au/). The Monash Myeloma Model is at https://github.com/CHE-Monash/Myeloma-Model.

## Licence and citation

Code is under the MIT License; inputs, outputs and documentation are under CC BY 4.0. See `LICENSE`, `LICENSE-DATA.md` and `CITATION.cff` at the root of the repository. Please cite the article and the repository.
