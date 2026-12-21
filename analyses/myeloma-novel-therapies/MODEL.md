# Model detail

The article's Methods give the structure of the model and its supplement gives the results of the sensitivity analyses. This file gives the mechanics behind both. Names in `code font` are rows of `parameters.csv` or settings in `02_scenarios.R`. Numbers are base-case values unless stated.

## Clocks and immunoglobulin courses

The model works in calendar years, 2026 to 2036, and reports 2027 to 2036. Patients starting in 2026 are modelled so that immunoglobulin continuing into 2027 is counted. Uptake and the belantamab phase are evaluated at mid-year.

- **Bispecific antibodies.** Immunoglobulin starts 1 month after the therapy (`ig_lag_months`), an assumption that allows for IgG to fall and be measured before immunoglobulin is given; it is fixed, and starting immunoglobulin with the therapy would lengthen the course by 1 month. Time on therapy (`dur_bisp_ontx`, 6 months) is counted from the start of therapy, and immunoglobulin after stopping (`dur_bisp_tail`, 9 months) from the end of it. Their sum is therefore measured from the start of therapy, and the immunoglobulin course is 1 month shorter: 6 + 9 - 1 = 14 months. In the earlier-line scenarios it is 18 + 9 - 1 = 26 months.
- **CAR T-cell therapy (cilta-cel).** Immunoglobulin starts 2 months after infusion and lasts `dur_cart_total` (18 months) from that start.
- Immunoglobulin is given every 4 weeks whatever the dosing interval of the bispecific antibody, so a longer interval between bispecific doses changes immunoglobulin only through time on therapy.
- Every duration is one value per simulation, applied to all patients. The 9 months after stopping is given to every patient on immunoglobulin, and no course is shortened for an individual patient's progression or death.

## Evidence behind the durations

Direct evidence on how long immunoglobulin replacement continues after BCMA-directed therapy is sparse, so every duration is a judgement informed by proxies; `estimates.csv` lists them. Three features of the sources shaped how they were read:

- Duration of therapy, progression-free survival and duration of response are different quantities. Duration of therapy is the shortest, and the other two overstate exposure.
- A median duration of therapy is censored by follow-up and rises with each data cut. The pivotal teclistamab trial reported 5.9 months at 7.8 months of follow-up and 9 months in the current label for the same 165 patients, so label figures were preferred to first publications.
- Every published figure is a median of a right-skewed distribution, and total grams follow the mean, so the inputs are more likely too low than too high.

After cilta-cel, median progression-free survival was 34.9 months, which is longer than the 18 months of immunoglobulin assumed; this is a proxy and does not show how often an individual course ends early. The notes on `dur_bisp_ontx`, `dur_bisp_tail` and `dur_cart_total` in `parameters.csv` give the sources of each value.

## Extended courses at cilta-cel

A patient moves from stopping a bispecific antibody to cilta-cel infusion after 2 months of bridging (`bridging_months`). The patient is still receiving immunoglobulin at infusion if immunoglobulin after stopping lasts longer than the bridging, and then starts no new course. The arithmetic of the extension is:

| Quantity | Months |
|---|---|
| Immunoglobulin still to run at infusion: `dur_bisp_tail` - `bridging_months` | 9 - 2 = 7 |
| End of immunoglobulin after cilta-cel, counted from infusion: lag + `dur_cart_total` | 2 + 18 = 20 |
| Extension: the difference, never below zero | 20 - 7 = 13 |

`cart_extension_realised` (0.5; range 0.1 to 1.0) is the share of these patients whose course is extended. For the others only the bispecific course is counted. The whole bispecific course stays in the bispecific total, and only the 13 months are attributed to cilta-cel, so nothing is counted twice. Only the share is a judgement; the length of the extension follows from the other inputs.

The share of cilta-cel recipients already receiving immunoglobulin is calculated among patients entering fifth line (those who had a fourth-line bispecific antibody, started immunoglobulin and are still receiving it) and applied to cilta-cel recipients. It is about 19% by 2036. In the second-line scenarios, exposure reaches the fourth-line exclusion after 2 line transitions and this fifth-line calculation after 3. `output/cart_by_year.csv` gives recipients, new immunoglobulin starts, extended courses and their grams by year.

## Patient pools

- **Patients already on treatment.** The therapies became available during 2026, so the 773 patients on fourth-line and 356 on fifth-line treatment on 1 January 2026 are offered therapy over 2026, 2027 and 2028 with weights of 50%, 30% and 20% (`prevalent_weights`), before fitness and uptake are applied. The pool is then exhausted. The weights are assumptions. Patients between treatment spells on 1 January are left out, because they are counted when they start their next line.
- **Earlier-line scenarios.** At each funding date the pool is that line's new starts plus the patients on that line's treatment on 1 January of the funding year, spread over 3 years with the same weights. A patient given a bispecific antibody at an earlier line is excluded from a funded one at fourth line. The exclusion reaches fourth line after one transition from third line or two from second line, each transition being time on therapy at that line plus the bridging: 18 + 2 = 20 months. Part of the additional demand in these scenarios is therefore fourth-line demand moved to the earlier line, beside the demand that is added.
- **Patient flows are fixed.** Numbers reaching each line are those of current practice in every scenario. `output/side_runs/fifth_line_uplift.csv` shows the effect of raising fifth-line starts by 20%, with and without the same increase in patients already on fifth-line treatment.

## Uptake and the belantamab phase

Uptake is a logistic curve in years since funding that reaches 95% of its long-term level at `uptake_time_to_plateau_bisp`. One sampled value sets the speed of both curves: bispecific uptake is counted from 1 April 2026 and cilta-cel uptake from 5 May 2026. The clinicians were asked about bispecific antibodies only.

Belantamab lowers the long-term fourth-line level from P0 (`uptake_plateau_bisp`) to P1 (`uptake_plateau_bisp_belantamab`):

```
level(t) = P0 - (P0 - P1) x D(t)
D(t)     = 0 until 20 months after belantamab is available,
           then rising linearly to 1 over the next 20 months
```

The first 20 months are a third-line spell (18 months on therapy and 2 of bridging), after which patients treated at third line begin to reach fourth line; the second 20 months are a second-line spell. With availability assumed on 1 July 2027 and evaluation at mid-year, the level is 0.70 in 2027 and 2028, 0.64 in 2029, 0.46 in 2030 and 0.40 from 2031. The term for patients carried from a bispecific antibody to cilta-cel uses the level at the earlier time they were treated.

D is a planning assumption tied to the model's own treatment durations. It is not a measured share of fourth-line patients exposed to belantamab, and no source gives belantamab's duration of use, market share or split between second and third line. The clinicians' answer is applied to the whole fitness-eligible fourth-line stream, so no belantamab-exposed share is subtracted first. In the earlier-line scenarios the earlier-line stream takes P1 from its funding date, and the fourth-line stream beside it takes the phased level on the patients not treated earlier. Immunoglobulin given because of belantamab itself is not counted.

The Pharmaceutical Benefits Advisory Committee recommended belantamab with bortezomib and dexamethasone in July 2026 after at least 1 prior therapy, excluding prior BCMA-directed therapy. Funding arrangements were not complete in November 2026, so the availability date is an assumption.

## Sampling

**Inputs with a range.** Each sampled input other than the 4 survey inputs has a beta or gamma distribution with the base value as its mean and a standard deviation of (high - low) / 3.92. The range is therefore not a limit on sampled values, and where it is asymmetric the fitted percentiles differ from it: the share of bispecific recipients with IgG below 4 g/L, 0.75 (0.62 to 1.00), has a fitted 2.5th percentile of 0.54, and immunoglobulin after stopping, 9 months (3 to 12), has fitted percentiles of 5.1 and 14.0 months. `output/distribution_fit.csv` gives them all.

**Survey inputs.** The 4 survey inputs have no fitted distribution. The 5 best estimates for each question, in ascending order, sit at the 0th, 25th, 50th, 75th and 100th percentiles, and values between them are read by linear interpolation (`estimates.csv` and `output/side_runs/survey_inputs.csv` give the ordered estimates). It follows that:

- no sampled value lies below the lowest or above the highest best estimate, and the median is the median answer, which is the base value;
- where 2 neighbouring estimates are equal, a quarter of the simulations take exactly that value (0.70 for uptake without belantamab, 0.35 for uptake with it, 1 and 2 years for the time to settled uptake, 0.15 for prior immunoglobulin use);
- the means, 0.6375, 0.48125, 1.75 years and 0.1875, differ from the base values of 0.70, 0.40, 2 years and 0.175, so the simulation is not centred on the base case;
- the 2.5th and 97.5th percentiles of the sampled values are 0.46 and 0.79, 0.35 and 0.78, 1.0 and 2.9 years, and 0.15 and 0.29 (`output/sampled_inputs.csv`). This spread is disagreement among 5 clinicians, not sampling error.

The clinicians' lowest and highest plausible values for uptake without belantamab, 0.30 and 0.90, lie outside 0.45 to 0.80 and are not sampled.

**Dependence.** Each simulation has one percentile for bispecific uptake, and both uptake levels are read at it from their own ordered estimates. This is an assumption. The level with belantamab is at or below the other at every percentile, so no cap is needed; drawn independently it would be the higher of the two in about 20% of simulations (`output/side_runs/independent_uptake_levels.csv`). The time to settled uptake and prior immunoglobulin use each have their own percentile, and all other sampled inputs are drawn independently. Some inputs plausibly move together (wider use of primary prophylaxis would raise both eligibility and immunoglobulin use; frailty would lower time on therapy and immunoglobulin use), and no such joint movement is in the reported interval. Whether it would widen or narrow the interval depends on its sign.

**Alternative fit.** `output/sensitivity_sd_fit/` repeats the run with the 4 survey inputs given beta or gamma distributions, the survey median as the mean and the standard deviation between clinicians as the spread (0.143, 0.197, 0.84 years and 0.062), and the level with belantamab read from its distribution at the quantile of the other. The fitted 2.5th and 97.5th percentiles are 0.39 and 0.93, 0.07 and 0.80, 0.7 and 4.0 years, and 0.07 and 0.31.

**Run.** 40,000 simulations, seed 20260828, R 4.5.2. Scenarios reuse the same draws.

## First-order check of the simulated spread

`05_summarise.R` compares the standard deviation of 10-year grams across simulations with a first-order (delta-method) approximation: the numerical gradient of 10-year grams with respect to each sampled input, combined with that input's variance. The gradient is taken at the mean of each input, not at the base values, because the means of the survey inputs differ from their base values. The 2 uptake levels enter as one block, with the covariance that their shared percentile implies (0.0126). The result is 383,200 g simulated against 393,600 g approximated, a ratio of 0.974 (`output/first_order_check.csv`). Both calculations assume the same independence, so the check confirms that uncertainty was propagated correctly and does not test that assumption. The variance shares in the article are shares of the first-order variance (`output/first_order_contributions.csv`).

## Separate calculations

Some figures in the article's supplement do not come from the main run. `tools/supplement_side_runs.R` and `tools/cart_by_year.R` produce them from the same code and inputs, and write to `output/side_runs/` and `output/cart_by_year.csv`.

| File | What it holds |
|---|---|
| `cart_joint_fitness.csv` | Cilta-cel fitness is the product of 3 proportions (0.684 x 0.852 x 0.95 = 0.554), which assumes they are independent. If the 3 proportions apply to the same patients, the joint proportion must lie between max(0, their sum - 2) = 0.486 and the smallest of them, 0.684. The file gives 10-year grams at each bound, and at the joint proportion implied by the association between performance status and kidney function measured at diagnosis among registry patients who reached fifth line (odds ratio 1.74; 95% confidence interval 0.65 to 4.66), with liver function kept independent |
| `loading_dose.csv` | Loading doses as a share of grams and of infusions, and the factor by which grams change at 0.5 or 0.6 g/kg (see the `dose_gkg` note in `parameters.csv`) |
| `fifth_line_uplift.csv` | 10-year grams with fifth-line starts raised by 20% |
| `independent_uptake_levels.csv` | How often the uptake level with belantamab would exceed the other if the two were drawn independently |
| `per_recipient_scale.csv` | Immunoglobulin per 100 recipients of a bispecific antibody or cilta-cel at an earlier line (see the `dur_bisp_ontx_l3` note in `parameters.csv`) |
| `survey_inputs.csv` | The ordered best estimates for each survey question, with the mean, standard deviation and covariance that follow from them |
| `model_behaviour_tests.csv` | End-to-end tests of the loading proportion, extended courses and the shared percentile, from `tools/test_model_behaviours.R` |

## Counterfactual and horizon

No forecast of immunoglobulin use to 2036 has been published, so the comparison series is built here: the 8.4% annual growth that the National Blood Authority's evaluation of its immunoglobulin governance programme assumed to 2030-31 is applied to immunoglobulin issued in 2023-24 and continued to 2036. The notes on `baseline_growth`, `baseline_grams_total` and `baseline_grams_mm` in `parameters.csv` give the quantities and the alternative reference year. The additional grams and their cost do not depend on this series; only the percentages do.

Infusions are grams divided by the dose per kilogram and the dosing weight, which is the number of maintenance doses plus the loading doses, each loading dose counted in the year the patient starts immunoglobulin. Administration costs and plasma equivalents are multiples of grams or infusions within each simulation and carry no uncertainty of their own (see the notes on `admin_cost_per_infusion`, `ig_yield_per_tonne_2425` and `plasma_t_per_donation`).

The horizon is 10 years. Budget-impact estimates for the Pharmaceutical Benefits Advisory Committee use 6, but plasma collection, donor recruitment and fractionation contracts change over a longer period.
