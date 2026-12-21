# Run log

- Run: 2026-12-21 11:57 AEDT, R version 4.5.2 (2025-10-31), 40000 draws, seed 20260828
- Model input digest: 215933202993
- Pipeline source digest: 304453937356
- parameters.csv dated 2026-12-10
- patient counts: Monash Myeloma Model v3.0, default (current-practice projection), model run 2026-08-28
- Patient-count caveat: Current-practice projection: assumes the historical treatment pathway continues and does not model the effect of bispecifics or CAR-T on patient flow. No fitness filter applied upstream; fitness fractions are applied in this pipeline.
- Sampled parameters (17): fitness_bisp, uptake_plateau_bisp, uptake_time_to_plateau_bisp, elig_bisp, elig_cart, tx_rate_bisp, tx_rate_cart, ddw_mean, dur_bisp_ontx, dur_bisp_tail, dur_cart_total, cart_extension_realised, price_per_gram, fitness_cart_ecog, fitness_cart_renal_mrdr, fitness_cart_hepatic, prevalent_ig_rate
- Paired plateaus, not drawn (read at the quantile of uptake_plateau_bisp): uptake_plateau_bisp_belantamab
- Survey inputs (uptake_plateau_bisp, uptake_plateau_bisp_belantamab, uptake_time_to_plateau_bisp, prevalent_ig_rate): sd fit; SENSITIVITY RUN, not the run of record
- Paired plateau: read off its beta at the quantile of the sampled parent value; no cap; the run stops if the two fitted distributions cross. Draws with the with-belantamab plateau above the no-belantamab one: 0; equal: 0
- Uptake speed: bispecific antibodies and cilta-cel both read uptake_time_to_plateau_bisp, each from its own listing date
- Loading fraction (share of new Ig starters given a loading dose): 0.147
- Belantamab assumed available from 2027-07-01; in every draw the with-belantamab plateau is at or below the no-belantamab one (largest ratio 0.9741)
- Scenarios (9): base, bisp_l3, bisp_l3_late, bisp_l2, bisp_l2_late, elig_universal, no_belantamab, overlap_subtractive, overlap_independent
- cumulative_path_by_scenario.csv checksum: 930979237778

## Headline, base scenario, cumulative 2027-2036

- Total: median 1.21 million grams (95% interval 0.52 to 2.32), mean 1.27; deterministic 1.30
- Cost: median $113 million (95% interval 48 to 225)

## First-order variance check at the input means (base scenario, cumulative): primary

| quantity | value at input means | MC mean | MC SD | first-order SD | MC SD / first-order SD | MC CV | first-order CV on the MC mean |
|---|---|---|---|---|---|---|---|
| grams_bisp | 9.942e+05 | 9.632e+05 | 4.413e+05 | 4.486e+05 | 0.984 | 0.458 | 0.466 |
| grams_cart | 3.084e+05 | 3.043e+05 | 9.376e+04 | 9.406e+04 | 0.997 | 0.308 | 0.309 |
| grams_total | 1.303e+06 | 1.268e+06 | 4.669e+05 | 4.758e+05 | 0.981 | 0.368 | 0.375 |
| cost_total | 1.224e+08 | 1.192e+08 | 4.584e+07 | 4.644e+07 | 0.987 | 0.385 | 0.390 |

Gradients are taken at the input means, with each input's exact variance and the two bispecific plateaus as one block with their shared-rank covariance (0.027477). Inputs whose mean differs from the base: none. Raw standard deviations are compared; both CVs use the Monte Carlo mean.

## Delta-method cross-check at the deterministic base values (base scenario, cumulative): local comparison

| quantity | MC CV | gradient delta CV | chain sum-CV2 | MC/gradient | MC/chain |
|---|---|---|---|---|---|
| grams_bisp | 0.458 | 0.451 | - | 1.02 | - |
| grams_cart | 0.308 | 0.305 | - | 1.01 | - |
| grams_total | 0.368 | 0.365 | - | 1.01 | - |
| cost_total | 0.385 | 0.379 | - | 1.01 | - |

The multiplicative-chain column is blank from November 2026: with bispecific uptake sampled, the grams are no longer a simple product of the sampled factors (the time to plateau is not a multiplier, and bispecific uptake also moves CAR-T grams through carried and extended Ig courses), so only the gradient comparison is reported.

The gradient column is a first-order delta method: the numerical gradient of cumulative grams with respect to each sampled parameter at the base values, combined with each parameter's variance under independence, except that the two bispecific uptake plateaus (without and with belantamab) enter with the covariance their shared quantile implies. Both it and the Monte Carlo use the same parameter distributions and the same pairing, so this comparison verifies the propagation, not the independence assumption: a covariance omitted from the model is omitted from both sides and cannot show up in the ratio. A ratio near 1 means the Monte Carlo spread is what a first-order expansion around the base values implies. A material departure in either direction warrants investigation rather than identifying a specific cause: curvature, the eligibility cap and other truncation, and approximation error in the first-order expansion can all move it, in either direction.

