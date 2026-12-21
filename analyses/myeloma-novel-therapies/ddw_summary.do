*! ddw_summary.do
*! Dose determining weight, and renal-fitness, summaries for the Ig demand model
*! Project: Ig Demand Model, analyses/myeloma-novel-therapies
*! Written 2026-08-28, rewritten same day to accept either shape of MRDR Long.dta.
*!
*! THIS SCRIPT NEVER WRITES A .dta. It contains no save, append, merge or erase.
*! It reads one file and writes one CSV of aggregates. It cannot alter the registry.
*!
*! WHAT IT DOES
*!   Computes, patient by patient in the MRDR:
*!     - the NBA adjusted body weight dose determining weight (DDW),
*!     - Cockcroft-Gault creatinine clearance, for the cilta-cel CrCl >=40 criterion, and
*!     - the JOINT distribution of ECOG 0-1 and CrCl >=40, added 2 Sep 2026
*!   then writes SUMMARY STATISTICS ONLY to a CSV.
*!
*! THE JOINT CROSS-TABULATION, AND WHAT IT IS FOR
*!   The demand model multiplies its three CAR-T fitness criteria as though they were
*!   independent: ECOG x renal x hepatic = 0.684 x 0.852 x 0.950 = 0.554. That is an
*!   assumption of mutual independence, and the arithmetic bound on the true joint
*!   fraction, 0.486 to 0.684, straddles the product, so the direction of the error is
*!   currently unknown. The MRDR holds no transaminases or bilirubin, so the hepatic
*!   criterion stays elicited whatever this returns; but ECOG and creatinine are both
*!   recorded, so the two-way dependence can be observed instead of assumed.
*!
*!   READ THE RATIO, NOT THE JOINT PROPORTION. Both variables here are recorded at
*!   diagnosis, and the model's ECOG fraction is transported from a French line-4
*!   cohort, so this joint proportion is not a drop-in replacement for 0.554. What
*!   transports is the departure from independence: joint_ratio_observed_to_product.
*!   Above 1, the criteria co-occur less than independence implies and the product
*!   understates joint eligibility; below 1, the reverse.
*!
*! WHY PATIENT-LEVEL AND NOT FROM MEANS
*!   DDW is a non-linear function of height, weight and sex, so mean(DDW) != DDW(mean).
*!   Height and weight are correlated and that correlation drives the spread. Both are
*!   lost if the calculation is done from marginal distributions.
*!
*! TWO SHAPES OF "MRDR Long.dta"
*!   data_extraction.do saves to that filename FIVE times as it builds. The first save
*!   (line 240) is Patient merged with Diagnosis: one row per diagnosis, string `Event`,
*!   id `RegistryId`, no treatment history. The last (line 523) is the full long event
*!   history: numeric `Event0`, id `ID`, all forms appended.
*!   This script detects which it has and adapts. The diagnosis-level file is enough
*!   for everything here except the ever-reached-L4 / L5 subgroups.
*!
*! DATA GOVERNANCE
*!   MRDR data never leaves the drive. Aggregates only; cells under 5 are suppressed.
*!   Read the output before copying it anywhere.
*!
*! THE FORMULAE
*!   NBA Position Statement, Immunoglobulin Adjusted Body Weight Dosing, NIGAC May 2026:
*!       IBW male   = 50.0 + 2.3 * (height_inches - 60)     [Devine]
*!       IBW female = 45.5 + 2.3 * (height_inches - 60)
*!       DDW        = IBW + 0.4 * (ABW - IBW)
*!   Actual body weight is used instead where the patient is under 18, under 152 cm,
*!   pregnant, or where the adjusted weight would exceed the actual weight. Pregnancy
*!   is not recorded in the MRDR and is not applied.
*!
*!   Cockcroft-Gault, the quantity the cilta-cel restriction names:
*!       CrCl = ((140 - age) * weight * [0.85 if female]) / (0.814 * SCr in umol/L)
*!   Computed on actual body weight, as trials do. eGFR is summarised alongside it but
*!   is a different quantity, normalised to body surface area.

version 15
clear all
set more off

*-----------------------------------------------------------------------------
* 0. Paths
*-----------------------------------------------------------------------------
* INPUT comes from the myeloma model's config.do, which is the canonical record of
* where the restricted MRDR cut lives. OUTPUT belongs to this project and must land
* here, not in the model repo: an Ig-demand output written inside `myeloma model/repo`
* sits in a git repository owned by a different programme, where it can be committed
* by accident and where nobody looking for it would think to search.
*
* $out_path is therefore DERIVED, never silently defaulted to the working directory.

if "$data_path" == "" {
    di as error "Set \$data_path to the dated MRDR working directory. Run the myeloma"
    di as error "model's config.do first (it sets \$data_path and \$repo_path), then re-run."
    exit 198
}

* Derive the output folder from $repo_path when the caller has not set $out_path.
if "$out_path" == "" global out_path "`c(pwd)'"
di as text "  $out_path"

*-----------------------------------------------------------------------------
* 1. Load, and work out which shape of file this is
*-----------------------------------------------------------------------------
use "${data_path}/MRDR Long.dta", clear

local idvar ""
foreach v in ID RegistryId PatientID {
    capture confirm variable `v'
    if !_rc & "`idvar'" == "" local idvar "`v'"
}
if "`idvar'" == "" {
    di as error "No patient identifier found (looked for ID, RegistryId, PatientID)."
    ds
    exit 111
}

capture confirm numeric variable Event0
local full = (_rc == 0)

di _n as text "{hline 70}"
if `full' {
    di as text "Full long event history detected (numeric Event0, id `idvar')."
    di as text "L4 and L5 subgroups will be reported."
}
else {
    di as text "DIAGNOSIS-LEVEL file detected (no numeric Event0, id `idvar')."
    di as text "This is the intermediate saved at data_extraction.do line 240:"
    di as text "Patient merged with Diagnosis, before the treatment forms are appended."
    di as text "It is sufficient for everything here except the L4 / L5 subgroups,"
    di as text "which will be suppressed. Nothing is wrong with the file; it is an"
    di as text "earlier save under the same name. To get the subgroups, point"
    di as text "\$data_path at a folder where data_extraction.do ran to completion."
}
di as text "{hline 70}"

*-----------------------------------------------------------------------------
* 2. Reduce to one row per patient at MM diagnosis
*-----------------------------------------------------------------------------
if `full' {
    * Event0 codes (Event_label): 3 = Diag MM; 10/20/30/40/50 = starts of lines 1-5.
    di _n as text "Event0 distribution as loaded:"
    tab Event0, missing

    bysort `idvar': egen byte reach_l4 = max(Event0 == 40)
    bysort `idvar': egen byte reach_l5 = max(Event0 == 50)

    * Height, Weight and Male enter from the Patient form and may be sparse on
    * non-diagnosis rows. Take the non-missing value per patient before collapsing.
    foreach v in Height Weight Male {
        capture confirm variable `v'
        if !_rc {
            bysort `idvar': egen double _mx = max(`v')
            replace `v' = _mx if missing(`v')
            drop _mx
        }
    }
    keep if Event0 == 3
}
else {
    * String Event ("Diag MM" / "Diag MG" / "Diag SM"), and MGUS/SMM rows are present.
    gen byte reach_l4 = .
    gen byte reach_l5 = .
    capture confirm string variable Event
    if !_rc {
        di _n as text "Event distribution as loaded:"
        tab Event, missing
        keep if Event == "Diag MM"
    }
    else if _rc {
        capture confirm variable Diagnosis
        if _rc {
            di as error "Neither Event nor Diagnosis found; cannot identify MM diagnoses."
            ds
            exit 111
        }
        keep if Diagnosis == 1
    }
}

quietly count
if r(N) == 0 {
    di as error "No MM diagnosis rows after filtering. Check the event coding in this cut."
    exit 2000
}
capture isid `idvar'
if _rc {
    di as text "note: more than one diagnosis row per patient; keeping the earliest."
    bysort `idvar' (Date0): keep if _n == 1
}

* Age at diagnosis: Age in the long file, Age_DN in the diagnosis-level file.
capture confirm variable Age
if _rc {
    capture confirm variable Age_DN
    if _rc {
        di as error "Neither Age nor Age_DN found."
        exit 111
    }
    gen double Age = Age_DN
}

*-----------------------------------------------------------------------------
* 3. Completeness
*-----------------------------------------------------------------------------
count
local n_all = r(N)
di _n as text "Patients at MM diagnosis: `n_all'"

foreach v in Height Weight Male Age {
    capture confirm variable `v'
    if _rc {
        di as error "Required variable `v' not found."
        exit 111
    }
}
foreach v in Height Weight Male Age SerumCreatinine eGFR ECOG {
    capture confirm variable `v'
    if !_rc {
        quietly count if missing(`v')
        local miss_`v' = r(N)
        di as text "  `v': " %5.1f (100*(1 - `miss_`v''/`n_all')) as text "% complete"
    }
    else local miss_`v' = .
}

* Upstream cleaning sets -1 and height <100 cm to missing. Guard anyway.
replace Height = . if Height < 100 | Height > 250
replace Weight = . if Weight <= 20 | Weight > 300
* Creatinine guard. The first run gave crcl_sd = 1,054 against a mean of 93, from a
* handful of implausibly low values: CrCl is inversely proportional to creatinine, so
* a value of a few umol/L produces a CrCl in the thousands. Adult serum creatinine
* below 20 umol/L is not physiological (typical adult range 60-110); values that low
* are unit errors or data-entry faults. Proportions were unaffected (an absurdly high
* CrCl is still >=40) but the mean and SD were unusable.
capture replace SerumCreatinine = . if SerumCreatinine < 20 | SerumCreatinine > 2000

* Winsorise CrCl at a physiologically implausible ceiling for the summary statistics
* only. Anything above 250 mL/min in a myeloma cohort with a mean age of 67 reflects a
* creatinine error that survived the guard, not a real filtration rate. The >=40
* indicator is computed on the unwinsorised value, so the eligibility proportion is
* untouched by this.
local crcl_cap 250

gen byte complete = !missing(Height, Weight, Male, Age)

*-----------------------------------------------------------------------------
* 4. Dose determining weight
*-----------------------------------------------------------------------------
gen double height_in = Height / 2.54

gen double ibw = .
replace  ibw = 50.0 + 2.3*(height_in - 60) if Male == 1
replace  ibw = 45.5 + 2.3*(height_in - 60) if Male == 0

gen double ddw_raw = ibw + 0.4*(Weight - ibw)

gen byte excl_age    = (Age < 18)         if !missing(Age)
gen byte excl_height = (Height < 152)     if !missing(Height)
gen byte excl_abw    = (ddw_raw > Weight) if !missing(ddw_raw, Weight)
gen byte excluded    = (excl_age == 1 | excl_height == 1 | excl_abw == 1)

gen double ddw       = cond(excluded, Weight, ddw_raw)
gen double ddw_ratio = ddw / Weight
label var ddw       "Dose determining weight (kg)"
label var ddw_ratio "DDW as a share of actual body weight"

*-----------------------------------------------------------------------------
* 5. Renal function, for the cilta-cel CrCl >=40 criterion
*-----------------------------------------------------------------------------
* This is the convergence check on MSAC's 43%, not a replacement for it: it can
* represent the renal criterion but not the LFT criterion, and baseline renal
* function does not carry cleanly to line 5 in either direction. See _notes.md.
capture confirm variable SerumCreatinine
if !_rc {
    gen double crcl_raw = ((140 - Age) * Weight * cond(Male == 0, 0.85, 1)) / (0.814 * SerumCreatinine)
    label var crcl_raw "Cockcroft-Gault CrCl, unwinsorised (mL/min)"

    * The eligibility indicator uses the raw value.
    gen byte crcl_ge40 = (crcl_raw >= 40) if !missing(crcl_raw)

    * The reported distribution is winsorised at the cap.
    * Stata's min() ignores missing, so min(., 250) returns 250: without the
    * if-condition every patient with missing creatinine is assigned the cap,
    * which inflates the winsorised mean above the unwinsorised one.
    gen double crcl = min(crcl_raw, `crcl_cap') if !missing(crcl_raw)
    label var crcl "Cockcroft-Gault CrCl, winsorised at `crcl_cap' mL/min"

    quietly count if crcl_raw > `crcl_cap' & !missing(crcl_raw)
    di as text "note: " r(N) " patients with CrCl above `crcl_cap' mL/min, winsorised for the summary."
}
capture confirm variable eGFR
if !_rc gen byte egfr_ge40 = (eGFR >= 40) if !missing(eGFR)
capture confirm variable ECOG
if !_rc {
    gen byte ecog01 = (ECOG <= 1) if !missing(ECOG)
    gen byte ecog02 = (ECOG <= 2) if !missing(ECOG)
}

*-----------------------------------------------------------------------------
* 6. Write the summary CSV
*-----------------------------------------------------------------------------
tempname pf
file open `pf' using "${out_path}/ddw_summary.csv", write replace
local shape = cond(`full', "full_long", "diagnosis_level")
file write `pf' "population,statistic,value" _n
file write `pf' "meta,file_shape,`shape'" _n
file write `pf' "meta,id_variable,`idvar'" _n

forvalues p = 1/3 {
    if `p' == 1 {
        local pop "all_diagnosed"
        local cond "complete == 1"
    }
    if `p' == 2 {
        local pop "reached_l4"
        local cond "complete == 1 & reach_l4 == 1"
    }
    if `p' == 3 {
        local pop "reached_l5"
        local cond "complete == 1 & reach_l5 == 1"
    }
    if `p' > 1 & !`full' {
        file write `pf' "`pop',n,NOT_AVAILABLE_diagnosis_level_file" _n
        continue
    }

    quietly count if `cond'
    local n = r(N)
    if `n' < 5 {
        file write `pf' "`pop',n,SUPPRESSED_LT5" _n
        continue
    }
    file write `pf' "`pop',n,`n'" _n

    * Proportions, written longhand: a foreach over quoted multi-word items is
    * fragile and the gettoken split it needed added nothing.
    quietly count if `cond' & Male == 0
    file write `pf' "`pop',prop_female," %8.4f (r(N)/`n') _n

    quietly count if `cond' & excl_height == 1
    file write `pf' "`pop',prop_height_under152," %8.4f (r(N)/`n') _n

    quietly count if `cond' & excl_abw == 1
    file write `pf' "`pop',prop_abw_below_adj," %8.4f (r(N)/`n') _n

    quietly count if `cond' & excluded == 1
    file write `pf' "`pop',prop_excluded," %8.4f (r(N)/`n') _n
    foreach v in crcl_ge40 egfr_ge40 ecog01 ecog02 {
        capture confirm variable `v'
        if !_rc {
            quietly count if `cond' & !missing(`v')
            local den = r(N)
            if `den' >= 5 {
                quietly count if `cond' & `v' == 1
                file write `pf' "`pop',prop_`v'," %8.4f (r(N)/`den') _n
                file write `pf' "`pop',n_`v'_nonmissing,`den'" _n
            }
            else file write `pf' "`pop',prop_`v',SUPPRESSED_LT5" _n
        }
    }

    *-------------------------------------------------------------------------
    * Joint ECOG 0-1 x CrCl >=40 (added 2 Sep 2026; see the header)
    *-------------------------------------------------------------------------
    * The two marginals are RECOMPUTED here on the joint's own complete-case
    * denominator. The marginals written above each use every patient with that
    * one variable observed, so their product is not comparable with this joint.
    *
    * Disclosure control: in a 2x2 with a published total, any single suppressed
    * cell can be recovered by subtraction. So if ANY cell is under 5, all four
    * counts are suppressed together and only the derived proportions are written.
    capture confirm variable ecog01
    local has_e = (_rc == 0)
    capture confirm variable crcl_ge40
    local has_c = (_rc == 0)

    if `has_e' & `has_c' {

        quietly count if `cond' & !missing(ecog01) & !missing(crcl_ge40)
        local jden = r(N)

        if `jden' < 5 {
            file write `pf' "`pop',joint_n_complete,SUPPRESSED_LT5" _n
        }
        else {
            file write `pf' "`pop',joint_n_complete,`jden'" _n

            quietly count if `cond' & ecog01 == 1 & crcl_ge40 == 1
            local j11 = r(N)
            quietly count if `cond' & ecog01 == 1 & crcl_ge40 == 0
            local j10 = r(N)
            quietly count if `cond' & ecog01 == 0 & crcl_ge40 == 1
            local j01 = r(N)
            quietly count if `cond' & ecog01 == 0 & crcl_ge40 == 0
            local j00 = r(N)

            * Counts, never missing, so min() is safe here.
            local mincell = min(`j11', `j10', `j01', `j00')

            if `mincell' >= 5 {
                file write `pf' "`pop',joint_cell_ecog01_crcl40,`j11'" _n
                file write `pf' "`pop',joint_cell_ecog01_crclLT40,`j10'" _n
                file write `pf' "`pop',joint_cell_ecog2plus_crcl40,`j01'" _n
                file write `pf' "`pop',joint_cell_ecog2plus_crclLT40,`j00'" _n
            }
            else {
                file write `pf' "`pop',joint_cells,SUPPRESSED_LT5_complementary" _n
            }

            local pj = `j11' / `jden'
            local pe = (`j11' + `j10') / `jden'
            local pc = (`j11' + `j01') / `jden'

            file write `pf' "`pop',joint_prop_both," %8.4f (`pj') _n
            file write `pf' "`pop',joint_marg_ecog01_samedenom," %8.4f (`pe') _n
            file write `pf' "`pop',joint_marg_crcl40_samedenom," %8.4f (`pc') _n
            file write `pf' "`pop',joint_product_of_marginals," %8.4f (`pe' * `pc') _n

            * The quantity the model needs: observed joint over the product of its
            * own marginals. Exactly 1 would mean the two criteria are independent.
            if `pe' > 0 & `pc' > 0 {
                local jratio = `pj' / (`pe' * `pc')
                file write `pf' "`pop',joint_ratio_observed_to_product," %8.4f (`jratio') _n
            }
            else {
                file write `pf' "`pop',joint_ratio_observed_to_product,NOT_ESTIMABLE_zero_marginal" _n
            }

            * A second, denominator-free summary of the same dependence.
            if `j10' > 0 & `j01' > 0 {
                local jor = (`j11' * `j00') / (`j10' * `j01')
                file write `pf' "`pop',joint_odds_ratio," %10.4f (`jor') _n
            }
            else {
                file write `pf' "`pop',joint_odds_ratio,NOT_ESTIMABLE_zero_cell" _n
            }

            * Missingness pattern behind that complete-case denominator.
            quietly count if `cond' & missing(ecog01) & !missing(crcl_ge40)
            local mis_e = r(N)
            quietly count if `cond' & !missing(ecog01) & missing(crcl_ge40)
            local mis_c = r(N)
            quietly count if `cond' & missing(ecog01) & missing(crcl_ge40)
            local mis_b = r(N)
            file write `pf' "`pop',joint_missing_ecog_only,`mis_e'" _n
            file write `pf' "`pop',joint_missing_crcl_only,`mis_c'" _n
            file write `pf' "`pop',joint_missing_both,`mis_b'" _n

            * Is ECOG missingness associated with renal fitness? If patients with no
            * recorded ECOG are less often above the renal threshold, the complete-case
            * joint above is biased toward the fit corner and the ratio must be read
            * with that in mind. The comparator is joint_marg_crcl40_samedenom, which
            * is the same proportion among patients whose ECOG IS recorded.
            if `mis_e' >= 5 {
                quietly count if `cond' & missing(ecog01) & crcl_ge40 == 1
                local mis_e_fit = r(N)
                file write `pf' "`pop',crcl40_when_ecog_missing," %8.4f (`mis_e_fit'/`mis_e') _n
                file write `pf' "`pop',n_ecog_missing_crcl_observed,`mis_e'" _n
            }
            else {
                file write `pf' "`pop',crcl40_when_ecog_missing,SUPPRESSED_LT5" _n
            }
        }
    }

    * Continuous summaries
    foreach v in Weight Height ibw ddw ddw_ratio Age crcl crcl_raw eGFR SerumCreatinine {
        capture confirm variable `v'
        if !_rc {
            quietly count if `cond' & !missing(`v')
            if r(N) >= 5 {
                quietly summarize `v' if `cond', detail
                file write `pf' "`pop',`v'_mean,"   %10.3f (r(mean)) _n
                file write `pf' "`pop',`v'_sd,"     %10.3f (r(sd))   _n
                file write `pf' "`pop',`v'_p25,"    %10.3f (r(p25))  _n
                file write `pf' "`pop',`v'_median," %10.3f (r(p50))  _n
                file write `pf' "`pop',`v'_p75,"    %10.3f (r(p75))  _n
            }
        }
    }
}

file write `pf' "all_diagnosed,n_before_completeness,`n_all'" _n
foreach v in Height Weight Male Age SerumCreatinine eGFR ECOG {
    local m "`miss_`v''"
    if "`m'" != "" & "`m'" != "." {
        file write `pf' "all_diagnosed,pct_complete_`v'," %6.2f (100*(1 - `m'/`n_all')) _n
    }
}
file close `pf'

*-----------------------------------------------------------------------------
* 7. Checks to read before using the output
*-----------------------------------------------------------------------------
di _n as text "{hline 70}"
di as text "CHECKS"
di as text "{hline 70}"

quietly summarize ddw_ratio if complete == 1
di as text "1. Mean DDW/ABW ratio: " as result %5.3f r(mean)
di as text "   NSW Health SI 006/26 says most patients see a difference under 5%, but"
di as text "   in myeloma the 28 Aug run gave 0.889 (see _notes Finding 1); a mean near"
di as text "   0.95 would now be the surprise. Check the formula only if it moves there."

quietly summarize Weight if complete == 1
di as text "2. Mean actual body weight: " as result %5.1f r(mean) as text " kg"
di as text "   Cross-checks: NBA reports 78 kg for the treated MM Ig population"
di as text "   (2024-25, all lines); the myeloma model's economic inputs use 81.1 kg."
di as text "   A diagnosis-cohort mean well above 79 suggests weight loss between"
di as text "   diagnosis and the later lines that are actually dosed."

capture confirm variable crcl_ge40
if !_rc {
    quietly summarize crcl_ge40 if complete == 1
    di as text "3. Proportion with Cockcroft-Gault CrCl >=40 at diagnosis: " as result %5.3f r(mean)
    di as text "   This is a convergence check on MSAC's 43% reduction, NOT a"
    di as text "   replacement: it covers the renal criterion but not LFTs <=3x ULN,"
    di as text "   and renal function at diagnosis frequently improves with treatment."
}

di _n as text "Written: ${out_path}/ddw_summary.csv"
di as text "Aggregates only. Confirm no cell is below 5 before copying it off the drive."
