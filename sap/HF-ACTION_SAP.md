# Statistical analysis plan: win ratio re-analysis of an HF-ACTION subgroup

Version 1.0, December 2026. Secondary analysis of public data. This plan was written alongside the
analysis, not registered in advance, so it documents the choices made rather than protecting against them.

## 1. Background and objective
HF-ACTION (NCT00047437; O'Connor et al., JAMA 2009) randomized 2,331 outpatients with heart failure and
reduced ejection fraction to usual care plus aerobic exercise training or usual care alone. The primary
endpoint, time to all-cause death or all-cause hospitalization, gave HR 0.93 (95% CI 0.84–1.02; p = 0.13);
the prespecified covariate-adjusted analysis gave HR 0.89 (0.81–0.99; p = 0.03).

The simulation study in this repository found that (a) the win ratio gains power over time to first event
when the treatment effect is larger on death than on hospitalization, and (b) when effects on the two
components agree, the win ratio is stable across follow-up lengths, while it changes when they disagree.
**Objective:** apply the win ratio to real trial data, and check whether these two findings appear there.

## 2. Data
The public subgroup in the CRAN package `WR` (`hfaction_cpx9`): 426 non-ischemic patients with baseline
cardiopulmonary exercise test duration ≤ 9 minutes (221 usual care, 205 exercise training), with all
hospitalizations, death, and an age indicator (≥ 60 years). No other covariates are available in this file.
The full trial data are available only by application to NHLBI BioLINCC. **This is a post hoc subgroup and
the results are not an evaluation of the trial.**

## 3. Estimand (ICH E9(R1))
| Attribute | Definition |
|---|---|
| Population | Non-ischemic HFrEF outpatients with baseline exercise test ≤ 9 minutes, as randomized |
| Treatment | Usual care plus exercise training vs. usual care alone, as assigned |
| Variable | Hierarchical composite: all-cause death (priority 1), then first all-cause hospitalization (priority 2), each compared over the follow-up the two patients share |
| Intercurrent events | *Death*: part of the variable (composite strategy); a death outranks any hospitalization. *Low adherence to exercise* (median 74 min/week at months 10–12 in the whole trial vs. a 120 min/week target): treatment policy, so outcomes are used regardless of adherence. *Loss to follow-up*: handled as censoring, assumed non-informative |
| Population-level summary | Win ratio (probability treatment wins / probability it loses), with win odds and net benefit as secondary summaries |

The win ratio depends on the follow-up distribution (Oakes 2016), so it is reported together with the
follow-up actually observed and with each component analyzed separately.

## 4. Analyses
**Primary.** Standard (Pocock) win ratio, stratified by age (≥ 60 vs. < 60) with strata weighted by their
share of patients (Dong et al. 2018); 95% CI and two-sided Wald test from the U-statistic variance of the
win and loss probabilities (delta method on the log scale). Alpha 0.05.

**Supportive.**
1. Unstratified win ratio with the Finkelstein–Schoenfeld permutation test (as in the simulation).
2. Time to first event (death or hospitalization): Cox HR with 95% CI, log-rank test.
3. Each component: Cox HR for death; cause-specific Cox HR for first hospitalization.

**Sensitivity.**
1. *Recurrent hospitalizations*: last-event-assisted win ratio (Mao, Kim & Li 2022), which compares
   patients who both survive the shared follow-up on the number of hospitalizations, then on the timing
   of the last one.
2. *Follow-up length*: administrative censoring at 1, 2 and 3 years, and full follow-up; primary analysis
   repeated, with the share of pairs decided on death. This links directly to finding (b).
3. *Ties*: win odds, which counts each tied pair as half a win.

## 5. Validation
Our own code (`R/win_ratio_core.R`, `R/05_hfaction.R`) is checked against the results printed in the `WR`
package vignette for the same data (standard and last-event-assisted win ratio, stratified by age).

## 6. Not done here
- No covariate adjustment beyond age (the public file has no other covariates; `WR::non_ischemic` has
  covariates but only first hospitalization, for a slightly different subgroup).
- No multiplicity adjustment: everything other than the primary analysis is descriptive.
