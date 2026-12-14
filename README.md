# When does the win ratio help? A simulation study of a hierarchical composite endpoint

**Question.** In a two-arm trial whose primary endpoint ranks death above hospitalization, when does the win ratio
have more power than the conventional time-to-first-event analysis, and how does the win ratio itself change with the
length of follow-up?

## Design

| Setting | Values |
|---|---|
| Trial | 2 arms, 300 patients per arm, 2,000 simulated trials per condition |
| Outcomes | Time to death (priority 1), time to first hospitalization (priority 2); exponential, control rates 0.10 and 0.30 per year |
| Censoring | Uniform entry over 1 year; minimum follow-up 1, 2 or 4 years |
| Correlation | Shared gamma frailty with variance 0 (independent) or 1 |
| Treatment effects (HR death, HR hospitalization) | No effect (1, 1); both (0.7, 0.7); death only (0.7, 1); hospitalization only (1, 0.7); opposite directions (1.3, 0.7) |
| Methods compared | Win ratio with the Finkelstein–Schoenfeld test; log-rank test for time to first event; log-rank test for death alone |

30 conditions in total (5 effects x 3 follow-up lengths x 2 frailty settings). Two-sided alpha = 0.05.
Each significant result is also recorded by direction (favoring treatment or control).

## Validation
1. A four-patient example worked by hand (`R/01_tests.R`).
2. Under no effect, every method rejects in 4.5–5.6% of trials (Monte Carlo 95% range 4.0–6.0%).
3. With the same hazard ratio of 0.7 on both outcomes, the win ratio averages 1.43 = 1/0.7 at every follow-up length, as theory predicts for exponential times.
4. Identical win ratio and net benefit to the `BuyseTest` package (Gehan scoring) on one simulated trial (`R/04_crosscheck.R`).
5. SAS re-analysis of the same trial (PROC LIFETEST, PROC PHREG, and PROC SQL over all treated–control pairs): `sas/crosscheck.sas`. The SAS output (SAS OnDemand for Academics, December 2026) matches R to the printed precision; both sets of values are in `results/crosscheck_R_values.csv`.

## Results

![Power by scenario and method](results/fig1_power.png)

![Win ratio by follow-up](results/fig2_win_ratio_by_followup.png)

Full numbers: `results/scenarios.csv`. Direction of significant results when the effects disagree:
`results/table_opposite_direction.csv`. Correlated outcomes (frailty variance 1): `results/figS1_power_frailty.png`.

## Findings
Numbers below are for independent outcomes (frailty variance 0).

1. **Same effect on both outcomes: the two methods are close.** With HR 0.7 for death and hospitalization, the win
   ratio rejected in 74%, 89% and 96% of trials at 1, 2 and 4 years of minimum follow-up, and time to first event in
   77%, 91% and 97%.
2. **The win ratio gains when the effect is on death, and loses when it is on hospitalization.** With an effect on
   death only, the win ratio had more power than time to first event (25% vs. 11% at 2 years; 49% vs. 14% at 4 years),
   though less than the death log-rank test alone (49%, 70%). With an effect on hospitalization only, it had less power
   (40% vs. 66% at 2 years; 28% vs. 79% at 4 years). The gap grows with follow-up because more pairs are decided on
   death, where the arms do not differ: 23%, 37% and 58% of pairs at 1, 2 and 4 years.
3. **When the effects point in opposite directions, time to first event can call a harmful drug beneficial.** With
   death HR 1.3 and hospitalization HR 0.7, time to first event was significant in favor of treatment in 24%, 34% and
   45% of trials, while the death log-rank test was significant against it in 24%, 36% and 54%.
4. **In the same scenario, the direction of the win ratio depends on follow-up.** Its geometric mean moved from 1.10
   (1 year) to 1.04 (2 years) to 0.95 (4 years). Significant win ratios favored treatment at 1 year (10.0% of trials
   vs. 0.4% favoring control) and control at 4 years (8.3% vs. 0.7%). When effects differ across outcomes, the win
   ratio describes the trial's follow-up as much as the drug, so it should be reported with the planned follow-up and
   with each component analyzed separately.

## Application to real trial data: HF-ACTION

The same methods applied to a public subgroup of the HF-ACTION trial (exercise training vs. usual care in
heart failure; O'Connor et al., JAMA 2009): 426 high-risk non-ischemic patients, shipped with the CRAN
package `WR`. The estimand, primary analysis and sensitivity analyses are written out in
[`sap/HF-ACTION_SAP.md`](sap/HF-ACTION_SAP.md). This is a post hoc subgroup of a finished trial, used to
show the methods on real data, not a new evaluation of exercise training.

| Analysis | Estimate (95% CI) | p |
|---|---|---|
| Win ratio, death then first hospitalization, stratified by age (primary) | 1.26 (1.00, 1.60) | 0.050 |
| Win ratio, recurrent hospitalizations (last-event-assisted) | 1.32 (1.05, 1.66) | 0.019 |
| Time to first event, Cox HR | 0.84 (0.67, 1.04) | 0.11 (log-rank) |
| Death, Cox HR | 0.67 (0.44, 1.02) | 0.060 |
| First hospitalization, cause-specific Cox HR | 0.83 (0.66, 1.03) | 0.095 |

![HF-ACTION win ratio by follow-up](results/fig3_hfaction_followup.png)

What the real data show, in terms of the simulation findings:
1. **The effect was larger on death (HR 0.67) than on hospitalization (HR 0.83), and the win ratio gave the
   smaller p-value (0.050 vs. 0.11 for time to first event).** This is the pattern of finding 2, where an
   effect concentrated on death favors the win ratio.
2. **Both components pointed the same way, and the win ratio barely moved with follow-up:** 1.27, 1.29,
   1.26 and 1.26 when follow-up was cut at 1, 2 and 3 years and at full follow-up, even though the share of
   pairs decided on death rose from 13% to 31%. This is the stable case of findings 1 and 4; the
   simulation shows the drift appears only when the components disagree.
3. **Using every hospitalization rather than the first** moved the estimate from 1.26 to 1.32 and the
   p-value from 0.050 to 0.019, so with this sample size the choice of win function decides whether the
   result crosses 0.05. That choice belongs in the analysis plan before the data are seen.

**Interpretation.** In this high-risk subgroup, a patient given exercise training was more likely to have
the better outcome than a patient on usual care: 49% of treated–control pairs favored exercise and 39%
favored usual care (win ratio 1.26). The lower limit of the confidence interval sits at 1.00, so the data
are compatible with anything from no benefit to a moderate one. The direction agrees with the whole
trial (HR 0.93 for the primary endpoint, 0.89 after covariate adjustment), but a post hoc subgroup of 426
patients cannot confirm a benefit on its own.

For trial design, three lessons carry over from the simulation to real data:
- When a treatment is expected to act mainly on mortality, the win ratio can detect an effect that time to
  first event dilutes, because time to first event is driven by the more frequent hospitalizations.
- The win function (first hospitalization vs. all hospitalizations) and the follow-up length must be fixed
  in the analysis plan, since either can move a borderline result across 0.05.
- The win ratio should be reported with each component (death and hospitalization) so readers can see
  which outcome drives it.

Validation: win and loss probabilities, CIs and p-values agree with those printed in the `WR` package
vignette for the same data to within 0.001 (probabilities, p-values) and 0.005 (CI limits). The values are
not identical (for example p = 0.0501 here vs. 0.0494 in the vignette); the source of that small gap was not
traced. Full numbers: `results/hfaction_*.csv`. Run with `Rscript R/05_hfaction.R` (needs the `WR` package
for the data).

## Limitations
- Exponential event times with constant hazard ratios; one sample size (300 per arm); two outcomes.
- In the simulation, hospitalization is the first hospitalization only; recurrent events are used only in the HF-ACTION
  re-analysis.
- The frailty scenarios use the same conditional hazard ratios, so their marginal effects are smaller. Their power is
  lower (`results/figS1_power_frailty.png`) and is not directly comparable with the independent scenarios.
- Figure 1 counts significance in either direction; see `results/table_opposite_direction.csv` for the opposite-effect scenario.
- No confidence interval for the win ratio is reported.

## Reproduce
Requires R (tested with R 4.5.3) and the packages `survival`, `ggplot2` and `BuyseTest` (plus `WR` for the HF-ACTION data; that script was run with R 4.3.3).
From the project folder:

```
Rscript R/01_tests.R          # checks, about 1-2 minutes
Rscript R/02_run_scenarios.R  # full simulation (seed 2027), writes results/scenarios.csv
Rscript R/03_figures.R        # figures and the direction table
Rscript R/04_crosscheck.R     # BuyseTest comparison; exports one trial for SAS
Rscript R/05_hfaction.R       # HF-ACTION re-analysis (needs the WR package for its data)
```

Then run `sas/crosscheck.sas` in SAS (set the path at the top).

## References
- Pocock SJ, et al. (2012). The win ratio: a new approach to the analysis of composite endpoints in clinical trials based on clinical priorities. *European Heart Journal* 33:176–182.
- Finkelstein DM, Schoenfeld DA (1999). Combining mortality and longitudinal measures in clinical trials. *Statistics in Medicine* 18:1341–1354.
- O'Connor CM, et al. (2009). Efficacy and safety of exercise training in patients with chronic heart failure: HF-ACTION randomized controlled trial. *JAMA* 301:1439–1450.
- Mao L, Kim K, Li Y (2022). On recurrent-event win ratio. *Statistical Methods in Medical Research*.
- Dong G, et al. (2018). The stratified win ratio. *Journal of Biopharmaceutical Statistics* 28:778–796.
- Oakes D (2016). On the win-ratio statistic in clinical trials with multiple types of event. *Biometrika* 103:742–745.

Author: Jihyun Kim, Department of Statistics, University of Georgia
