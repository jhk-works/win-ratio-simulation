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
5. The same trial re-analyzed in SAS (PROC LIFETEST, PROC PHREG, and PROC SQL over all treated–control pairs): `sas/crosscheck.sas`. R reference values are in `results/crosscheck_R_values.csv`. [TODO: fill the SAS column and change this line to "gives the same ..." once it matches]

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

## Limitations
- Exponential event times with constant hazard ratios; one sample size (300 per arm); two outcomes.
- Hospitalization is the first hospitalization only; recurrent events are not used.
- The frailty scenarios use the same conditional hazard ratios, so their marginal effects are smaller. Their power is
  lower (`results/figS1_power_frailty.png`) and is not directly comparable with the independent scenarios.
- Figure 1 counts significance in either direction; see `results/table_opposite_direction.csv` for the opposite-effect scenario.
- No confidence interval for the win ratio is reported.

## Reproduce
Requires R (tested with R 4.5.3) and the packages `survival`, `ggplot2` and `BuyseTest`.
From the project folder:

```
Rscript R/01_tests.R          # checks, about 1-2 minutes
Rscript R/02_run_scenarios.R  # full simulation (seed 2027), writes results/scenarios.csv
Rscript R/03_figures.R        # figures and the direction table
Rscript R/04_crosscheck.R     # BuyseTest comparison; exports one trial for SAS
```

Then run `sas/crosscheck.sas` in SAS (set the path at the top).

## References
- Pocock SJ, et al. (2012). The win ratio: a new approach to the analysis of composite endpoints in clinical trials based on clinical priorities. *European Heart Journal* 33:176–182.
- Finkelstein DM, Schoenfeld DA (1999). Combining mortality and longitudinal measures in clinical trials. *Statistics in Medicine* 18:1341–1354.
- Oakes D (2016). On the win-ratio statistic in clinical trials with multiple types of event. *Biometrika* 103:742–745.

## Note on tools
The code and this README were drafted with an AI assistant. I chose the scenarios and comparisons, ran every script,
checked the results against theory and the `BuyseTest` package, and edited the code and text.
[TODO: adjust so it describes exactly what you did]

Author: Jihyun Kim, Department of Statistics, University of Georgia
