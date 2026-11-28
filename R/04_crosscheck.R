# R/04_crosscheck.R
# Validate win_ratio() against the BuyseTest package on one simulated trial,
# and export that trial for the SAS cross-check (sas/crosscheck.sas).
# Requires BuyseTest: install.packages("BuyseTest")
# Run from the project folder: Rscript R/04_crosscheck.R
# Output: results/one_trial.csv, results/crosscheck_R_values.csv

source("R/win_ratio_core.R")
library(BuyseTest)

set.seed(11)
dat  <- simulate_trial(n_per_arm = 300, hr_death = 0.7, hr_hosp = 0.7)
mine <- win_ratio(dat)

# ---- 1. BuyseTest: the "Gehan" scoring rule is the classical unmatched win ratio
#         (a censored pair is undecided on that outcome and moves to the next one).
dat$arm <- factor(dat$trt, levels = c(0, 1), labels = c("control", "treatment"))
bt <- BuyseTest(arm ~ tte(y_death, status = d_death) + tte(y_hosp, status = d_hosp),
                data = dat, scoring.rule = "Gehan", method.inference = "none", trace = 0)
bt_wr <- tail(coef(bt, statistic = "winRatio"), 1)
bt_nb <- tail(coef(bt, statistic = "netBenefit"), 1)

cat(sprintf("Win ratio    : mine %.6f   BuyseTest %.6f\n", mine$win_ratio, bt_wr))
cat(sprintf("Net benefit  : mine %.6f   BuyseTest %.6f\n", mine$net_benefit, bt_nb))
# If BuyseTest gives the reciprocal (about 1 / mine), it treated the arms the other way round:
# swap the factor levels above and run again.
stopifnot(isTRUE(all.equal(unname(bt_wr), mine$win_ratio, tolerance = 1e-8)),
          isTRUE(all.equal(unname(bt_nb), mine$net_benefit, tolerance = 1e-8)))
cat("BuyseTest agrees.\n")

# ---- 2. Reference values for the SAS cross-check
first_event <- first_event_indicator(dat)
lr_death <- survival::survdiff(survival::Surv(y_death, d_death) ~ trt, data = dat)
lr_first <- survival::survdiff(survival::Surv(dat$y_hosp, first_event) ~ dat$trt)
cox      <- survival::coxph(survival::Surv(y_death, d_death) ~ trt, data = dat)  # Efron ties

ref <- data.frame(
  quantity = c("wins", "losses", "ties", "win ratio",
               "log-rank chi-square, death", "log-rank chi-square, first event",
               "Cox hazard ratio, death (treatment vs. control)"),
  R = c(mine$wins, mine$losses, mine$ties, mine$win_ratio,
        lr_death$chisq, lr_first$chisq, exp(unname(coef(cox)))),
  SAS = NA)
dir.create("results", showWarnings = FALSE)
write.csv(dat[c("id", "trt", "y_death", "d_death", "y_hosp", "d_hosp")],
          "results/one_trial.csv", row.names = FALSE)
write.csv(ref, "results/crosscheck_R_values.csv", row.names = FALSE)
print(ref)
cat("Saved results/one_trial.csv and results/crosscheck_R_values.csv.\n",
    "Fill the SAS column after running sas/crosscheck.sas.\n")
