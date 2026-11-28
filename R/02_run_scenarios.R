# R/02_run_scenarios.R
# Full simulation: 5 effect scenarios x 3 follow-up lengths x 2 frailty settings = 30 conditions,
# 2,000 trials each, 300 patients per arm. Takes roughly as long as the first run did.
# Run from the project folder: Rscript R/02_run_scenarios.R
# Output: results/scenarios.csv, results/sessionInfo.txt

source("R/win_ratio_core.R")

effects <- data.frame(scenario = c("null", "both", "death only", "hosp only", "opposite"),
                      hr_death = c(1.0, 0.7, 0.7, 1.0, 1.3),
                      hr_hosp  = c(1.0, 0.7, 1.0, 0.7, 0.7))
design <- merge(effects, expand.grid(min_follow = c(1, 2, 4), frailty_var = c(0, 1)))

set.seed(2027)
dir.create("results", showWarnings = FALSE)

results <- do.call(rbind, lapply(seq_len(nrow(design)), function(k) {
  d <- design[k, ]
  message(sprintf("[%2d/%d] %-10s follow-up %g yr, frailty %g",
                  k, nrow(design), d$scenario, d$min_follow, d$frailty_var))
  cbind(d[c("scenario", "min_follow", "frailty_var")],
        run_scenario(n_rep = 2000, n_per_arm = 300,
                     hr_death = d$hr_death, hr_hosp = d$hr_hosp,
                     min_follow = d$min_follow, frailty_var = d$frailty_var))
}))

write.csv(results, "results/scenarios.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
print(results[c("scenario", "min_follow", "frailty_var",
                "power_win_ratio", "power_first_event", "power_death", "geo_mean_win_ratio")])
cat("Saved results/scenarios.csv\n")
