setwd("/Users/jihyunkim/Library/CloudStorage/OneDrive-UniversityofGeorgia/Internship_2027Summer/WinRatio_MiniProject/win-ratio-simulation")
# R/01_tests.R
# Quick checks before the full run (about 1-2 minutes).
# Run from the project folder: Rscript R/01_tests.R

source("R/win_ratio_core.R")

# 1. Toy example worked by hand: treated A, B; control C, D.
#   A: alive at 5, hospitalized at 4      B: died at 3, hospitalized at 1
#   C: died at 2, never hospitalized      D: alive at 5, hospitalized at 3
#   A-C: C dies first -> win.   A-D: death undecided; D hospitalized first -> win.
#   B-C: C dies first -> win.   B-D: B dies first -> loss.
toy <- data.frame(trt = c(1L, 1L, 0L, 0L),
                  y_death = c(5, 3, 2, 5), d_death = c(0L, 1L, 1L, 0L),
                  y_hosp  = c(4, 1, 2, 3), d_hosp  = c(1L, 1L, 0L, 1L))
wr <- win_ratio(toy)
stopifnot(wr$wins == 3, wr$losses == 1, wr$ties == 0,
          isTRUE(all.equal(wr$T_stat, 2)), isTRUE(all.equal(wr$V, 20 / 3)))
cat("1. Toy example: OK\n")

# 2. Null scenario: every rejection rate should be near 0.05.
#    With 500 replicates the Monte Carlo SE is about 0.01, so allow +/- 0.03.
set.seed(1)
null <- run_scenario(n_rep = 500, n_per_arm = 300, hr_death = 1, hr_hosp = 1)
print(null[c("power_win_ratio", "power_first_event", "power_death", "geo_mean_win_ratio")])
stopifnot(abs(null$power_win_ratio   - 0.05) < 0.03,
          abs(null$power_first_event - 0.05) < 0.03,
          abs(null$power_death       - 0.05) < 0.03)
cat("2. Null scenario: OK\n")

# 3. Theory check: with exponential times and the same hazard ratio on both outcomes,
#    the win ratio estimates 1 / HR. For HR = 0.7 that is 1.43.
set.seed(2)
both <- run_scenario(n_rep = 200, n_per_arm = 300, hr_death = 0.7, hr_hosp = 0.7)
cat(sprintf("3. Geometric mean win ratio %.3f (theory 1/0.7 = %.3f)\n",
            both$geo_mean_win_ratio, 1 / 0.7))
stopifnot(abs(both$geo_mean_win_ratio - 1 / 0.7) < 0.05)
cat("All checks passed.\n")
