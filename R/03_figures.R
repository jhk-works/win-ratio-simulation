# R/03_figures.R
# Figures and the direction table from results/scenarios.csv.
# Requires ggplot2: install.packages("ggplot2")
# Run from the project folder: Rscript R/03_figures.R
# Output: results/fig1_power.png, results/fig2_win_ratio_by_followup.png,
#         results/figS1_power_frailty.png, results/table_opposite_direction.csv

library(ggplot2)
res <- read.csv("results/scenarios.csv")

# ---- Table: which way do the significant results point when death and hospitalization disagree?
opp <- subset(res, scenario == "opposite")
tab <- data.frame(min_follow = opp$min_follow, frailty_var = opp$frailty_var,
                  win_ratio_favors_trt    = opp$wr_reject_trt,
                  win_ratio_favors_ctrl   = opp$wr_reject_ctrl,
                  first_event_favors_trt  = opp$fe_reject_trt,
                  first_event_favors_ctrl = opp$fe_reject_ctrl,
                  death_favors_trt        = opp$de_reject_trt,
                  death_favors_ctrl       = opp$de_reject_ctrl,
                  geo_mean_win_ratio      = round(opp$geo_mean_win_ratio, 3))
write.csv(tab, "results/table_opposite_direction.csv", row.names = FALSE)
print(tab)

# ---- Labels for plotting
scenario_labels <- c("null" = "No effect", "both" = "Both outcomes",
                     "death only" = "Death only", "hosp only" = "Hospitalization only",
                     "opposite" = "Death up,\nhospitalization down")
res$scenario  <- factor(scenario_labels[res$scenario], levels = scenario_labels)
res$follow_up <- factor(paste0("Minimum follow-up ", res$min_follow, " yr"),
                        levels = paste0("Minimum follow-up ", c(1, 2, 4), " yr"))

keep <- c("scenario", "follow_up", "min_follow", "frailty_var")
long <- rbind(
  data.frame(res[keep], method = "Win ratio",             power = res$power_win_ratio),
  data.frame(res[keep], method = "Time to first event",   power = res$power_first_event),
  data.frame(res[keep], method = "Death only (log-rank)", power = res$power_death))
long$method <- factor(long$method, levels = c("Win ratio", "Time to first event", "Death only (log-rank)"))

power_plot <- function(frailty) {
  ggplot(subset(long, frailty_var == frailty), aes(x = scenario, y = power, fill = method)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_hline(yintercept = 0.05, linetype = "dashed") +
    facet_wrap(~ follow_up, ncol = 1) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "Share of 2,000 trials with p < 0.05 (either direction)", fill = NULL) +
    theme_bw(base_size = 11) + theme(legend.position = "top")
}
ggsave("results/fig1_power.png",          power_plot(0), width = 8, height = 8, dpi = 200)
ggsave("results/figS1_power_frailty.png", power_plot(1), width = 8, height = 8, dpi = 200)

# ---- Figure 2: the win ratio estimate changes with follow-up when the effects differ by outcome
fig2 <- ggplot(subset(res, frailty_var == 0),
               aes(x = min_follow, y = geo_mean_win_ratio, colour = scenario)) +
  geom_line() + geom_point() +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_x_continuous(breaks = c(1, 2, 4)) +
  labs(x = "Minimum follow-up (years)", y = "Win ratio (geometric mean over 2,000 trials)",
       colour = NULL) +
  theme_bw(base_size = 11)
ggsave("results/fig2_win_ratio_by_followup.png", fig2, width = 7, height = 4.5, dpi = 200)

cat("Saved figures and table to results/\n")
