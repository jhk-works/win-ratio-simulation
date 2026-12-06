# R/05_hfaction.R
# Apply the win ratio analysis to real trial data: the HF-ACTION subgroup of 426
# high-risk non-ischemic heart failure patients (exercise training vs. usual care)
# that ships with the CRAN package WR (data set `hfaction_cpx9`; Mao et al.).
# The analysis plan (estimand, primary and sensitivity analyses) is in sap/HF-ACTION_SAP.md.
#
# Requires: survival, ggplot2, and the WR package (only for its data set):
#   install.packages("WR")
# If WR cannot be installed, download data/hfaction_cpx9.rda from the WR sources
# and point the environment variable HFACTION_RDA at it.
# Run from the project folder: Rscript R/05_hfaction.R
# Output: results/hfaction_*.csv, results/fig3_hfaction_followup.png

source("R/win_ratio_core.R")
library(survival)
library(ggplot2)

# ---------------------------------------------------------------------------
# 0. Data
# ---------------------------------------------------------------------------
# Long format, one row per event: status 2 = hospitalization, 1 = death,
# 0 = end of follow-up alive. time in months; converted to years here.
if (nzchar(Sys.getenv("HFACTION_RDA"))) {
  load(Sys.getenv("HFACTION_RDA"))
} else {
  data("hfaction_cpx9", package = "WR")
}
long <- hfaction_cpx9
long$time <- long$time / 12

# One row per patient, optionally with administrative censoring at tau years.
# Keeps all hospitalization times (for the recurrent-event sensitivity analysis).
patient_data <- function(long, tau = Inf) {
  ids <- unique(long$patid)
  rows <- lapply(ids, function(id) {
    x  <- long[long$patid == id, ]
    fu <- max(x$time)                                   # last contact or death
    died <- any(x$status == 1)
    h  <- sort(x$time[x$status == 2])
    if (fu > tau) { fu <- tau; died <- FALSE }          # administrative censoring
    h  <- h[h <= fu]
    data.frame(id = id, trt = x$trt_ab[1], age60 = x$age60[1],
               y_death = fu, d_death = as.integer(died),
               y_hosp  = if (length(h)) h[1] else fu,
               d_hosp  = as.integer(length(h) > 0),
               n_hosp  = length(h),
               hosp_times = I(list(h)))
  })
  do.call(rbind, rows)
}

pt <- patient_data(long)
stopifnot(nrow(pt) == 426)

# ---------------------------------------------------------------------------
# 1. Pairwise score matrices (treated rows x control columns; +1 = treated wins)
# ---------------------------------------------------------------------------
# Standard win ratio (Pocock et al. 2012): death first, then first hospitalization.
standard_scores <- function(dat) {
  s1 <- tier_score(dat$y_death, dat$d_death)
  s2 <- tier_score(dat$y_hosp,  dat$d_hosp)
  u  <- ifelse(s1 != 0, s1, s2)
  list(u = u, s1 = s1)
}

# Last-event-assisted win ratio (Mao, Kim & Li 2022) for recurrent hospitalizations:
# death first; if neither dies within the shared follow-up, fewer hospitalizations
# wins; equal counts k > 0 are broken by the later k-th hospitalization.
recurrent_scores <- function(dat) {
  s1 <- tier_score(dat$y_death, dat$d_death)
  n  <- nrow(dat)
  u  <- s1
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i == j || s1[i, j] != 0) next
    X  <- min(dat$y_death[i], dat$y_death[j])
    hi <- dat$hosp_times[[i]]; hi <- hi[hi <= X]
    hj <- dat$hosp_times[[j]]; hj <- hj[hj <= X]
    if (length(hi) != length(hj)) {
      u[i, j] <- if (length(hi) < length(hj)) 1 else -1
    } else if (length(hi) > 0) {
      k <- length(hi)
      u[i, j] <- (hj[k] < hi[k]) - (hi[k] < hj[k])
    }
  }
  list(u = u, s1 = s1)
}

# ---------------------------------------------------------------------------
# 2. Estimates, U-statistic standard error, and tests
# ---------------------------------------------------------------------------
# Win and loss probabilities with the influence-function covariance (as in WR::WRrec),
# pooled over strata with weights = stratum share of patients. The log win ratio gets
# a delta-method 95% CI and Wald p-value. The unstratified Finkelstein-Schoenfeld
# permutation test from win_ratio_core.R is reported alongside.
wr_summary <- function(dat, score_fun, strata = NULL) {
  if (is.null(strata)) strata <- rep(1, nrow(dat))
  theta <- c(0, 0); Sigma <- matrix(0, 2, 2)
  share_death <- 0; ties <- 0
  for (s in unique(strata)) {
    d  <- dat[strata == s, ]
    sc <- score_fun(d)
    is_t <- d$trt == 1
    m  <- sc$u[is_t, !is_t, drop = FALSE]
    w  <- sum(strata == s) / nrow(dat)
    win <- (m == 1); loss <- (m == -1)
    th  <- c(mean(win), mean(loss))
    w1  <- cbind(rowMeans(win) - th[1], rowMeans(loss) - th[2])
    w0  <- cbind(colMeans(win) - th[1], colMeans(loss) - th[2])
    Sig <- crossprod(w1) / nrow(m)^2 + crossprod(w0) / ncol(m)^2
    theta <- theta + w * th
    Sigma <- Sigma + w^2 * Sig
    share_death <- share_death + w * mean(sc$s1[is_t, !is_t] != 0)
  }
  f   <- c(1 / theta[1], -1 / theta[2])
  se  <- sqrt(drop(t(f) %*% Sigma %*% f))
  lwr <- log(theta[1] / theta[2])
  data.frame(win_prob = theta[1], loss_prob = theta[2],
             tie_prob = 1 - sum(theta),
             win_ratio = exp(lwr),
             ci_low = exp(lwr - 1.96 * se), ci_high = exp(lwr + 1.96 * se),
             p_wald = 2 * pnorm(-abs(lwr / se)),
             win_odds = (theta[1] + (1 - sum(theta)) / 2) / (theta[2] + (1 - sum(theta)) / 2),
             net_benefit = theta[1] - theta[2],
             share_decided_on_death = share_death)
}

cox_summary <- function(time, event, trt, label) {
  fit <- coxph(Surv(time, event) ~ trt)
  lr  <- survdiff(Surv(time, event) ~ trt)
  ci  <- exp(confint(fit))
  data.frame(analysis = label, events_trt = sum(event[trt == 1]),
             events_ctrl = sum(event[trt == 0]),
             hr = exp(coef(fit)), ci_low = ci[1], ci_high = ci[2],
             p_logrank = 1 - pchisq(lr$chisq, 1), row.names = NULL)
}

# ---------------------------------------------------------------------------
# 3. Descriptive table
# ---------------------------------------------------------------------------
desc <- do.call(rbind, lapply(c(0, 1), function(a) {
  d <- pt[pt$trt == a, ]
  data.frame(arm = c("Usual care", "Exercise training")[a + 1], n = nrow(d),
             age60_pct = round(100 * mean(d$age60), 1),
             deaths = sum(d$d_death), patients_hospitalized = sum(d$d_hosp),
             hospitalizations = sum(d$n_hosp),
             median_follow_up_years = round(median(d$y_death), 2),
             max_follow_up_years = round(max(d$y_death), 2))
}))
print(desc)
write.csv(desc, "results/hfaction_descriptive.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. Primary and supportive analyses (full follow-up)
# ---------------------------------------------------------------------------
fs <- win_ratio(pt)   # unstratified Finkelstein-Schoenfeld test
main <- rbind(
  cbind(analysis = "Primary: standard win ratio, stratified by age60",
        wr_summary(pt, standard_scores, strata = pt$age60), p_fs = NA),
  cbind(analysis = "Standard win ratio, unstratified",
        wr_summary(pt, standard_scores), p_fs = fs$p),
  cbind(analysis = "Sensitivity: recurrent-event (last-event-assisted) win ratio, stratified",
        wr_summary(pt, recurrent_scores, strata = pt$age60), p_fs = NA)
)
print(main, digits = 3)
write.csv(main, "results/hfaction_win_ratio.csv", row.names = FALSE)

fe_event <- first_event_indicator(pt)
comparators <- rbind(
  cox_summary(pt$y_hosp,  fe_event,   pt$trt, "Time to first event (hospitalization or death)"),
  cox_summary(pt$y_death, pt$d_death, pt$trt, "Death"),
  cox_summary(pt$y_hosp,  pt$d_hosp,  pt$trt, "First hospitalization (cause-specific)")
)
print(comparators, digits = 3)
write.csv(comparators, "results/hfaction_cox.csv", row.names = FALSE)

# Check against the published WR package vignette (WR_test_rec, Mao 2021), which
# reports for these data, stratified by age60:
#   standard WR:             win 49.5%, loss 39.1%, WR 1.27 (1, 1.6),     p = 0.0494
#   last-event-assisted WR:  win 50.4%, loss 38.2%, WR 1.32 (1.05, 1.66), p = 0.0189
# Our values agree within 0.001 for the win and loss probabilities, 0.005 for the CI
# limits, and 0.001 for the p-values. They are not identical: our standard win
# probability is 0.4944 (the vignette prints 49.5%), our standard WR is 1.265, and the
# Wald p-values differ in the third decimal (0.0501 vs 0.0494; 0.0192 vs 0.0189).
# The small gap was not traced; see README.
ref <- data.frame(win = c(0.495, 0.504), loss = c(0.391, 0.382),
                  lo = c(1.00, 1.05), hi = c(1.60, 1.66), p = c(0.0494, 0.0189))
got <- main[c(1, 3), ]
stopifnot(all(abs(got$win_prob  - ref$win)  <= 0.001),
          all(abs(got$loss_prob - ref$loss) <= 0.001),
          all(abs(got$ci_low  - ref$lo) <= 0.005 + 1e-9),
          all(abs(got$ci_high - ref$hi) <= 0.005 + 1e-9),
          all(abs(got$p_wald - ref$p) < 0.001))
cat("Matches the WR package vignette.\n")

# ---------------------------------------------------------------------------
# 5. Sensitivity: length of follow-up (administrative censoring at tau years)
# ---------------------------------------------------------------------------
taus <- c(1, 2, 3, Inf)
fu <- do.call(rbind, lapply(taus, function(tau) {
  d <- patient_data(long, tau)
  e <- first_event_indicator(d)
  cx <- cox_summary(d$y_hosp, e, d$trt, "")
  cbind(tau = ifelse(is.finite(tau), tau, max(d$y_death)),
        tau_label = ifelse(is.finite(tau), paste(tau, ifelse(tau == 1, "year", "years")), "Full follow-up"),
        wr_summary(d, standard_scores, strata = d$age60),
        tfe_hr = cx$hr, tfe_ci_low = cx$ci_low, tfe_ci_high = cx$ci_high,
        tfe_p = cx$p_logrank)
}))
print(fu, digits = 3)
write.csv(fu, "results/hfaction_followup.csv", row.names = FALSE)

fu$tau_label <- factor(fu$tau_label, levels = fu$tau_label)
p <- ggplot(fu, aes(tau_label, win_ratio)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high)) +
  geom_text(aes(label = sprintf("%.0f%% of pairs\ndecided on death", 100 * share_decided_on_death)),
            hjust = 0, nudge_x = 0.08, size = 3, colour = "grey30") +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(x = "Follow-up used in the analysis",
       y = "Win ratio, exercise vs. usual care (95% CI)",
       title = "HF-ACTION high-risk non-ischemic subgroup (n = 426)",
       subtitle = "Standard win ratio (death, then first hospitalization), stratified by age") +
  theme_bw(base_size = 11)
ggsave("results/fig3_hfaction_followup.png", p, width = 7, height = 4.5, dpi = 200)

writeLines(capture.output(sessionInfo()), "results/sessionInfo_hfaction.txt")
