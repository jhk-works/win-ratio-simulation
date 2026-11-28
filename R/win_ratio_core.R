# R/win_ratio_core.R
# Functions only. Nothing runs when this file is sourced.
# Requires the 'survival' package (installed with R).

# ---------------------------------------------------------------------------
# 1. Data generation
# ---------------------------------------------------------------------------
# Two-arm trial. Each patient has a time to death D and a time to first
# hospitalization H (exponential), an optional shared gamma frailty that makes
# D and H positively correlated, and administrative censoring from staggered entry.
#   hr_death, hr_hosp     : hazard ratios, treatment vs. control (< 1 favors treatment)
#   rate_death, rate_hosp : control-arm event rates per year
#   accrual, min_follow   : follow-up is Uniform(min_follow, min_follow + accrual) years
#   frailty_var           : variance of the gamma frailty (mean 1); 0 = D and H independent
simulate_trial <- function(n_per_arm, hr_death, hr_hosp,
                           rate_death = 0.10, rate_hosp = 0.30,
                           accrual = 1, min_follow = 2, frailty_var = 0) {
  N   <- 2 * n_per_arm
  trt <- rep(c(1L, 0L), each = n_per_arm)
  z   <- if (frailty_var == 0) rep(1, N) else
           rgamma(N, shape = 1 / frailty_var, scale = frailty_var)
  D <- rexp(N, rate = rate_death * ifelse(trt == 1L, hr_death, 1) * z)
  H <- rexp(N, rate = rate_hosp  * ifelse(trt == 1L, hr_hosp,  1) * z)
  C <- runif(N, min_follow, min_follow + accrual)

  y_death <- pmin(D, C)                 # follow-up time for death
  d_death <- as.integer(D <= C)         # 1 = death observed
  y_hosp  <- pmin(H, y_death)           # hospitalization is seen only while alive and followed
  d_hosp  <- as.integer(H <= y_death)   # 1 = hospitalization observed

  data.frame(id = seq_len(N), trt, y_death, d_death, y_hosp, d_hosp)
}

# ---------------------------------------------------------------------------
# 2. Win ratio (unmatched pairs; Pocock et al. 2012) and Finkelstein-Schoenfeld test
# ---------------------------------------------------------------------------
# Score matrix for one outcome: s[i, j] = +1 if patient j has the event first while
# patient i is still followed (i wins), -1 if i has it first, 0 if undecided.
tier_score <- function(y, d) {
  n <- length(y)
  d_j <- matrix(d == 1L, n, n, byrow = TRUE)    # [i, j] = d[j]
  d_i <- matrix(d == 1L, n, n, byrow = FALSE)   # [i, j] = d[i]
  i_wins <- outer(y, y, ">") & d_j              # y[j] < y[i] and j had the event
  j_wins <- outer(y, y, "<") & d_i              # y[i] < y[j] and i had the event
  i_wins - j_wins
}

# Hierarchical comparison: decide each pair on death; if undecided, on hospitalization.
win_ratio <- function(dat) {
  s1 <- tier_score(dat$y_death, dat$d_death)
  s2 <- tier_score(dat$y_hosp,  dat$d_hosp)
  u  <- ifelse(s1 != 0, s1, s2)

  is_t <- dat$trt == 1L
  is_c <- !is_t
  utc  <- u[is_t, is_c, drop = FALSE]           # treated (rows) vs. control (columns)
  wins   <- sum(utc ==  1)
  losses <- sum(utc == -1)
  ties   <- sum(utc ==  0)

  # Finkelstein-Schoenfeld test: U_i = sum_j u_ij over all patients, T = sum of U_i in
  # the treated arm, Var(T) = n_t n_c / (N (N - 1)) * sum_i U_i^2 under the permutation null.
  # z > 0 means the treated arm wins more often.
  U  <- rowSums(u)
  N  <- nrow(dat); n_t <- sum(is_t); n_c <- sum(is_c)
  T_stat <- sum(U[is_t])
  V      <- n_t * n_c / (N * (N - 1)) * sum(U^2)
  z      <- T_stat / sqrt(V)

  list(wins = wins, losses = losses, ties = ties,
       win_ratio   = wins / losses,
       win_odds    = (wins + 0.5 * ties) / (losses + 0.5 * ties),
       net_benefit = (wins - losses) / (n_t * n_c),
       T_stat = T_stat, V = V, z = z, p = 2 * pnorm(-abs(z)),
       share_decided_on_death = mean(s1[is_t, is_c] != 0))
}

# ---------------------------------------------------------------------------
# 3. Comparators: log-rank tests, with the direction of the estimate
# ---------------------------------------------------------------------------
logrank_test <- function(time, event, trt) {
  fit <- survival::survdiff(survival::Surv(time, event) ~ trt)
  # Groups are ordered trt = 0, then trt = 1. Fewer events than expected in the
  # treated group means the estimate favors treatment.
  list(p = 1 - pchisq(fit$chisq, df = 1),
       favors_trt = fit$obs[2] < fit$exp[2])
}

# Conventional composite: time to the first event (hospitalization or death)
first_event_indicator <- function(dat) {
  as.integer(dat$d_hosp == 1L | (dat$d_death == 1L & dat$y_death <= dat$y_hosp))
}
first_event_test <- function(dat) {
  logrank_test(dat$y_hosp, first_event_indicator(dat), dat$trt)
}

death_test <- function(dat) logrank_test(dat$y_death, dat$d_death, dat$trt)

# ---------------------------------------------------------------------------
# 4. One simulated trial, and one scenario
# ---------------------------------------------------------------------------
# Every rejection is split by direction: "_trt" = significant and favoring
# treatment, "_ctrl" = significant and favoring control.
one_replicate <- function(sim_args, alpha = 0.05) {
  dat <- do.call(simulate_trial, sim_args)
  wr  <- win_ratio(dat)
  fe  <- first_event_test(dat)
  de  <- death_test(dat)
  c(wr_reject_trt  = wr$p < alpha && wr$z > 0,
    wr_reject_ctrl = wr$p < alpha && wr$z < 0,
    fe_reject_trt  = fe$p < alpha && fe$favors_trt,
    fe_reject_ctrl = fe$p < alpha && !fe$favors_trt,
    de_reject_trt  = de$p < alpha && de$favors_trt,
    de_reject_ctrl = de$p < alpha && !de$favors_trt,
    log_win_ratio  = log(wr$win_ratio),
    share_decided_on_death = wr$share_decided_on_death)
}

run_scenario <- function(n_rep, n_per_arm, hr_death, hr_hosp, alpha = 0.05, ...) {
  # Collect the settings once, outside the loop. (Passing `...` inside replicate()
  # silently injects an extra argument; this was the bug fixed on 2026-11-27.)
  sim_args <- list(n_per_arm = n_per_arm, hr_death = hr_death, hr_hosp = hr_hosp, ...)
  res <- vapply(seq_len(n_rep), function(i) one_replicate(sim_args, alpha), numeric(8))
  m <- rowMeans(res)
  data.frame(hr_death, hr_hosp, n_per_arm, n_rep,
             power_win_ratio   = m[["wr_reject_trt"]] + m[["wr_reject_ctrl"]],
             power_first_event = m[["fe_reject_trt"]] + m[["fe_reject_ctrl"]],
             power_death       = m[["de_reject_trt"]] + m[["de_reject_ctrl"]],
             wr_reject_trt  = m[["wr_reject_trt"]],  wr_reject_ctrl = m[["wr_reject_ctrl"]],
             fe_reject_trt  = m[["fe_reject_trt"]],  fe_reject_ctrl = m[["fe_reject_ctrl"]],
             de_reject_trt  = m[["de_reject_trt"]],  de_reject_ctrl = m[["de_reject_ctrl"]],
             geo_mean_win_ratio     = exp(m[["log_win_ratio"]]),
             share_decided_on_death = m[["share_decided_on_death"]])
}
