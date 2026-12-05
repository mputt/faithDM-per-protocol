# Simulation check of double robustness.
# Run from the repository root:  Rscript examples/02_double_robustness_simulation.R
#
# Truth: E[Y(1)] = 2, E[Y(0)] = 1, per-protocol effect = 1.
#   Scenario 1: outcome model wrong (omits w1^2), engagement model right.
#               g-computation is biased; IPW, AIPW and TMLE should be close to 1.
#   Scenario 2: outcome model right, engagement model wrong (engagement depends on |w1|).
#               IPW is biased; g-computation, AIPW and TMLE should be close to 1.
# B and M are kept small so this runs in a few minutes; estimates are averaged over bootstraps.

suppressMessages({library(mice); library(geepack)})
source("R/faithDM_ppfxn_bs_mi.R")

summ <- function(r) round(sapply(c("gcomp", "IPW", "AIPW", "TMLE"),
                                 function(e) sapply(r[[e]], function(x) mean(as.matrix(x), na.rm = TRUE))), 3)

mk <- function(cmod) {
  set.seed(7); n <- 4000
  w1 <- rnorm(n); w2 <- rnorm(n); a <- rbinom(n, 1, .5)
  c  <- rbinom(n, 1, plogis(cmod(a, w1)))                    # c = 1: not engaged
  y  <- a*(1 + 0.5*w1) + w1^2 + 0.3*w2 + rnorm(n)            # effect modified by w1
  y[c == 1] <- NA
  w2[sample(n, 200)] <- NA
  data.frame(y, a, c, w1, w2, w1sq = w1^2)
}

cat("Truth: E[Y(1)] = 2, E[Y(0)] = 1, effect = 1\n\nScenario 1: outcome model wrong, engagement model right\n")
d1 <- mk(function(a, w1) ifelse(a == 1, -0.2 + 1.5*w1, -1 + 0.5*w1))
print(summ(faithDM_ppfxn_bs_mi(B = 20, M = 2, data = d1, Qmod = c("w1", "w2"), gmod = c("w1", "w2"), estimator = "all")))

cat("\nScenario 2: outcome model right, engagement model wrong\n")
d2 <- mk(function(a, w1) ifelse(a == 1, -1 + 1.2*abs(w1), -1.5 + 0.8*abs(w1)))
print(summ(faithDM_ppfxn_bs_mi(B = 20, M = 2, data = d2, Qmod = c("w1", "w2", "w1sq"), gmod = c("w1", "w2"), estimator = "all")))

cat("\nScenario 1 with truncate = TRUE (stabilized weights capped at 25)\n")
print(summ(faithDM_ppfxn_bs_mi(B = 10, M = 2, data = d1, Qmod = c("w1", "w2"), gmod = c("w1", "w2"), truncate = TRUE, estimator = "all")))
