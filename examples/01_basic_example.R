# Basic example: run all four estimators on a small simulated data set and summarize.
# Run from the repository root:  Rscript examples/01_basic_example.R

suppressMessages({library(mice); library(geepack)})
source("R/faithDM_ppfxn_bs_mi.R")
source("R/faithDM_ppfxn_obs_mi.R")
source("R/summarize_faithDM.R")

# Simulated data with the required variable names:
#   y = outcome (NA if not engaged), a = randomized arm (0/1), c = 1 if NOT engaged, 0 if engaged
set.seed(1)
n  <- 500
w1 <- rnorm(n)
w2 <- rnorm(n)
a  <- rbinom(n, 1, 0.5)
c  <- rbinom(n, 1, plogis(-1 + 0.2*w2))   # about 25% not engaged
y  <- rnorm(n, mean = 0.5*a + 0.3*w1 + 0.2*w2)
y[c == 1] <- NA
# some missing covariates, so mice has something to impute
w1[sample(1:n, 30)] <- NA
w2[sample(1:n, 30)] <- NA
test <- data.frame(y = y, a = a, c = c, w1 = w1, w2 = w2)

# Point estimates from the observed data (no bootstrap)
obs <- faithDM_ppfxn_obs_mi(M = 10, data = test, Qmod = c("w1", "w2"), gmod = c("w1", "w2"), estimator = "all")

# Bootstrap for percentile confidence intervals (use B = 1000 or more in practice)
bs  <- faithDM_ppfxn_bs_mi(B = 50, M = 10, data = test, Qmod = c("w1", "w2"), gmod = c("w1", "w2"), estimator = "all")

# E[Y(1)], E[Y(0)] and ATE = E[Y(1)] - E[Y(0)]; true ATE = 0.5
for (e in c("gcomp", "IPW", "AIPW", "TMLE")) {
  cat("\n", e, "\n")
  pt <- sapply(obs[[e]], function(x) mean(as.matrix(x), na.rm = TRUE))
  s  <- summarize_faithDM(bs, e)
  s$Observed <- pt
  print(s[, c("Estimate", "Observed", "P2.5", "P97.5")], digits = 3)
}

cat("\nStabilized engagement weights\n")
print(summarize_weights_faithDM(bs), digits = 3)
