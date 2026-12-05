# Stand-alone illustration of the two AIPW problems in the published code (no mice, no bootstrap).
# Run from the repository root:  Rscript examples/03_published_aipw_issue.R
#
# Truth: E[Y(1)] = 2, E[Y(0)] = 1. The outcome model is misspecified (linear in w, truth is w^2),
# so only a correctly weighted AIPW recovers the truth.

set.seed(1); n <- 20000
w <- rnorm(n); a <- rbinom(n, 1, .5)
c <- rbinom(n, 1, plogis(-0.3 + 1.5*w))          # c = 1: not engaged; engagement depends strongly on w
y <- 1*a + w^2 + rnorm(n); y[c == 1] <- NA       # true per-protocol effect = 1
d <- data.frame(y, a, c, w)

Q1 <- predict(glm(y ~ w, data = d[d$a == 1, ]), newdata = d)   # misspecified outcome models
Q0 <- predict(glm(y ~ w, data = d[d$a == 0, ]), newdata = d)
p  <- rep(NA, n)                                               # P(engaged | A, W), fit by arm
for (k in 0:1) { g <- glm(c ~ w, family = binomial, data = d[d$a == k, ]); p[d$a == k] <- 1 - predict(g, type = "response") }
pbar   <- ifelse(a == 1, mean(1 - c[a == 1]), mean(1 - c[a == 0]))
w_stab <- pbar / p

# As published: stabilized weight, and 0 * NA = NA drops the non-engaged from the mean
ys1 <- (1 - c)*(a == 1)*w_stab*(y - Q1) + Q1
ys0 <- (1 - c)*(a == 0)*w_stab*(y - Q0) + Q0
cat("0*NA in R =", 0*NA, "\n")
cat("Share of pseudo-outcomes that are NA:", round(mean(is.na(ys1)), 3), "\n")
cat("As published: E[Y(1)]", round(mean(ys1, na.rm = TRUE), 3), " E[Y(0)]", round(mean(ys0, na.rm = TRUE), 3), "\n")

# Corrected AIPW: weight 1 / [P(A=a) P(C=0|A=a,W)], residual term 0 for the non-engaged
pa <- mean(a)
r1 <- ifelse(c == 0 & a == 1, (y - Q1)/(pa*p), 0)
r0 <- ifelse(c == 0 & a == 0, (y - Q0)/((1 - pa)*p), 0)
cat("Corrected:    E[Y(1)]", round(mean(Q1 + r1), 3), " E[Y(0)]", round(mean(Q0 + r0), 3), "  (truth 2 and 1)\n")
cat("g-comp:       E[Y(1)]", round(mean(Q1), 3), " E[Y(0)]", round(mean(Q0), 3), "\n")
