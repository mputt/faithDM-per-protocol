# Per-protocol effect estimation for randomized trials (g-computation, IPW, AIPW, TMLE)

R functions to estimate a per-protocol effect in a randomized trial where some participants do not engage with their assigned arm. This follows the approach in:

> Li CX, Cole SR, Seligman HK, Berkowitz SA. Comparing per-protocol effect estimates for population health RCTs: a re-analysis of the Feeding America Intervention Trial for Health for Diabetes Mellitus. *Am J Epidemiol.* 2023;192(12):2094–2103. https://doi.org/10.1093/aje/kwad156

The  code was initially created by the authors of the paper and is available in the paper's Web Appendix 2 (`per_protocol_bs_mi.r`). Here we provide corrections to the AIPW and TMLE estimators based on Claude Opus 5.5. See [Corrections to the published code](#corrections-to-the-published-code) below.

To make the code public, we created an MIT license. This 'license' is only for the corrections to the original code that we include here. Please see the original paper for the original code. 

## The estimand

For each arm *a*, the target is E[Y(a, c = 0)]: the mean outcome had **all** randomized participants been assigned to arm *a* and engaged. The per-protocol effect is E[Y(1, 0)] − E[Y(0, 0)]. "Engaged" is defined by the user. For example, in the intervention arm, engaged could mean accepted the intervention and had a final outcome measurement; in the control arm, it could mean had a final outcome measurement.

Four estimators are returned:

| Estimator | Models used | Consistent if |
|---|---|---|
| g-computation | Outcome model among the engaged, fit by arm; predictions averaged over everyone | outcome model correct |
| IPW | Engagement model by arm; stabilized weights P(C=0 \| A) / P(C=0 \| A, W) | engagement model correct |
| AIPW | Both | either model correct |
| TMLE | Both | either model correct |

All estimators assume that, given the measured covariates W, engagement is unrelated to other factors that affect the outcome (no unmeasured confounding of engagement). They also assume positivity: every participant has a non-negligible probability of engaging.

## Files

| File | Contents |
|---|---|
| `R/faithDM_ppfxn_bs_mi.R` | `faithDM_ppfxn_bs_mi()`: bootstrap (stratified by arm), with `mice` multiple imputation of missing covariates within each bootstrap. Use for percentile CIs. |
| `R/faithDM_ppfxn_obs_mi.R` | `faithDM_ppfxn_obs_mi()`: the same analysis on the original data, with no resampling. Use for the point estimate. |
| `R/summarize_faithDM.R` | `summarize_faithDM()` averages over imputations within each bootstrap and gives the mean and 2.5th/97.5th percentiles. `summarize_weights_faithDM()` summarizes the stabilized weights. |
| `examples/01_basic_example.R` | Small simulated data set: point estimates, bootstrap CIs and weight summaries. |
| `examples/02_double_robustness_simulation.R` | Simulation in which one model at a time is wrong, showing which estimators stay unbiased. |
| `examples/03_published_aipw_issue.R` | Stand-alone illustration of the AIPW problems in the published code. |

## Data format

The data frame must use these names:

- `y`: outcome. It is set to `NA` internally when `c = 1`.
- `a`: randomized arm, coded 0/1. Results are reported as E[Y(1)], E[Y(0)] and ATE = E[Y(1)] − E[Y(0)], so code `a = 1` for the arm you want first.
- `c`: **1 = not engaged**, 0 = engaged.
- Covariates are named in `Qmod` (outcome model, linear regression) and `gmod` (engagement model, logistic regression). Both models are fit separately within each arm. Missing covariates are imputed with `mice`; `y` and `c` are not used as predictors in the imputation.

## Usage

Requires R with the `mice` and `geepack` packages.

```r
source("R/faithDM_ppfxn_bs_mi.R")
source("R/faithDM_ppfxn_obs_mi.R")
source("R/summarize_faithDM.R")

# point estimate
obs <- faithDM_ppfxn_obs_mi(M = 10, seed = 252, data = dat,
                            Qmod = c("age", "sex", "baseline_y"),
                            gmod = c("age", "sex", "baseline_y"),
                            estimator = "all")

# bootstrap CIs
bs <- faithDM_ppfxn_bs_mi(B = 1000, M = 10, seed = 252, data = dat,
                          Qmod = c("age", "sex", "baseline_y"),
                          gmod = c("age", "sex", "baseline_y"),
                          estimator = "all")

summarize_faithDM(bs, "AIPW")      # also "gcomp", "IPW", "TMLE"
summarize_weights_faithDM(bs)
```

Each estimator element (`"gcomp"`, `"IPW"`, `"AIPW"`, `"TMLE"`) is a list of three B × M data frames: E[Y(1)], E[Y(0)] and the ATE. `"Weight Distributions"` holds the minimum, mean and maximum stabilized weights for each bootstrap and imputation. With `truncate = TRUE`, stabilized weights above 25 are set to 25.

The examples are run from the repository root, for example `Rscript examples/01_basic_example.R`. Example 2 takes a few minutes.

## Corrections to the published code

The point estimates for **g-computation and IPW are unchanged** from the published code. AIPW and TMLE were corrected on 3 December 2026; the comments marked `FIX` in the code describe each change, and the original lines are kept as comments.

1. **AIPW dropped the non-engaged.** Their outcome is `NA`, and in R `0 * NA` is `NA`, not 0. Their pseudo-outcomes were therefore `NA` and were removed by `mean(..., na.rm = TRUE)`, so the average was taken over engaged participants only rather than the whole sample.
2. **AIPW used the wrong weight.** The correction term used the stabilized weight P(C=0 | A) / P(C=0 | A, W) and did not divide by P(A = a). The correct weight is 1 / [P(A = a) P(C=0 | A = a, W)]. With the stabilized weight the correction was shrunk by roughly P(A = a) P(C = 0 | A = a), so the estimator was close to g-computation and was not doubly robust.
3. **TMLE.** The clever covariate had the same weight problem; it was set to 0 outside arm *a* when computing the targeted predictions; and a single fluctuation parameter was shared by both arms. TMLE now targets each arm separately with H_a = 1 / [P(A = a) P(C = 0 | A = a, W)], predicted for everyone, and uses `truncate = TRUE` when it is set.

Also changed: the published code saved the `mice` object to a placeholder path on every bootstrap. That line is commented out.

In a simulation where the true effect is 1 (`examples/02_double_robustness_simulation.R`):

| Scenario | g-comp | IPW | AIPW, published | AIPW, corrected | TMLE, published | TMLE, corrected |
|---|---|---|---|---|---|---|
| Outcome model wrong, engagement model right | 0.49 | 0.91 | 0.76 | 0.89 | 0.66 | 0.96 |
| Outcome model right, engagement model wrong | 1.03 | 0.80 | – | 1.03 | – | 1.03 |

## Citation

If you use this code, please cite Li et al. (2023) above.

## License

MIT, for the corrections and additions in this repository only; the original code is the work of Li et al. (2023). See [LICENSE](LICENSE).
