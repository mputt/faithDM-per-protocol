summarize_faithDM <- function(results, estimator) {
  
  # Extract the relevant estimator list
  est <- results[[estimator]]
  
  # est is a list of 3 data frames: y_a1, y_a0, ATE
  # Each data frame is B rows x M cols
  # Step 1: average across imputations (cols) for each bootstrap (row)
  y_a1_mean <- rowMeans(est[[1]], na.rm = TRUE)
  y_a0_mean <- rowMeans(est[[2]], na.rm = TRUE)
  ATE_mean  <- rowMeans(est[[3]], na.rm = TRUE)
  
  # Step 2: summarize across bootstraps
  summarize_bs <- function(x, label) {
    data.frame(
      Estimate = label,
      Mean     = mean(x, na.rm = TRUE),
      P2.5     = quantile(x, 0.025, na.rm = TRUE),
      P97.5    = quantile(x, 0.975, na.rm = TRUE),
      row.names = NULL
    )
  }
  
  out <- rbind(
    summarize_bs(y_a1_mean, "E[Y(1)]"),
    summarize_bs(y_a0_mean, "E[Y(0)]"),
    summarize_bs(ATE_mean,  "ATE")
  )
  
  return(out)
}


# Function 2: Summarize IPCW weight distributions
summarize_weights_faithDM <- function(results) {
  
  wt <- results[["Weight Distributions"]]
  
  # wt is a named list of 9 data frames (B x M each):
  # min_a1, mean_a1, max_a1, min_a0, mean_a0, max_a0, min, mean, max
  
  summarize_wt <- function(df, label) {
    # Average across imputations for each bootstrap, then summarize
    bs_means <- rowMeans(df, na.rm = TRUE)
    data.frame(
      Statistic = label,
      Mean      = mean(bs_means, na.rm = TRUE),
      P2.5      = quantile(bs_means, 0.025, na.rm = TRUE),
      P97.5     = quantile(bs_means, 0.975, na.rm = TRUE),
      row.names = NULL
    )
  }
  
  out <- rbind(
    summarize_wt(wt[["min_a1"]],  "Min IPCW (A=1)"),
    summarize_wt(wt[["mean_a1"]], "Mean IPCW (A=1)"),
    summarize_wt(wt[["max_a1"]],  "Max IPCW (A=1)"),
    summarize_wt(wt[["min_a0"]],  "Min IPCW (A=0)"),
    summarize_wt(wt[["mean_a0"]], "Mean IPCW (A=0)"),
    summarize_wt(wt[["max_a0"]],  "Max IPCW (A=0)"),
    summarize_wt(wt[["min"]],     "Min IPCW (Combined)"),
    summarize_wt(wt[["mean"]],    "Mean IPCW (Combined)"),
    summarize_wt(wt[["max"]],     "Max IPCW (Combined)")
  )
  
  return(out)
  
  
}



