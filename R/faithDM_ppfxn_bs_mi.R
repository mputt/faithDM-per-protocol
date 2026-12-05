# faithDM_ppfxn_bs_mi: per-protocol effect estimation with bootstrap + multiple imputation
#
# Implements the four estimators of Li, Cole, Seligman & Berkowitz (Am J Epidemiol 2023;192(12):2094-2103):
# g-computation, inverse probability (of engagement) weighting, AIPW and TMLE. Based on the R code in their
# Web Appendix 2 (per_protocol_bs_mi.r), with corrections to the AIPW and TMLE estimators described below.
# Needs mice and geepack.
#
# Data must contain: y = outcome, a = randomized arm (0/1), c = not engaged (1) / engaged (0).
# y is set to NA when c = 1. Covariates named in Qmod (outcome model) and gmod (engagement model).
#
# Corrections (3 Dec 2026). Two fixes to the AIPW estimator (see "FIX 3 Dec 2026"
# comments in the AIPW block). Both problems are present in the original published code
# (Li et al., AJE 2023, Web Appendix 2, per_protocol_bs_mi.r, lines 153-159), not introduced by us.
#   FIX 1: non-engaged participants (c=1) were dropped from the AIPW average. Their y is NA and in R
#          0*NA = NA (not 0), so their pseudo-outcome was NA and removed by mean(..., na.rm=TRUE).
#          The AIPW mean was therefore taken over engaged participants only, not the whole sample.
#   FIX 2: the AIPW correction term used the *stabilized* weight P(C=0|A)/P(C=0|A,W) and did not divide
#          by P(A=a). The correct weight is 1/[P(A=a) * P(C=0|A=a,W)]. With the stabilized weight the
#          correction was shrunk by a factor of about P(A=a)*P(C=0|A=a) (~0.3), so the estimator was
#          not doubly robust and was close to the g-computation estimate.
#   FIX 3 (TMLE, also 3 Dec 2026): the clever covariate used the stabilized weight without 1/P(A=a),
#          was set to 0 for people outside arm a when computing the targeted predictions, and one
#          epsilon was shared by both arms. TMLE now targets each arm separately with
#          H_a = 1/[P(A=a) P(C=0|A=a,W)] predicted for everyone, and honours truncate=TRUE.
#          These problems are also in the original published code (lines 162-204).
# g-computation and IPW are unchanged from the published code.

faithDM_ppfxn_bs_mi <- function(B=1000,     #Number of bootstraps
                                M=50,        #Number of imputations
                                seed=252,    #To set seed for the bootstraps & imputations for replication
                                st,          #time of run for saving data
                                data,        #Data set must use the following: y = outcome, a = exposure, c = censoring
                                Qmod = c("c", "w1", "w2"),  #Covariates from data to put in outcome model
                                gmod = c("w1", "w2"),       #Covariates from data to put in propensity score, PS, model
                                truncate = FALSE,            #if TRUE, truncate IPCW to 25 if greater than 25
                                estimator    #Specify either "gcomp", "IPW", "AIPW", "TMLE", or "all" for all 4
) {
  # c=0 indicates the per protocol group
  # c=1 indicates missing data for per protocol; for the control group simply missing and for the intervention group
  # either missing or did not comply with protocol i.e. did not accept the intervention
  
  set.seed(seed)
  b_rand_seed <- sample(1:100000000, B, replace=FALSE)
  
  #Create data frames to store estimates in
  estimates <- list(y_a1 = data.frame(matrix(NA, nrow=B, ncol=M)),
                    y_a0 = data.frame(matrix(NA, nrow=B, ncol=M)),
                    ATE  = data.frame(matrix(NA, nrow=B, ncol=M)))
  estimates_gcomp <- estimates_ipw <- estimates_aipw <- estimates_tmle <- estimates
  
  wt_dist <- list(min_a1  = data.frame(matrix(NA, nrow=B, ncol=M)),
                  mean_a1 = data.frame(matrix(NA, nrow=B, ncol=M)),
                  max_a1  = data.frame(matrix(NA, nrow=B, ncol=M)),
                  min_a0  = data.frame(matrix(NA, nrow=B, ncol=M)),
                  mean_a0 = data.frame(matrix(NA, nrow=B, ncol=M)),
                  max_a0  = data.frame(matrix(NA, nrow=B, ncol=M)),
                  min     = data.frame(matrix(NA, nrow=B, ncol=M)),
                  mean    = data.frame(matrix(NA, nrow=B, ncol=M)),
                  max     = data.frame(matrix(NA, nrow=B, ncol=M)))
  
  
  #1. Bootstrap data B times
  for (b in 1:B) {
    #print(paste0("Starting Bootstrap...", b))
    set.seed(b_rand_seed[b])
    #print(paste0("Seed set to...", b_rand_seed[b]))
    
    #Bootstrap: sample the indices 1 to n with replacement, stratified by A
    n_a1 <- sum(data$a==1)  #n for A=1
    n_a0 <- sum(data$a==0)  #n for A=0
    data_a1 <- data[data$a==1,]  #subset data to A=1
    data_a0 <- data[data$a==0,]  #subset data to A=0
    bootIndices_a1 <- sample(1:n_a1, replace=T)  #random sample of row numbers for A=1 for bootstrap b
    bootIndices_a0 <- sample(1:n_a0, replace=T)  #random sample of row numbers for A=0 for bootstrap b
    bootA1 <- data_a1[bootIndices_a1,]  #create dataset of selected individuals from bootstrap resample b for A=1
    bootA0 <- data_a0[bootIndices_a0,]  #create dataset of selected individuals from bootstrap resample b for A=0
    bootData <- rbind(bootA1, bootA0)   #bind together bootstrapped datasets
    
    #2. Within each bootstrap, set up data for imputation
    #Impute M times with seed
    meth <- make.method(bootData)
    meth["y"] <- ""
    meth["c"] <- ""
    
    pred <- make.predictorMatrix(bootData)
    pred[, "y"] <- 0   # y should not be used as predictor for anything
    pred[, "c"] <- 0   # c should not be used as predictor for anything
    
    imp <- mice(bootData, m=M, seed=seed, printFlag=FALSE, 
                 method=meth, predictorMatrix=pred)
    
    imp$method  #method of imputation for each variable with missing data
    #Add imputation diagnostics
    # 3 Dec 2026: disabled. As published, this overwrote one file named "[Specify path to save imputations here]"
    # on every bootstrap, keeping only the last bootstrap's imputations.
    # save(imp, file="[Specify path to save imputations here]")
    
    for (m in 1:M) {
      #print(paste0("Starting Imputation ", m))
      
      #Load imputation m
      imp_m <- complete(imp, m)
      #Set all outcomes Y back to missing if they were missing, since these will have been imputed by mice()
      imp_m$y <- bootData$y
      #Also set Y to missing if C=1
      imp_m$y <- ifelse(imp_m$c==1, NA, imp_m$y)
      
      #Subset out data for A=1 and A=0
      imp_m_a1 <- imp_m[imp_m$a==1,]
      imp_m_a0 <- imp_m[imp_m$a==0,]
      
      # ---- GUARDRAIL ----
      n_obs_a1 <- sum(!is.na(imp_m_a1$y))
      n_obs_a0 <- sum(!is.na(imp_m_a0$y))
      
      if (n_obs_a1 < 10 | n_obs_a0 < 10) {
        warning(paste0("Bootstrap ", b, ", imputation ", m,
                       ": too few uncensored outcomes (A=1: ", n_obs_a1,
                       ", A=0: ", n_obs_a0, ") -- skipping"))
        next
      }
      # ---- END GUARDRAIL ----
      
      #Outcome model (Q)--used in g-computation, AIPW, TMLE
      # fit outcome models separately for A=1 and A=0, with data subset to variables specified in Qmod
      Qn_model_a1 <- glm(imp_m_a1$y ~., data = imp_m_a1[c("y",Qmod)])
      Qn_model_a0 <- glm(imp_m_a0$y ~., data = imp_m_a0[c("y",Qmod)])
      
      #Impute counterfactual outcomes using g-computation
      data_a1c0 <- data_a0c0 <- imp_m  #create 2 additional copies of the imputed dataset
      data_a1c0$a <- 1  #set A=1 for all individuals in a1 dataset
      data_a0c0$a <- data_a1c0$c <- data_a0c0$c <- 0  #Set individuals to A=0 in a0 and set individuals to C=0 in BOTH data sets
      
      #Predict individual outcomes if they had been A=a, C=0
      Qn_a1c0 <- predict(Qn_model_a1, newdata = data_a1c0, type = "response")  #For A=1, C=0
      Qn_a0c0 <- predict(Qn_model_a0, newdata = data_a0c0, type = "response")  #For A=0, C=0
      QbarAW <- ifelse(imp_m$a==1, Qn_a1c0, Qn_a0c0)  #Compile dataset with predicted outcome, based on A=a that they actually had
      
      #Censoring model (g)--used in IPW, AIPW, TMLE
      # fit censoring model (based on engagement & loss to follow-up)
      #browser()
      gn_model_d_a1 <- glm(imp_m_a1$c ~ ., data=imp_m_a1[ gmod], family = "binomial")  #Model for denominator of stabilized weight for A=1
      gn_model_d_a0 <- glm(imp_m_a0$c ~ ., data=imp_m_a0[ gmod], family = "binomial")  #Model for denominator of stabilized weight for A=0
      # gives a single mean for everyone
      gn_model_n_a1 <- glm(imp_m_a1$c ~ 1, family = "binomial")  #Model for numerator of stabilized weight for A=1
      gn_model_n_a0 <- glm(imp_m_a0$c ~ 1, family = "binomial")  #Model for numerator of stabilized weight for A=0
   
      #Propensity Score and numerator of weight for a1 c0 (engaged and treated)
      # 1- because the censoring indicator is c=1 and we want to predict for c=0
      prob_d_a1c0 <- 1 - predict(gn_model_d_a1, type="response")
      prob_n_a1c0 <- 1 - predict(gn_model_n_a1, type="response")
      
      # Propensity score and numerator of weights for a1 c1 (not engaged and treated)
      prob_d_a1c1 <-     predict(gn_model_d_a1, type="response")
      prob_n_a1c1 <-     predict(gn_model_n_a1, type="response")
      
      ipcw_a1  <- prob_n_a1c0 / prob_d_a1c0 # does not have NAs, predicted for everyone
      
      ipcw_a1c <- ifelse(imp_m_a1$c==0, prob_n_a1c0/prob_d_a1c0,
                         prob_n_a1c1/prob_d_a1c1) 
      
      # ipcw_a1c has the probability weights for the a1 group 
      # for those who engaged, c=0, and those who did not engage c=1
      
      
      # Repeat propensity score for a=0 (treatment =0)
      prob_d_a0c0 <- 1 - predict(gn_model_d_a0, type="response")
      prob_n_a0c0 <- 1 - predict(gn_model_n_a0, type="response")
      
      prob_d_a0c1 <-     predict(gn_model_d_a0, type="response")
      prob_n_a0c1 <-     predict(gn_model_n_a0, type="response")
      
      ipcw_a0  <- prob_n_a0c0 / prob_d_a0c0
      ipcw_a0c <- ifelse(imp_m_a0$c==0, prob_n_a0c0/prob_d_a0c0,
                         prob_n_a0c1/prob_d_a0c1)
      
      #Append previously estimated IPCW to dataset
      imp_m$ipcw <- NA
      imp_m$ipcw[imp_m$a==1] <- ipcw_a1
      imp_m$ipcw[imp_m$a==0] <- ipcw_a0
      # truncate weights to 25 if truncate=TRUE
      if (truncate==TRUE) {
        imp_m$ipcw_t <- ifelse(imp_m$ipcw > 25, 25, imp_m$ipcw)
        imp_m$ipcw <- imp_m$ipcw_t
      }
      
      wt_dist[[1]][b,m] <- summary(ipcw_a1)[1]      #IPCW min wt, A=1
      wt_dist[[2]][b,m] <- summary(ipcw_a1)[4]      #IPCW mean wt, A=1
      wt_dist[[3]][b,m] <- summary(ipcw_a1)[6]      #IPCW max wt, A=1
      wt_dist[[4]][b,m] <- summary(ipcw_a0)[1]      #IPCW min wt, A=0
      wt_dist[[5]][b,m] <- summary(ipcw_a0)[4]      #IPCW mean wt, A=0
      wt_dist[[6]][b,m] <- summary(ipcw_a0)[6]      #IPCW max wt, A=0
      wt_dist[[7]][b,m] <- summary(imp_m$ipcw)[1]   #IPCW min wt, combined
      wt_dist[[8]][b,m] <- summary(imp_m$ipcw)[4]   #IPCW mean wt, combined
      wt_dist[[9]][b,m] <- summary(imp_m$ipcw)[6]   #IPCW max wt, combined
      
      if (estimator=="gcomp"|estimator=="all") {
        
        estimates_gcomp[[1]][b,m] <- mean(Qn_a1c0)
        estimates_gcomp[[2]][b,m] <- mean(Qn_a0c0)
        estimates_gcomp[[3]][b,m] <- mean(Qn_a1c0-Qn_a0c0)
      }
      
      if (estimator=="IPW"|estimator=="all") {
        cc <- imp_m[imp_m$c==0, ]  #Subset only to c=0, so engaged and observed 
        
        #ipcw_est_a1 <- geeglm(imp_m_a1$y ~ 1, weights = ipcw_a1[is.na(imp_m_a1)==FALSE],
                             # id = 1:nrow(imp_m_a1), corstr = "independence")
        
        cc_a1 <- imp_m_a1[!is.na(imp_m_a1$y), ]
        cc_a0 <- imp_m_a0[!is.na(imp_m_a0$y), ]
        
        # weighted estimates for a1
        
        ipcw_est_a1 <- geeglm(y ~ 1, data = cc_a1,
                              weights = ipcw_a1[!is.na(imp_m_a1$y)],
                              id = 1:nrow(cc_a1), corstr = "independence")
        summary(ipcw_est_a1)
        estimates_ipw[[1]][b,m] <- coef(ipcw_est_a1)[1]
        
        #ipcw_est_a0 <- geeglm(imp_m_a0$y ~ 1, weights = ipcw_a0,
                             # id = 1:nrow(imp_m_a0), corstr = "independence")
        
        # weighted estimates for a0
        ipcw_est_a0 <- geeglm(y ~ 1, data = cc_a0,
                              weights = ipcw_a0[!is.na(imp_m_a0$y)],
                              id = 1:nrow(cc_a0), corstr = "independence")
        summary(ipcw_est_a0)
        estimates_ipw[[2]][b,m] <- coef(ipcw_est_a0)[1]
        
        # weighted estimates for overall dataset
        
        ipcw_est <- geeglm(y ~ a, data = cc, weights = cc$ipcw,
                           id = 1:nrow(cc), corstr = "independence")
        summary(ipcw_est)
        estimates_ipw[[3]][b,m] <- coef(ipcw_est)[2]
      }
      
      if (estimator=="AIPW"|estimator=="all") {
        # Generating Pseudo-Outcomes
        # Original published code:
        # y_star_a1 <- ((1-imp_m$c)*(imp_m$a==1)*imp_m$ipcw) * (imp_m$y-Qn_a1c0) + Qn_a1c0
        # y_star_a0 <- ((1-imp_m$c)*(imp_m$a==0)*imp_m$ipcw) * (imp_m$y-Qn_a0c0) + Qn_a0c0
        # estimates_aipw[[1]][b,m] <- mean(y_star_a1, na.rm = T)
        # estimates_aipw[[2]][b,m] <- mean(y_star_a0, na.rm = T)
        # estimates_aipw[[3]][b,m] <- mean(y_star_a1 - y_star_a0, na.rm = T)

        # FIX 3 Dec 2026 (FIX 1 check): engaged participants (c=0) must have an observed outcome,
        # otherwise the residual Y - Qbar cannot be computed.
        if (any(imp_m$c==0 & is.na(imp_m$y))) {
          stop("AIPW: some participants with c=0 (engaged) have missing y")
        }

        # FIX 3 Dec 2026 (FIX 2): unstabilized inverse probability of engagement, 1/P(C=0|A=a,W).
        # imp_m$ipcw is the stabilized weight P(C=0|A=a)/P(C=0|A=a,W) (truncated if truncate=TRUE),
        # so dividing by the arm's marginal engagement rate P(C=0|A=a) recovers 1/P(C=0|A=a,W).
        pbar_c0_a1 <- mean(prob_n_a1c0)   # marginal P(C=0|A=1)
        pbar_c0_a0 <- mean(prob_n_a0c0)   # marginal P(C=0|A=0)
        inv_p_c0 <- imp_m$ipcw / ifelse(imp_m$a==1, pbar_c0_a1, pbar_c0_a0)

        # FIX 3 Dec 2026 (FIX 2): proportion randomized to each arm, P(A=a)
        p_a1 <- mean(imp_m$a==1)
        p_a0 <- mean(imp_m$a==0)

        # FIX 3 Dec 2026 (FIX 1 + FIX 2): weighted residual is computed only for engaged participants in arm a
        # and set to exactly 0 for everyone else (instead of 0*NA = NA). The weight is
        # 1/[P(A=a) * P(C=0|A=a,W)], so the weights average to ~1 over the whole sample.
        resid_a1 <- ifelse(imp_m$c==0 & imp_m$a==1, inv_p_c0 / p_a1 * (imp_m$y - Qn_a1c0), 0)
        resid_a0 <- ifelse(imp_m$c==0 & imp_m$a==0, inv_p_c0 / p_a0 * (imp_m$y - Qn_a0c0), 0)

        y_star_a1 <- Qn_a1c0 + resid_a1
        y_star_a0 <- Qn_a0c0 + resid_a0

        # FIX 3 Dec 2026 (FIX 1): average over the whole sample; no na.rm, so any NA now shows up as an error
        # instead of silently changing the population being averaged over.
        estimates_aipw[[1]][b,m] <- mean(y_star_a1)
        estimates_aipw[[2]][b,m] <- mean(y_star_a0)
        estimates_aipw[[3]][b,m] <- mean(y_star_a1 - y_star_a0)
      }
      
      if (estimator=="TMLE"|estimator=="all") {
        # FIX 3 Dec 2026 (TMLE). The original published TMLE had three problems:
        #   (i)  the clever covariate used the stabilized weight P(C=0|A)/P(C=0|A,W) instead of
        #        1/[P(A=a) P(C=0|A=a,W)];
        #   (ii) H.A1C0 and H.A0C0 were set to 0 for people outside arm a, so the targeted predictions
        #        Qbar* were only updated for people actually in arm a (they must be updated for everyone);
        #   (iii) a single epsilon was fit for both arms, with arm-specific weight scales.
        # It also ignored truncate=TRUE. Here each arm is targeted separately:
        #   g_a(W)  = P(A=a) * P(C=0|A=a,W), predicted for EVERYONE in the sample
        #   H_a     = 1/g_a(W)
        #   fit Y ~ -1 + offset(Qbar_a) + H_a among those with A=a and C=0  -> epsilon_a
        #   Qbar*_a = Qbar_a + epsilon_a * H_a for everyone; E[Y(a,c=0)] = mean(Qbar*_a)
        # The fluctuation is linear (gaussian), matching the gaussian outcome model used for all outcomes.
        # The original code is kept below, commented out.
        #
        # prob_d_a1c0_tmle <- 1 - predict(gn_model_d_a1, newdata = imp_m[imp_m$a==1, ], type="response")
        # prob_n_a1c0_tmle <- 1 - predict(gn_model_n_a1, newdata = imp_m[imp_m$a==1, ], type="response")
        # ipcw_a1_tmle <- prob_n_a1c0_tmle / prob_d_a1c0_tmle
        # prob_d_a0c0_tmle <- 1 - predict(gn_model_d_a0, newdata = imp_m[imp_m$a==0, ], type="response")
        # prob_n_a0c0_tmle <- 1 - predict(gn_model_n_a0, newdata = imp_m[imp_m$a==0, ], type="response")
        # ipcw_a0_tmle <- prob_n_a0c0_tmle / prob_d_a0c0_tmle
        # ipcw_tmle <- rep(NA, nrow(imp_m))
        # ipcw_tmle[imp_m$a==1] <- ipcw_a1_tmle
        # ipcw_tmle[imp_m$a==0] <- ipcw_a0_tmle
        # gHat_a1c0 <- 1/ipcw_a1_tmle
        # gHat_a0c0 <- 1/ipcw_a0_tmle
        # H.AW   <- as.numeric(imp_m$c==0 & imp_m$a==1) * ipcw_tmle -
        #   as.numeric(imp_m$c==0 & imp_m$a==0) * ipcw_tmle
        # H.A1C0 <- ifelse(imp_m$a==1,  ipcw_tmle, 0)
        # H.A0C0 <- ifelse(imp_m$a==0, -ipcw_tmle, 0)
        # Update  <- glm(imp_m$y ~ -1 + offset(QbarAW) + H.AW, na.action=na.omit)
        # epsilon <- Update$coef
        # QbarAW.star   <- QbarAW   + epsilon * H.AW
        # QbarA1C0.star <- Qn_a1c0  + epsilon * H.A1C0
        # QbarA0C0.star <- Qn_a0c0  + epsilon * H.A0C0

        # FIX 3 Dec 2026 (TMLE): marginal engagement rate in each arm and P(A=a)
        pbar_c0_a1_t <- mean(prob_n_a1c0)
        pbar_c0_a0_t <- mean(prob_n_a0c0)
        p_a1_t <- mean(imp_m$a==1)
        p_a0_t <- mean(imp_m$a==0)

        # FIX 3 Dec 2026 (TMLE): P(C=0|A=a,W) predicted for everyone, from the arm-a engagement model
        pc0_a1_all <- 1 - predict(gn_model_d_a1, newdata = imp_m, type="response")
        pc0_a0_all <- 1 - predict(gn_model_d_a0, newdata = imp_m, type="response")

        # FIX 3 Dec 2026 (TMLE): truncate on the stabilized scale (same rule as IPW/AIPW) if requested
        sw_a1_all <- pbar_c0_a1_t / pc0_a1_all
        sw_a0_all <- pbar_c0_a0_t / pc0_a0_all
        if (truncate==TRUE) {
          sw_a1_all <- pmin(sw_a1_all, 25)
          sw_a0_all <- pmin(sw_a0_all, 25)
        }

        # FIX 3 Dec 2026 (TMLE): clever covariate H_a = 1/[P(A=a) P(C=0|A=a,W)] for everyone
        H_a1 <- sw_a1_all / pbar_c0_a1_t / p_a1_t
        H_a0 <- sw_a0_all / pbar_c0_a0_t / p_a0_t

        # FIX 3 Dec 2026 (TMLE): fit a separate fluctuation for each arm, among engaged in that arm
        obs_a1 <- imp_m$a==1 & imp_m$c==0
        obs_a0 <- imp_m$a==0 & imp_m$c==0
        y_obs_a1 <- imp_m$y[obs_a1];  off_a1 <- Qn_a1c0[obs_a1];  h_obs_a1 <- H_a1[obs_a1]
        y_obs_a0 <- imp_m$y[obs_a0];  off_a0 <- Qn_a0c0[obs_a0];  h_obs_a0 <- H_a0[obs_a0]
        epsilon_a1 <- as.numeric(coef(glm(y_obs_a1 ~ -1 + offset(off_a1) + h_obs_a1)))
        epsilon_a0 <- as.numeric(coef(glm(y_obs_a0 ~ -1 + offset(off_a0) + h_obs_a0)))

        # FIX 3 Dec 2026 (TMLE): targeted predictions for everyone under each arm
        QbarA1C0.star <- Qn_a1c0 + epsilon_a1 * H_a1
        QbarA0C0.star <- Qn_a0c0 + epsilon_a0 * H_a0

        estimates_tmle[[1]][b,m] <- mean(QbarA1C0.star)
        estimates_tmle[[2]][b,m] <- mean(QbarA0C0.star)
        estimates_tmle[[3]][b,m] <- mean(QbarA1C0.star - QbarA0C0.star)
      }
      
    } # end imputation loop
  } # end bootstrap loop
  
  if (estimator=="gcomp") {
    gcomp <- list(estimates_gcomp, wt_dist, b_rand_seed)
    names(gcomp) <- c("G-computation", "Weight Distributions", "Seeds")
    return(gcomp)
  }
  if (estimator=="IPW") {
    ipw <- list(estimates_ipw, wt_dist, b_rand_seed)
    names(ipw) <- c("IPW", "Weight Distributions", "Seeds")
    return(ipw)
  }
  if (estimator=="AIPW") {
    aipw <- list(estimates_aipw, wt_dist, b_rand_seed)
    names(aipw) <- c("AIPW", "Weight Distributions", "Seeds")
    return(aipw)
  }
  if (estimator=="TMLE") {
    tmle <- list(estimates_tmle, wt_dist, b_rand_seed)
    names(tmle) <- c("TMLE", "Weight Distributions", "Seeds")
    return(tmle)
  }
  if (estimator=="all") {
    all <- list(estimates_gcomp, estimates_ipw, estimates_aipw, estimates_tmle, wt_dist, b_rand_seed)
    names(all) <- c("gcomp", "IPW", "AIPW", "TMLE", "Weight Distributions", "Seeds")
    return(all)
  }
  
} # end function

#END