library(MASS)
library(Matrix)
library(glmnet)
library(hdme)
library(glasso)
library(cvCovEst)
library(mvtnorm)
library(BDcocolasso)

run_sim <- function(n, p, runs, Sig_xx, blk_sz=20, Sig_uu, sig2e, mu=0, mu_x,
                    s_0, k, family, beta_rand=FALSE, S_0=NULL, beta_fixed=NULL,
                    opt_kappa, estimator, est_fun, nlambda, of){
  if (length(mu_x) == 1){
    mu_x <- rep(mu_x, p)
  }

  # set fields to store results
  tp <- fp <- rep(0, nlambda)
  l1err <- l1err_S0 <- rep(NA, runs)
  # Added by Jing for additional simulations
  l1preerr_nv <- rep(NA, runs)
  l1preerr_ms <- rep(NA, runs)
  l1preerr_cc <- rep(NA, runs)
  gof_1 <- rep(NA, runs)
  gof_2 <- rep(NA, runs)
  time_pre <- rep(NA, runs)
  time_record <- rep(NA, runs)
  
  # keep track of time
  runs_start <- proc.time()
  upd_start <- runs_start
  
  # generate true coefficient vector fixed across runs if beta_rand=FALSE
  if (!beta_rand){
    beta_0 <- rep(0, p)
    
    if (is.null(beta_fixed)){
      if (family == "gaussian"){
        beta_0[S_0] <- 1
      } else {
        beta_0[S_0] <- sample(c(-0.5, 0.5), size=s_0, replace=TRUE)
      }
    } else {
      if (family == "gaussian"){
        beta_0[S_0] <- beta_fixed
      } else {
        beta_0[S_0] <- (S_0 < median(S_0))*1 + (S_0 > median(S_0))*-1
        beta_0[S_0] <- beta_0[S_0]*beta_fixed
      }
    }
  }
  
  for (r in 1:runs){
    # print time every 25 runs
    if (r %% 25 == 0){
      upd_time <- proc.time()
      cat("\nprogress update:\nrun ", r, "\n",
              round((upd_time-upd_start)[3], 2), " seconds since last update",
          file=of, append=TRUE)
      upd_start <- proc.time()
    }
    
    # generate true coefficient vector randomly if beta_rand=TRUE
    if (beta_rand){
      beta_0 <- rep(0, p)
      S_0 <- sample(1:p, s_0)
      
      if (family == "gaussian"){
        beta_0[S_0] <- rnorm(s_0, mean=0, sd=2)
      } else {
        beta_0[S_0] <- rnorm(s_0, mean=0, sd=5)
      }
    }
    
    # generate true predictors
    X <- mvrnorm(n, mu=mu_x, Sigma=Sig_xx)
    
    # generate response
    if (family == "binomial"){
      mu <- -c(t(mu_x)%*%beta_0)
      
      z <- mu + X %*% beta_0
      pr <- 1/(1+exp(-z))
      y <- rbinom(n, 1, pr)
    } else if (family == "gaussian"){
      e <- rnorm(n, 0, sqrt(sig2e))
      #y <- mu + X %*% beta_0 + e
      y <- mu + X %*% beta_0 + 0.5 * X[, 1]^2 + e
    }
    
    if (k==1){
      # generate error-prone predictors and compute reliability matrix.
      # if k = 1, we assume the matrices to estimate are known.
      U <- mvrnorm(n, mu=rep(0,p), Sigma=Sig_uu)
      W_bar <- X + U
      W_bar0 <- scale(W_bar, center=TRUE, scale=FALSE)
      
      SCov_uu <- Sig_uu
      Lambda <- solve(Sig_xx + Sig_uu) %*% Sig_xx
      X_hat <- matrix( rep( t(colMeans(W_bar)) %*% (diag(p) - Lambda), n ),
                       byrow=TRUE,
                       nrow=n ) +
        W_bar %*% Lambda
    } else {
      # generate error-prone predictors, store replicates in a list. Get average
      # of replicates as well.
      W_list <- list()
      W_bar <- matrix(0, n, p)
      for (i in 1:k){
        W_list[[i]] <- X + mvrnorm(n, mu=rep(0,p), Sigma=Sig_uu)
        W_bar <- W_bar + W_list[[i]]
      }
      W_bar <- W_bar / k
      
      # estimate measurement error variances (diagonal matrix)
      svar2u <- rep(0, p)
      for (i in 1:p){
        for (j in 1:k){
          svar2u[i] <- svar2u[i] + sum( (W_list[[j]][,i] - W_bar[,i])^2 )
        }
      }
      svar2u <- svar2u / (n*(k-1))
      SCov_uu <- diag(svar2u)
      
      W_bar0 <- scale(W_bar, center=TRUE, scale=FALSE)
      
      time_pre_start <- proc.time()
      if (estimator == "RC"){
        if (est_fun == "glasso") {
          # get glasso estimate of error-prone data covariance matrix.
          gl <- glasso( cov(W_bar0), rho=0.2 )
          Lambda <- gl$wi %*% (gl$w - SCov_uu/k)
        } else if (est_fun == "tapering") {
          # get tapering estimate of error-prone data covariance matrix.
          SCov_ww <- matrix(0, p, p)
          # assumes p is an integer multiple of blk_sz
          for (b in 1:(p/blk_sz)){
            inds <- (1 + (b-1)*blk_sz) : (b*blk_sz)
            # if((b+1)*blk_sz <= p){
            #   inds <- (1 + (b-1)*blk_sz) : (b*blk_sz)
            # } else {
            #   inds <- (1 + (b-1)*blk_sz) : p
            # }
            SCov_ww[inds,inds] <- taperingEst(W_bar0[,inds], k=blk_sz/2)
          }
          
          Lambda <- solve(SCov_ww) %*% (SCov_ww - SCov_uu/k)
        } else if (est_fun == "known") {
          Lambda <- solve(Sig_xx + SCov_uu/k) %*% Sig_xx
        } else {
          stop("unknown covariance matrix estimator")
        }
        
        X_hat <- matrix( rep( t(colMeans(W_bar)) %*% (diag(p) - Lambda), n ),
                         byrow=TRUE,
                         nrow=n ) +
          W_bar %*% Lambda
      }
    }
    time_pre_finish <- proc.time()
    time_pre[r] <- (time_pre_finish - time_pre_start)[3]
    
    if (estimator == "True"){
      # True LASSO (for comparison)
      if (family == "gaussian") {
        l.min <- 0.1
        lambda_max <- 10
      } else {
        l.min <- 0.01
        lambda_max <- 1
      }
      lambda_seq <- exp( seq( log(lambda_max), log(l.min),
                              length.out=nlambda ) )
      # perform cross-validated Lasso over default regularization parameters
      time_record_start <- proc.time()
      cvfit <- cv.glmnet(X, y, intercept=TRUE, standardize=TRUE,
                         family=family, nfolds=10)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]
      # use 1-se lambda for linear, min lambda for logistic
      if (family == "gaussian"){
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[2:(p+1)]
      } else {
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[2:(p+1)]
      }
      
      # get l1 errors of coefficient estimates
      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))

      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, X, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2
      
      # fit glmnet over lambda_seq for true/false positive curve.
      fit <- glmnet(X, y, intercept=TRUE, standardize=TRUE,
                    lambda=lambda_seq, family=family)
      for (l in 1:nlambda){
        tp[l] <- tp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][S_0]!= 0 )
        fp[l] <- fp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][-S_0] != 0 )
      }
    } else if (estimator == "Naive") {
      # Naive LASSO
      if (family == "gaussian") {
        l.min <- 0.1
        lambda_max <- 10
      } else {
        l.min <- 0.01
        lambda_max <- 1
      }
      lambda_seq <- exp( seq( log(lambda_max), log(l.min),
                              length.out=nlambda ) )
      
      time_record_start <- proc.time()
      cvfit <- cv.glmnet(W_bar, y, intercept=TRUE, standardize=FALSE,
                         family=family, nfolds=10)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]


      if (family == "gaussian"){
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[2:(p+1)]
      } else {
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[2:(p+1)]
      }
      
      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))
      
      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2
 

      fit <- glmnet(W_bar, y, intercept=TRUE, standardize=TRUE,
                    lambda=lambda_seq, family=family)
      
      for (l in 1:nlambda){
        tp[l] <- tp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][S_0] != 0 )
        fp[l] <- fp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][-S_0] != 0 )
      }
    } else if (estimator == "RC") {
      if (family == "gaussian") {
        l.min <- 0.1
        lambda_max <- 10
      } else {
        l.min <- 0.01
        lambda_max <- 1
      }
      lambda_seq <- exp( seq( log(lambda_max), log(l.min),
                              length.out=nlambda ) )

      time_record_start <- proc.time()
      cvfit <- cv.glmnet(X_hat, y, intercept=TRUE, standardize=TRUE,
                         family=family, nfolds=10)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3] + time_pre[r]

      if (family == "gaussian"){
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.1se))[2:(p+1)]
      } else {
        mu_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[1]
        beta_hat <- as.matrix(coef(cvfit, s=cvfit$lambda.min))[2:(p+1)]
      }
      
      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))
      
      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2
 
      fit <- glmnet(X_hat, y, intercept=TRUE, standardize=TRUE,
                    lambda=lambda_seq, family=family)
      for (l in 1:nlambda){
        tp[l] <- tp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][S_0] != 0 )
        fp[l] <- fp[l] + sum( coef(fit, s=fit$lambda[l])[2:(p+1)][-S_0] != 0 )
      }
    } else if (estimator == "CS") { # CS Lasso
      kappa <- seq(2e-3, 9, length.out=nlambda) * 2
      
      time_record_start <- proc.time()
      if (family == "gaussian"){
        cvfit <- tryCatch(
          {
            hdme::cv_corrected_lasso(W_bar, y, SCov_uu/k,
                                     n_folds = 10, tol=1e-4)
          },
          error = function(e){ # nl norm sometimes (rarely) equals 0, need to make small value
            print(e)
            R_grid <- seq(2e-3, 2, length.out=nlambda)*0.01
            hdme::cv_corrected_lasso(W_bar, y, SCov_uu/k, radii=R_grid,
                                     n_folds = 10, tol=1e-4)
          }
        )
        
        ccl_fit <- hdme::corrected_lasso(W_bar, y, SCov_uu/k, family = "gaussian",
                                         radii = cvfit$radius_1se)
        beta_hat <- ccl_fit$betaCorr
      } else {
        ccl_fit <- hdme::corrected_lasso(W_bar, y, SCov_uu/k, family = family,
                                         radii = opt_kappa, tol=1e-4)
        beta_hat <- ccl_fit$betaCorr
      }
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]


      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))
      
      # get l1 prediction errors and goodness-of-fit measure
      if (family == "gaussian") {
        mu_hat <- mean(y - W_bar %*% beta_hat)
      } else {
        mu_hat <- solve_mu_logistic(sum(y), as.vector(W_bar %*% beta_hat), 0)
      }
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2

      fit <- hdme::corrected_lasso(W_bar, y, SCov_uu/k, family=family,
                                   radii=kappa, tol=1e-4)
      tp <- tp + colSums( fit$betaCorr[S_0,] != 0 )
      fp <- fp + colSums( fit$betaCorr[-S_0,] != 0 )
    } else if (estimator == "SIM") {# Added by Jing for addtional simulations
      # SIMSELEX
      if (family == "gaussian") {
        l.min <- 0.1
        lambda_max <- 10
      } else {
        l.min <- 0.01
        lambda_max <- 1
      }
      lambda_seq <- exp( seq( log(lambda_max), log(l.min),
                              length.out=nlambda ) )

      B <- 10
      M <- 5
      Lam <- seq(0.01, 2, length.out = M)

      time_record_start <- proc.time()
      fit <- cv.simselex(W_bar, y, B, SCov_uu/k, Lam,
                         family = family, nfolds = 10, tol = 1e-4, nlambda = 25)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]

      mu_hat <- fit[1]
      beta_hat <- fit[2:(p+1)]

      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))

      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2
 
      # time_record_start <- proc.time()
      # fit <- simselex(W_bar, y, B, SCov_uu/k, Lam,
      #                 family = family, tuning_param = lambda_seq,
      #                 nfolds = 10, tol = 1e-4, nlambda = 25)
      # # time_record_finish <- proc.time()
      # # time_record[r] <- (time_record_finish - time_record_start)[3]     
      # beta_hat <- fit[-1, ]
      # tp <- tp + colSums( beta_hat[S_0, ] != 0 )
      # fp <- fp + colSums( beta_hat[-S_0, ] != 0 )
    } else if (estimator == "CC") {# Added by Jing for Cocolasso
      # lambda_max <- 0.9
      # l.min <- 0.01
      # lambda_seq <- exp( seq( log(lambda_max), log(l.min),
      #                         length.out=nlambda ) )
      
      n <- nrow(W_bar)
      p <- ncol(W_bar)

      tau <- sqrt(mean(diag(SCov_uu/k)))

      time_record_start <- proc.time()
      # fit <- coco(cbind(rep(1, n), W_bar), y, n, p+1, #p1 = 1, p2 = p,
      #             # center.Z = F, scale.Z = F, center.y = T, scale.y = T, 
      #             K = 5, tau = tau, noise = "additive", block = F, penalty = "lasso",
      #             optTol = 1e-4)
      fit <- coco(W_bar, y, n, p, #p1 = 1, p2 = p,
                  # center.Z = F, scale.Z = F, center.y = T, scale.y = T, 
                  K = 10, tau = tau, noise = "additive", block = F, penalty = "lasso",
                  optTol = 1e-4)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]


      beta_hat <- fit$beta.opt
      mu_hat <- mean(y - W_bar %*% beta_hat)

      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))

      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2
 
    #   # Simulation for given lambda sequence add later
    #   for (l in 1:nlambda){

    #     fit <- coco(cbind(rep(1, n), W_bar), y, n, p+1, p1 = 1, p2 = p,
    #               # center.Z = F, scale.Z = F, center.y = T, scale.y = T, 
    #               K = 5, tau = tau, lambda.factor = lambda_seq[l],
    #               noise = "additive", block = T, penalty = "lasso",
    #               optTol = 1e-4)
    #     beta_hat <- fit$beta.opt

    #     tp[l] <- tp[l] + sum( beta_hat[S_0] != 0 )
    #     fp[l] <- fp[l] + sum( beta_hat[-S_0] != 0 )
    #   }     
    } else if (estimator == "GMUS") {# Added by Jing for GMUS
      # lambda_max <- 0.9
      # l.min <- 0.01
      # lambda_seq <- exp( seq( log(lambda_max), log(l.min),
      #                         length.out=nlambda ) )
      time_record_start <- proc.time()
      fit <- hdme::gmus(W_bar, y, delta = 0.1)
      time_record_finish <- proc.time()
      time_record[r] <- (time_record_finish - time_record_start)[3]


      beta_hat <- as.vector(fit$beta)
      mu_hat <- mean(y - W_bar %*% beta_hat)

      l1err_S0[r] <- sum(abs(beta_hat[S_0] - beta_0[S_0]))
      l1err[r] <- sum(abs(beta_hat - beta_0))

      # get l1 prediction errors and goodness-of-fit measure
      s <- sum(beta_hat != 0)
      perr <- pre_err(y, X, W_bar, mu_hat, beta_hat, mu, beta_0, Sig_xx, s, family)
      l1preerr_nv[r] <- perr$naive
      l1preerr_ms[r] <- perr$mserr
      l1preerr_cc[r] <- perr$coco

      gof_1[r] <- perr$R2_1
      gof_2[r] <- perr$R2_2 
    } else {
      stop("unknown estimator")
    }
  }
  
  tp <- tp / runs
  fp <- fp / runs
  
  runs_time <- proc.time()
  cat("\nruns completed in: ", round((runs_time-runs_start)[3], 2),
      " seconds", file=of, append=TRUE)
  
  # res <- c(tp, fp, l1err, l1err_S0)
  # Added by Jing to record other results and computational time
  res <- c(tp, fp, l1err, l1err_S0, 
           l1preerr_nv, l1preerr_ms, l1preerr_cc, 
           gof_1, gof_2, 
           mean(time_record))
  res <- round(res, 3)
  
  return (res)
}

# function for generating a covariance matrix based on desired structure.
choose_matrix <- function(sig2, rho, p, blk_sz = 20, structure){
  if(structure == "diag"){
    mat <- matrix(0, p, p)
    diag(mat) <- sig2
  }
  else if(structure == "block"){
    blk <- matrix(NA, blk_sz, blk_sz)
    for (i in 1:blk_sz){
      for (j in 1:blk_sz){
        blk[i,j] <- sig2 * rho^(abs(i-j))
      }
    }
    
    mat <- as.matrix( bdiag(replicate(p/blk_sz, blk, simplify=FALSE)) )
  }
  else if(structure == "blockCS"){
    blk <- matrix(NA, blk_sz, blk_sz)
    for (i in 1:blk_sz){
      for (j in 1:blk_sz){
        blk[i,j] <- sig2 * ((rho - 1) * as.numeric(i != j) + 1)
      }
    }
    
    mat <- as.matrix( bdiag(replicate(p/blk_sz, blk, simplify=FALSE)) )
  }
  else if(grepl("\\.csv$", structure)){
    f <- read.csv(structure, header=TRUE)[ , -1]
    colnames(f) <- NULL
    mat <- as.matrix(f)
  }
  else{ mat <- matrix(NA, p, p) }
  
  return(mat)
}

get_elbow <- function(n, p, runs, Sig_xx, Sig_uu, sig2e, s_0, k, mu=0, family,
                      d_grid, beta_rand=FALSE, beta_fixed, nlambda, of){
  # create vector to store average number of nonzeroes
  NZ <- rep(0, length(d_grid))
  for (r in 1:runs){
    # print every 25 runs as progress indicator
    if (r %% 25 == 0){
      cat("\nprogress update: run ", r, "\n", file=of, append=TRUE)
    }
    
    # generate active set index and true coefficient vector
    S_0 <- sample(1:p, s_0)
    beta_0 <- rep(0, p)
    if (beta_rand){
      if (family == "gaussian"){
        beta_0[S_0] <- rnorm(s_0, mean=0, sd=2)
      } else {
        beta_0[S_0] <- rnorm(s_0, mean=0, sd=5)
      }
    } else {
      if (family == "gaussian"){
        beta_0[S_0] <- beta_fixed
      } else {
        beta_0[S_0] <- beta_fixed
      }
    }
    
    # generate true predictors
    X <- mvrnorm(n, mu=rep(0,p), Sigma=Sig_xx)
    
    # generate response
    if (family == "binomial"){
      mu <- -c(mu_x*sum(beta_0))
      
      z <- mu + X %*% beta_0
      pr <- 1/(1+exp(-z))
      y <- rbinom(n, 1, pr)
    } else if (family == "gaussian"){
      e <- rnorm(n, 0, sqrt(sig2e))
      y <- mu + X %*% beta_0 + e
    }
    
    if (k==1){
      # generate error-prone predictors.
      # if k = 1, we assume the matrices to estimate are known.
      U <- mvrnorm(n, mu=rep(0,p), Sigma=Sig_uu)
      W_bar <- X + U
      W_bar <- scale(W_bar, center=TRUE, scale=FALSE)
      
      SCov_uu <- Sig_uu
    } else {
      # generate error-prone predictors, store replicates in a list. Get average
      # of replicates as well.
      W_list <- list()
      W_bar <- matrix(0, n, p)
      for (i in 1:k){
        W_list[[i]] <- X + mvrnorm(n, mu=rep(0,p), Sigma=Sig_uu)
        W_bar <- W_bar + W_list[[i]]
      }
      W_bar <- W_bar / k
      
      # estimate measurement error variances (diagonal matrix)
      svar2u <- rep(0, p)
      for (i in 1:p){
        for (j in 1:k){
          svar2u[i] <- svar2u[i] + sum( (W_list[[j]][,i] - W_bar[,i])^2 )
        }
      }
      svar2u <- svar2u / (n*(k-1))
      SCov_uu <- diag(svar2u)
      
      W_bar <- scale(W_bar, center=TRUE, scale=FALSE)
    }
    
    # Naive LASSO
    nl_fit <- cv.glmnet(W_bar, y, intercept=TRUE, standardize=TRUE,
                        family=family, nfolds=10)
    # get l1 norm of naive coefficient estimates to use for regularization
    # parameter for CS Lasso, as described in (Sorensen et al., 2015)
    nl.norm <- sum(abs(
      as.matrix(coef(nl_fit, s=nl_fit$lambda.min))[2:(p+1)]
    ))
    if (nl.norm == 0){
      cat("NL norm is 0. Rounding to 0.1\n", file=of, append=TRUE)
      nl.norm <- 0.1
    } # make small value instead
    R_grid <- d_grid * nl.norm
    
    # CS LASSO
    ccl_fit <- hdme::corrected_lasso(W_bar, y, SCov_uu/k, family=family,
                                     radii=R_grid)
    NZ <- NZ + coef(ccl_fit)$nonzeros
  }
  
  return ( NZ / runs )
}


#############################################
# R^2 and Prediction error?
#############################################
# computeR2 <- function(y, yhat, s){
#   R2 <- 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
#   adjR2 <- 1 - (1 - R2) * (length(y) - 1) / (length(y) - s - 1)
#   return(list(R2 = R2, adjR2 = adjR2))
# }

pre_err <- function(y, X, W, mu, beta, mu0, beta0, Sig, s, family){
  if (family == "gaussian") {
    yhat <- mu + X %*% beta

    R2_1 <- 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
    R2_2 <- 1 - (1 - R2_1) * (length(y) - 1) / (length(y) - s - 1)

    naive <- mean(abs(y - mu - X %*% beta))
    mserr <- mean(abs(y - mu - W %*% beta))
    # coco <- t(beta - beta0) %*% Sig %*% (beta - beta0)
    coco <- mean(abs(as.vector(X %*% (beta - beta0))))
  } else {
    phat_ms <- 1 / (1 + exp(-mu - W %*% beta))
    phat_nv <- 1 / (1 + exp(-mu - X %*% beta))
    phat_t <- 1 / (1 + exp(-mu0 - X %*% beta0))
    phat_0 <- mean(y)

    D_null <- (-2) * sum(y * log(phat_0) + (1 - y) * log(1 - phat_0))
    D_fitted <- (-2) * sum(y * log(phat_nv) + (1 - y) * log(1 - phat_nv))

    R2_1 <- (D_null - D_fitted) / D_null
    R2_2 <- mean(y * phat_nv) - mean((1 - y) * phat_nv)

    naive <- mean(abs(y - phat_nv))
    mserr <- mean(abs(y - phat_ms))
    coco <- mean(abs(phat_nv - phat_t))
  }
  return(list(R2_1 = R2_1, R2_2 = R2_2, 
              naive = naive, mserr = mserr, coco = coco))
}

solve_mu_logistic <- function(sum_y, Xbeta, mu_start, 
                              max_iter = 100, tol = 1e-4) {
  mu <- mu_start
  mu_old <- mu_start
  for (i in 1:max_iter) {
    p <- 1 / (1 + exp(-mu_old - Xbeta))
    phi <- p * (1 - p)
    mu <- mu_old + (sum_y - sum(p)) / sum(phi)
    if (sum(abs(mu - mu_old)) < tol) {
      return(mu)
    }
    mu_old <- mu
  }
  return(mu)
}
