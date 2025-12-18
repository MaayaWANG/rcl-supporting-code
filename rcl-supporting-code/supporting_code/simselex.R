# Functions to implement SIMSELEX method
# The R codes are based on the Matlab codes provided by the authors of the
# SIMSELEX paper


simselex_simu <- function(W, y, B, SigU, lam, nfolds = 10,
                          family = "gaussian", tuning_param = NA){
  p <- ncol(W)
  L <- chol(SigU)
  theta <- sapply(1:B, function(b){
    # U <- rmvnorm(nrow(W), sigma = SigU)
    U <- matrix(rnorm(nrow(W) * p), nrow(W), p) %*% L
    Wlam <- W + sqrt(lam) * U
    # if tuning parameter is given, no cross-validation
    cvfit <- glmnet(Wlam, y, intecept = TRUE, standardize = TRUE,
                    family = family, lambda = tuning_param)
    # return(as.vector(coef(cvfit))[2:(p+1)])
    return(as.vector(coef(cvfit)))
  })
  rowMeans(theta)
}

cv.simselex_simu <- function(W, y, B, SigU, lam, nfolds = 10,
                             family = "gaussian"){
  p <- ncol(W)
  L <- chol(SigU)
  theta <- sapply(1:B, function(b){
    # U <- rmvnorm(nrow(W), sigma = SigU)
    U <- matrix(rnorm(nrow(W) * p), nrow(W), p) %*% L
    Wlam <- W + sqrt(lam) * U
    # cross-validation
    cvfit <- cv.glmnet(Wlam, y, intecept = TRUE, standardize = TRUE,
                       family = family, nfolds = nfolds)
    # return(as.vector(coef(cvfit, s=cvfit$lambda.1se))[2:(p+1)])
    if (family == "gaussian"){
      return(as.vector(coef(cvfit, s=cvfit$lambda.1se)))
    } 
    else{
      return(as.vector(coef(cvfit, s=cvfit$lambda.min)))
    }
  })
  rowMeans(theta)
}

# Try the code tomorrow!
simselex <- function(W, y, B, SigU, Lam,
                     tuning_param = NA, family = "gaussian",
                     nfolds = 10, nlambda = 50, 
                     tol = 1e-4, max_iter = 100){
  p <- ncol(W)
  # Naive Lasso estimates
  cvfit <- glmnet(W, y, intecept = TRUE, standardize = TRUE,
                  family = family, lambda = tuning_param)
  # bNAIVE <- as.vector(coef(cvfit))[2:(p+1)]
  bNAIVE <- as.vector(coef(cvfit))

  # simulation step
  theta_mats <- t(sapply(Lam, function(lam){
    simselex_simu(W, y, B, SigU, lam, nfolds, family, tuning_param)
  }))
  # Selection step based on group lasso
  Lam <- c(0, Lam)
  # theta_mat <- Matrix(rbind(bNAIVE, theta_mat), sparse = TRUE)
  Lam_mat <- cbind(1, Lam, Lam^2)
  colnames(Lam_mat) <- NULL

  n_tuning <- length(tuning_param)

  bSIMSELEXs <- sapply(1:n_tuning, function(i){
    index_start <- (i-1) * (p + 1) + 1
    index_finish <- i * (p + 1)
    theta_mat <- rbind(bNAIVE[index_start:index_finish], 
                       theta_mats[, index_start:index_finish])
    B2 <- group_fit(theta_mat, Lam_mat, nlambda, tol, max_iter)
    bSIMEX <- c(1, -1, 1) %*% B2

    # Extrapolation step done on the selected variables
    J <- which(bSIMEX != 0)
    theta_matJ <- theta_mat[, J, drop = FALSE]
    bSIMSELEX <- rep(0, ncol(bSIMEX))
    BETA <- qr.solve(Lam_mat, theta_matJ)
    bSIMSELEX[J] <- c(1, -1, 1) %*% BETA
    return(bSIMSELEX)
  })
  return(bSIMSELEXs)
}


cv.simselex <- function(W, y, B, SigU, Lam, family = "gaussian",
                        nfolds = 10, nlambda = 50, 
                        tol = 1e-4, max_iter = 100){
  # Naive Lasso estimates
  cvfit <- cv.glmnet(W, y, intecept = TRUE, standardize = TRUE,
                     family = family, nfolds = nfolds)
  # bNAIVE <- as.vector(coef(cvfit, s=cvfit$lambda.1se))[2:(p+1)]
  if (family == "gaussian"){
    bNAIVE <- as.vector(coef(cvfit, s=cvfit$lambda.1se))
  }
  else{
    bNAIVE <- as.vector(coef(cvfit, s=cvfit$lambda.min))
  }
  # simulation step
  theta_mat <- t(sapply(Lam, function(lam){
    cv.simselex_simu(W, y, B, SigU, lam, nfolds, family)
  }))
  # Selection step based on group lasso
  Lam <- c(0, Lam)
  # theta_mat <- Matrix(rbind(bNAIVE, theta_mat), sparse = TRUE)
  theta_mat <- rbind(bNAIVE, theta_mat)
  Lam_mat <- cbind(1, Lam, Lam^2)
  colnames(Lam_mat) <- NULL
  B2 <- group_fit(theta_mat, Lam_mat, nlambda, tol, max_iter)
  bSIMEX <- c(1, -1, 1) %*% B2

  # Extrapolation step done on the selected variables
  J <- which(bSIMEX != 0)
  theta_matJ <- theta_mat[, J, drop = FALSE]
  bSIMSELEX <- rep(0, ncol(bSIMEX))
  BETA <- qr.solve(Lam_mat, theta_matJ)
  bSIMSELEX[J] <- c(1, -1, 1) %*% BETA
  return(bSIMSELEX)
}

col_update <- function(omega, nu, gamma){
  max(0, 1 - gamma * nu / sqrt(sum(omega^2))) * omega
}


pg <- function(X, Y, tol = 1e-10, gamma, max_iter = 100){
  p <- ncol(Y)
  tXX <- t(X) %*% X
  tXY <- t(X) %*% Y
  B <- B_init <- solve(tXX, tXY)
  L <- max(eigen(tXX, only.values = TRUE, symmetric = TRUE)$values) / nrow(X)
  nu <- (1 / L) / 20
  conv <- FALSE
  iter <- 0
  diff <- 0
  while(conv == FALSE & iter < max_iter){
    diff_old <- diff
    B_old <- B
    # for (i in 1:p){
    #   # omega <- B[, i] + nu * t(X) %*% (Y[, i] - X %*% B[, i])
    #   omega <- B[, i] + nu * (tXY[, i] - tXX %*% B[, i])
    #   B[, i] <- max(0, 1 - gamma * nu / sqrt(sum(omega^2))) * omega
    # }
    Omega <- B + nu * (tXY - tXX %*% B) 
    B <- apply(Omega, 2, function(omega) { col_update(omega, nu, gamma) })

    iter <- iter + 1
    diff <- norm(B - B_old, "2")
    # If there is an increase in the magnitude of the difference, start
    # again but with a smaller step size \nu
    if (iter > 1 & abs(diff) > abs(diff_old)){
      # B <- solve(t(X) %*% X, t(X) %*% Y)
      B <- B_init
      conv <- FALSE
      nu <- nu / 5
    }
    else{
      iter <- iter + 1
    }
  }
  return(B)
}


group_fit <- function(Theta, Lambda, nlambda = 50,
                      tol = 1e-10, max_iter = 100){
  # Lambda <- cbind(1, lambda, lambda^2)
  # colnames(Lambda) <- NULL
  # m <- ncol(Lambda)
  # p <- ncol(Theta)
  
  LamThe <- t(Lambda) %*% Theta
  normLamThe <- apply(LamThe, 2, function(col) norm(col, type = "2"))
  
  lambda_max <- max(normLamThe) / nrow(Lambda)
  lambda_min <- 0.001 * lambda_max
  gamma_seq <- exp(seq(log(lambda_max), log(lambda_min), length.out = nlambda))
  
  # choosing tuning parameter fron cross-validation
  CV <- sapply(gamma_seq, function(gamma){
    # leave-one-out cross validation
    errors <- sapply(1:nrow(Theta), function(i){
      trainThe <- Theta[-i, , drop = FALSE]
      trainLam <- Lambda[-i, , drop = FALSE]
      B <- pg(trainLam, trainThe, tol, gamma, max_iter)
      norm(Theta[i, ] - Lambda[i, ] %*% B, type = "2")
    })
    mean(errors)
  })
  
  # Using one-standard-error rule
  f <- which(CV <= min(CV) + sd(CV))
  gamma <- gamma_seq[max(f)]
  
  est <- pg(Lambda, Theta, tol, gamma, max_iter)
  return(est)
}