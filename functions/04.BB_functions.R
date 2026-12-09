# ============================================================
# 04.BB_functions.R
# ------------------------------------------------------------
# Essential functions for Simulation and Data Application under the
# Binary Outcome + Binary Mediator setting.
#
# This script defines:
#   1. Data generation procedure (Surv.sim.bb)
#   2. True effect calculation (CMA.bb)
#   3. Bias-correction estimation (BCA.bb)
#
# Usage:
# - Used in both Simulation and Data Application analyses
#   when both the outcome and the mediator are binary.
#
# Model setup:
#   X  ~ N(0, 1)
#   U  ~ U(0, 10)
#   (Both M and Y are binary via logistic models.)
#
# Dependencies:
# - Requires 00.basic_functions.R 
# ============================================================

source('./functions/00.basic_functions.R')

# ------------------------------------------------------------
# 1. Data Generation Function
# ------------------------------------------------------------
# Generate data for the Binary Outcome + Binary Mediator setting.
# Inputs:
#   n      : sample size
#   beta   : parameter vector for the outcome (logistic) model
#   theta  : parameter vector for the mediator (logistic) model
# Output:
#   list with simulated design matrix x = [X, M, U] and outcome y
# Notes:
#   - beta3: interaction effect between exposure X and mediator M
#   - beta4, th2: coefficients for baseline covariates U
# ------------------------------------------------------------
Surv.sim.bb <- function(n, beta, theta) {
  p <- length(beta); q <- length(theta)
  beta0 <- beta[1]; beta1 <- beta[2]; beta2 <- beta[3]; beta3 <- beta[4]; beta4 <- beta[5:p]
  th0 <- theta[1]; th1 <- theta[2]; th2 <- theta[3:q]
  
  beta4 <- matrix(beta4, nrow = 1)
  th2   <- matrix(th2, nrow = 1)
  
  # Exposure variable X
  X <- rnorm(n, 0, sqrt(1))
  
  # Baseline covariates U : Assume that dim(U)=1 in this simulation study. 
  if (p == 5) {
    U <- runif(n, 0, 1) * 10
  } else if (p > 5) {
    for (i in 1:(p - 4)) {
      assign(paste0("U", i), runif(n, 0, 1) * 10, envir = .GlobalEnv)
    }
    U_names <- paste0("U", 1:(p - 4))
    U <- do.call(cbind, lapply(U_names, function(name) get(name, envir = .GlobalEnv)))
    colnames(U) <- U_names
  }
  
  ## Mediator model (binary mediator via logistic link)
  M <- rbinom(n, size = 1, prob = 1 / (1 + exp(-th0 - th1 * X - th2 %*% t(U))))
  
  ## Outcome model (binary outcome via logistic link)
  Y <- rbinom(n, size = 1, prob = 1 / (1 + exp(-beta0 - beta1 * X - beta2 * M - beta3 * X * M - beta4 %*% t(U))))
  
  x <- cbind(X, M, U)
  list(x = x, y = Y)
}


# ------------------------------------------------------------
# 2. True Value Calculation Function
# ------------------------------------------------------------
# Compute true values of NDE, NIE, and MP based on model parameters.
# Inputs:
#   beta, th : true parameter vectors
#   u        : covariate values
#   x1, x2   : exposure levels
# Output:
#   list(NIE, NDE, MP)
# Notes:
#   - Logistic models for both mediator and outcome yield closed-form expressions below.
# ------------------------------------------------------------
CMA.bb <- function(beta, th, u, x1, x2) {
  p <- length(beta); q <- length(th)
  beta0 <- beta[1]; beta1 <- beta[2]; beta2 <- beta[3]; beta3 <- beta[4]; beta4 <- beta[5:p]
  th0 <- th[1]; th1 <- th[2]; th2 <- th[3:q]
  
  beta4 <- matrix(beta4, nrow = 1)
  th2   <- matrix(th2, nrow = 1)
  
  NDE <- exp(beta1 * (x1 - x2)) * {
    (1 + exp(beta2 + beta3 * x1 + th0 + th1 * x2 + th2 %*% t(u))) /
      (1 + exp(beta2 + beta3 * x2 + th0 + th1 * x2 + th2 %*% t(u)))
  }
  NIE <- {
    (1 + exp(th0 + th1 * x2 + th2 %*% t(u))) /
      (1 + exp(th0 + th1 * x1 + th2 %*% t(u)))
  } * {
    (1 + exp(beta2 + beta3 * x1 + th0 + th1 * x1 + th2 %*% t(u))) /
      (1 + exp(beta2 + beta3 * x1 + th0 + th1 * x2 + th2 %*% t(u)))
  }
  MP <- log(NIE) / (log(NDE) + log(NIE))
  
  list(NIE = NIE, NDE = NDE, MP = MP)
}


# ------------------------------------------------------------
# 3. Bias-Correction Function (Binary Outcome + Binary Mediator)
# ------------------------------------------------------------
# Correct each complete NDE and NIE once, including cross-factor covariance.
# Apply ratio-form bias-correction (BC1 and BC2) to the mediation proportion (MP).
# Inputs:
#   beta, th : parameter vectors
#   u        : covariate data (coerced to numeric vector)
#   x1, x2   : exposure levels
#   COV      : covariance matrix of estimators
# Output:
#   list of NDE, NIE, MP and their BC variants
# ------------------------------------------------------------
# [PERFORMANCE] Reuse original, coefficient-independent matrices.
FAST_BCA_matrices_bb <- local({
  .cache <- new.env(hash = TRUE, parent = emptyenv())
  function(len_c, u, x1, x2) {
    .parameters <- c(as.numeric(len_c), as.numeric(u), as.numeric(x1), as.numeric(x2))
    # For non-finite inputs, avoid caching to preserve the original error/NA behavior.
    .key <- if (all(is.finite(.parameters))) paste(formatC(.parameters, digits = 17L, format = "g"), collapse = ":") else NULL
    if (!is.null(.key) && exists(.key, envir = .cache, inherits = FALSE))
      return(get(.key, envir = .cache, inherits = FALSE))
    # Non-symmetric matrices for quadratic forms
    E_D1_bb<-t(matrix(c(0,0,1,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    E_D2_bb<-t(matrix(c(0,0,0,1,x1,c(rep(0,len_c)),1,x2,u,
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    E_D3_bb<-t(matrix(c(0,0,0,1,x2,c(rep(0,len_c)),1,x2,u,
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    
    E_I1_bb<-t(matrix(c(0,0,0,0,0,c(rep(0,len_c)),1,x2,u,
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    E_I2_bb<-t(matrix(c(0,0,0,0,0,c(rep(0,len_c)),1,x1,u,
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    E_I3_bb<-t(matrix(c(0,0,0,1,x1,c(rep(0,len_c)),1,x1,u,
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                        rep(c(0,0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c))),len_c)),
                      ncol=1+6+len_c*2))
    
    # Derivative matrix d(eta1)/d(eta)
    temp_1<-c(0,0,0,0,diag(len_c)[1,],0,0,c(rep(0,len_c)))
    if(len_c>1){
      for(i in 2:len_c){
        temp2_1<-c(0,0,0,0,diag(len_c)[i,],0,0,c(rep(0,len_c)))
        temp_1<-c(temp_1,temp2_1)
      }
    }
    temp_2<-c(0,0,0,0,c(rep(0,len_c)),0,0,diag(len_c)[1,])
    if(len_c>1){
      for(i in 2:len_c){
        temp2_2<-c(0,0,0,0,c(rep(0,len_c)),0,0,diag(len_c)[i,])
        temp_2<-c(temp_2,temp2_2)
      }
    }
    d_eta1_eta<-t(matrix(c(0,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                           1,0,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                           0,1,0,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                           0,0,1,0,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                           0,0,0,1,c(rep(0,len_c)),0,0,c(rep(0,len_c)),
                           temp_1,
                           0,0,0,0,c(rep(0,len_c)),1,0,c(rep(0,len_c)),
                           0,0,0,0,c(rep(0,len_c)),0,1,c(rep(0,len_c)),
                           temp_2),
                         ncol=1+6+len_c*2))
    .result <- list(E_D1_bb = E_D1_bb, E_D2_bb = E_D2_bb, E_D3_bb = E_D3_bb, E_I1_bb = E_I1_bb, E_I2_bb = E_I2_bb, E_I3_bb = E_I3_bb, d_eta1_eta = d_eta1_eta)
    if (!is.null(.key)) assign(.key, .result, envir = .cache)
    .result
  }
})

# Apply the existing generic ratio correction to ordinary numerator and
# denominator components, including their complete exponential derivatives.
BB_ratio_BC_fnt <- function(COV,
                            h_a, h_a_df1, h_a_df2,
                            h_b, h_b_df1, h_b_df2,
                            b_eta = NULL, n = NULL) {
  exp_a <- as.numeric(exp(h_a))
  exp_b <- as.numeric(exp(h_b))
  h1 <- 1 + exp_a
  h2 <- 1 + exp_b
  h1_df1 <- exp_a * h_a_df1
  h1_df2 <- exp_a * (h_a_df2 + crossprod(h_a_df1))
  h2_df1 <- exp_b * h_b_df1
  h2_df2 <- exp_b * (h_b_df2 + crossprod(h_b_df1))
  list(
    BC1 = ratio_BC1_fnt(COV, h1, h2, h1_df1, h1_df2, h2_df1, h2_df2,
                        b_eta = b_eta, n = n),
    BC2 = ratio_BC2_fnt(COV, h1, h2, h1_df1, h1_df2, h2_df1, h2_df2,
                        b_eta = b_eta, n = n)
  )
}

BCA.bb <- function(beta, th, u, x1, x2, COV, b_eta = NULL, n = NULL) {
  p <- length(beta); q <- length(th)
  beta0 <- beta[1]; beta1 <- beta[2]; beta2 <- beta[3]; beta3 <- beta[4]; beta4 <- beta[5:p]
  th0 <- th[1]; th1 <- th[2]; th2 <- th[3:q]
  
  beta4 <- matrix(beta4,nrow=1) 
  th2   <- matrix(th2,nrow=1) 
  u     <- unlist(u)  # Convert to numeric vector
  
  # --------------------------------------------------------
  # Matrix construction
  # --------------------------------------------------------
  len_c <- length(beta[5:p])
  
  .fast_matrices <- FAST_BCA_matrices_bb(len_c, u, x1, x2)
  E_D1_bb <- .fast_matrices$E_D1_bb
  E_D2_bb <- .fast_matrices$E_D2_bb
  E_D3_bb <- .fast_matrices$E_D3_bb
  E_I1_bb <- .fast_matrices$E_I1_bb
  E_I2_bb <- .fast_matrices$E_I2_bb
  E_I3_bb <- .fast_matrices$E_I3_bb
  
  eta<-c(beta,th)
  eta_1<-c(1,eta)
  
  d_eta1_eta <- .fast_matrices$d_eta1_eta
  
  # --------------------------------------------------------
  # NDE, NIE calculation
  # --------------------------------------------------------
  h_bb_D1 <- t(eta_1) %*% E_D1_bb %*% eta_1
  h_bb_D2 <- t(eta_1) %*% E_D2_bb %*% eta_1
  h_bb_D3 <- t(eta_1) %*% E_D3_bb %*% eta_1  
  h_bb_I1 <- t(eta_1) %*% E_I1_bb %*% eta_1  
  h_bb_I2 <- t(eta_1) %*% E_I2_bb %*% eta_1  
  h_bb_I3 <- t(eta_1) %*% E_I3_bb %*% eta_1
  
  # Derivatives of components (for BC)
  h_bb_D1_df1 <- t(eta_1) %*% {E_D1_bb+t(E_D1_bb)} %*% d_eta1_eta
  h_bb_D1_df2 <- t(d_eta1_eta) %*% {E_D1_bb+t(E_D1_bb)} %*% d_eta1_eta
  h_bb_D2_df1 <- t(eta_1) %*% {E_D2_bb+t(E_D2_bb)} %*% d_eta1_eta
  h_bb_D2_df2 <- t(d_eta1_eta) %*% {E_D2_bb+t(E_D2_bb)} %*% d_eta1_eta
  h_bb_D3_df1 <- t(eta_1) %*% {E_D3_bb+t(E_D3_bb)} %*% d_eta1_eta
  h_bb_D3_df2 <- t(d_eta1_eta) %*% {E_D3_bb+t(E_D3_bb)} %*% d_eta1_eta
  h_bb_I1_df1 <- t(eta_1) %*% {E_I1_bb+t(E_I1_bb)} %*% d_eta1_eta
  h_bb_I1_df2 <- t(d_eta1_eta) %*% {E_I1_bb+t(E_I1_bb)} %*% d_eta1_eta
  h_bb_I2_df1 <- t(eta_1) %*% {E_I2_bb+t(E_I2_bb)} %*% d_eta1_eta
  h_bb_I2_df2 <- t(d_eta1_eta) %*% {E_I2_bb+t(E_I2_bb)} %*% d_eta1_eta
  h_bb_I3_df1 <- t(eta_1) %*% {E_I3_bb+t(E_I3_bb)} %*% d_eta1_eta
  h_bb_I3_df2 <- t(d_eta1_eta) %*% {E_I3_bb+t(E_I3_bb)} %*% d_eta1_eta
  
  #---------------------
  # (1) NDE
  #---------------------
  # Ordinary NDE (product of an exponential term and a logistic ratio)
  exp_ratio_bbD2D3<-exponential_ratio_fnt_2(exp(h_bb_D2),exp(h_bb_D3))
  NDE <- exp(h_bb_D1*(x1-x2))*exp_ratio_bbD2D3;NDE
  
  # Correct the complete NDE below, after its ordinary log derivatives are available.
  
  #---------------------
  # (2) NIE
  #---------------------
  # Ordinary NIE (product of two logistic ratios)
  exp_ratio_bbI1I2<-exponential_ratio_fnt_2(exp(h_bb_I1),exp(h_bb_I2))
  exp_ratio_bbI3D2<-exponential_ratio_fnt_2(exp(h_bb_I3),exp(h_bb_D2))
  NIE <- exp_ratio_bbI1I2*exp_ratio_bbI3D2;NIE
  
  # Correct the complete NIE below, after its ordinary log derivatives are available.
  
  #---------------------
  # (3) MP = NIE / (NDE + NIE)
  #---------------------
  # Helper ratios and derivatives for log(NDE), log(NIE)
  
  ## log(NDE) derivation
  exp_ratio_bbD1<-exponential_ratio_fnt(exp(h_bb_D1))
  exp_ratio_bbD2<-exponential_ratio_fnt(exp(h_bb_D2))
  exp_ratio_bbD3<-exponential_ratio_fnt(exp(h_bb_D3))
  
  log_NDE_bb_df1<-function(exp_ratio_bbD2,exp_ratio_bbD3){
    h_bb_D1_df1*(x1-x2) + h_bb_D2_df1*exp_ratio_bbD2 - h_bb_D3_df1*exp_ratio_bbD3} 
  log_NDE_bb_df2<-function(exp_ratio_bbD2,exp_ratio_bbD3){
    h_bb_D1_df2*(x1-x2) + h_bb_D2_df2*exp_ratio_bbD2 - h_bb_D3_df2*exp_ratio_bbD3 +
      #
      t(h_bb_D2_df1) %*% h_bb_D2_df1*exp_ratio_bbD2 - 
      t(h_bb_D2_df1) %*% h_bb_D2_df1*(exp_ratio_bbD2)^2 -
      #
      t(h_bb_D3_df1) %*% h_bb_D3_df1*exp_ratio_bbD3 + 
      t(h_bb_D3_df1) %*% h_bb_D3_df1*(exp_ratio_bbD3)^2}
  
  ## log(NIE) derivation
  exp_ratio_bbI1<-exponential_ratio_fnt(exp(h_bb_I1))
  exp_ratio_bbI2<-exponential_ratio_fnt(exp(h_bb_I2))
  exp_ratio_bbI3<-exponential_ratio_fnt(exp(h_bb_I3))
  
  log_NIE_bb_df1<-function(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2){
    h_bb_I1_df1*exp_ratio_bbI1 - h_bb_I2_df1*exp_ratio_bbI2 +
      h_bb_I3_df1*exp_ratio_bbI3 - h_bb_D2_df1*exp_ratio_bbD2}
  log_NIE_bb_df2<-function(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2){
    h_bb_I1_df2*exp_ratio_bbI1 - h_bb_I2_df2*exp_ratio_bbI2 + 
      h_bb_I3_df2*exp_ratio_bbI3 - h_bb_D2_df2*exp_ratio_bbD2 +
      #
      t(h_bb_I1_df1) %*% h_bb_I1_df1*exp_ratio_bbI1 - 
      t(h_bb_I1_df1) %*% h_bb_I1_df1*(exp_ratio_bbI1)^2 -
      #
      t(h_bb_I2_df1) %*% h_bb_I2_df1*exp_ratio_bbI2 + 
      t(h_bb_I2_df1) %*% h_bb_I2_df1*(exp_ratio_bbI2)^2 +
      #
      t(h_bb_I3_df1) %*% h_bb_I3_df1*exp_ratio_bbI3 - 
      t(h_bb_I3_df1) %*% h_bb_I3_df1*(exp_ratio_bbI3)^2 -
      #
      t(h_bb_D2_df1) %*% h_bb_D2_df1*exp_ratio_bbD2 + 
      t(h_bb_D2_df1) %*% h_bb_D2_df1*(exp_ratio_bbD2)^2}
  
  # MP and bias-corrected MP inputs
  h1_bb <- log(NIE)
  h2_bb <- log(NDE)+log(NIE)
  MP <- h1_bb/h2_bb ;MP
  
  # The MP base, scalar components, gradients, and Hessians are all ORDINARY.
  
  # Ordinary derivatives include the complete exponential and ratio curvature.
  h1_bb_df1<-log_NIE_bb_df1(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2)
  h1_bb_df2<-log_NIE_bb_df2(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2)
  h2_bb_df1<-log_NDE_bb_df1(exp_ratio_bbD2,exp_ratio_bbD3)+
    log_NIE_bb_df1(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2)
  h2_bb_df2<-log_NDE_bb_df2(exp_ratio_bbD2,exp_ratio_bbD3)+
    log_NIE_bb_df2(exp_ratio_bbI1,exp_ratio_bbI2,exp_ratio_bbI3,exp_ratio_bbD2)
  
  # Complete-NDE relative bias: A_exp^(bbD1) + A_R^(bb,D2,D3)
  # plus (x1-x2) h_D1' COV [log{(1+exp(h_D2))/(1+exp(h_D3))}]'^T.
  # Using F''/F = (log F)'' + (log F)'^T (log F)' includes this
  # cross-factor covariance exactly once, with all inputs ordinary.
  nde_df1 <- log_NDE_bb_df1(exp_ratio_bbD2, exp_ratio_bbD3)
  nde_df2 <- log_NDE_bb_df2(exp_ratio_bbD2, exp_ratio_bbD3)
  nde_coef_bias <- if (is.null(b_eta)) 0 else
    as.numeric(nde_df1 %*% b_eta) / n
  A_NDE <- as.numeric(
    nde_coef_bias + 0.5 * tr(
      (nde_df2 + crossprod(nde_df1)) %*% COV
    )
  )
  NDE_bc1 <- as.numeric(NDE * (1 - A_NDE))
  NDE_bc2 <- if (isTRUE(A_NDE >= 0)) {
    as.numeric(NDE / (1 + A_NDE))
  } else NDE_bc1

  # Complete-NIE relative bias. For F = NIE, F'/F = (log F)' and
  # F''/F = (log F)'' + (log F)'^T (log F)'. This is exactly
  # A_R^(bb,I1,I2) + A_R^(bb,I3,D2) + the log-gradient covariance term.
  # The ordinary derivatives above already include both ratio factors.
  nie_coef_bias <- if (is.null(b_eta)) 0 else
    as.numeric(h1_bb_df1 %*% b_eta) / n
  A_R_NIE <- as.numeric(
    nie_coef_bias + 0.5 * tr(
      (h1_bb_df2 + crossprod(h1_bb_df1)) %*% COV
    )
  )
  NIE_bc1 <- as.numeric(NIE * (1 - A_R_NIE))
  NIE_bc2 <- if (isTRUE(A_R_NIE >= 0)) {
    as.numeric(NIE / (1 + A_R_NIE))
  } else NIE_bc1

  # Ratio-form BC1 and BC2 for MP, with ordinary MP as the multiplier.
  MP_bc1 <- ratio_BC1_fnt(
    COV, h1_bb, h2_bb,
    h1_bb_df1, h1_bb_df2,
    h2_bb_df1, h2_bb_df2,
    b_eta = b_eta, n = n, MP_base = MP)
  MP_bc2 <- ratio_BC2_fnt(
    COV, h1_bb, h2_bb,
    h1_bb_df1, h1_bb_df2,
    h2_bb_df1, h2_bb_df2,
    b_eta = b_eta, n = n, MP_base = MP)
  
  list(
    NIE = NIE, NDE = NDE,
    MP = MP,
    NIE_BC1 = NIE_bc1,
    NIE_BC2 = NIE_bc2,
    NDE_BC1 = NDE_bc1,
    NDE_BC2 = NDE_bc2,
    MP_BC1 = MP_bc1,
    MP_BC2 = MP_bc2
  )
}


# [PERFORMANCE] Compile original estimator arithmetic once per R session.
BCA.bb <- compiler::cmpfun(BCA.bb)
