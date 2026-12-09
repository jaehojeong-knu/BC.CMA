# ============================================================
# 00.basic_functions.R
# ------------------------------------------------------------
# This script defines utility functions commonly used in both 
# Simulation and Data Application analyses. 
# It provides bias-correction functions, covariance construction, 
# and data pre-processing utilities for result export.
#
# Note:
# - This file should be sourced at the beginning of all R scripts 
#   within the Simulation and Data Application folders.
# ============================================================

# ============================================================
# Libraries
# ============================================================
# install.packages(c(
#   "dplyr", "stringr", "data.table", "reshape2",
#   "ggplot2", "psych", "boot",
#   "medflex", "mediation", "detectseparation", "ggbreak"
# ))
suppressMessages({
  library(dplyr)
  library(reshape2)
  library(stringr)
  library(data.table)
  library(ggplot2)
  library(psych)
  library(medflex)
  library(mediation)
  library(boot)
  library(detectseparation)
  library(ggbreak)
})

# ------------------------------------------------------------
# Miscellaneous Utilities
# ------------------------------------------------------------

# Custom "not in" operator
`%!in%` <- function(x, y) !(x %in% y)


# ------------------------------------------------------------
# Covariance–Variance Matrix for Linear Regression
# ------------------------------------------------------------
VAR.C <- function(beta, th, u, sig.beta, sig.th) {
  p <- length(beta); q <- length(th); k <- length(u)
  COV <- matrix(0, nrow = p + q, ncol = p + q)
  
  COV[1:p, 1:p] <- sig.beta[c(1:(p - k - 1), p, (p - k):(p - 1)), c(1:(p - k - 1), p, (p - k):(p - 1))]
  COV[(p + 1):(p + q), (p + 1):(p + q)] <- sig.th
  
  COV
}


# ------------------------------------------------------------
# Bias-Correction Functions: Exponential Form
# ------------------------------------------------------------

# Ratio of exponential form
exponential_ratio_fnt <- function(exp_h_fnt) {
  as.numeric(exp_h_fnt / (1 + exp_h_fnt))
}

# Exponential corrections now include the leading MLE coefficient-bias term.
# b_eta = n * estimated coefficient bias, in the same order as the gradient.
# n = number of observations; kappa defaults to 1 for unit-scale exponentials.
# This shared function applies to CC, CB, BC, and BB (with case-specific b_eta).
# b_eta = NULL keeps the original curvature-only call backward-compatible;
# updated model-specific BCA functions should explicitly pass b_eta and n.
exponential_BC1_fnt <- function(COV, h_fnt, h_fnt_df1, h_fnt_df2,
                                b_eta = NULL, n = NULL, kappa = 1) {
  coef_bias <- 0
  if (!is.null(b_eta)) {
    if (is.null(n) || length(n) != 1L || !is.finite(n) || n <= 0 ||
        length(b_eta) != ncol(h_fnt_df1)) stop("Invalid n or b_eta in exponential BC1")
    coef_bias <- as.numeric(kappa * h_fnt_df1 %*% b_eta) / n
  }
  as.numeric(exp(kappa * h_fnt) * {
    1 - coef_bias - 0.5 * kappa^2 * (h_fnt_df1 %*% COV %*% t(h_fnt_df1)) -
      0.5 * kappa * tr(h_fnt_df2 %*% COV)
  })
}

# Exponential Bias Correction (BC2): use the total relative-bias adjustment.
# For A_exp >= 0 use the reciprocal; for A_exp < 0 retain BC1.
exponential_BC2_fnt <- function(COV, h_fnt, h_fnt_df1, h_fnt_df2,
                                b_eta = NULL, n = NULL, kappa = 1) {
  coef_bias <- 0
  if (!is.null(b_eta)) {
    if (is.null(n) || length(n) != 1L || !is.finite(n) || n <= 0 ||
        length(b_eta) != ncol(h_fnt_df1)) stop("Invalid n or b_eta in exponential BC2")
    coef_bias <- as.numeric(kappa * h_fnt_df1 %*% b_eta) / n
  }
  A_exp <- as.numeric(
    coef_bias + 0.5 * kappa^2 * (h_fnt_df1 %*% COV %*% t(h_fnt_df1)) +
      0.5 * kappa * tr(h_fnt_df2 %*% COV)
  )
  if (isTRUE(A_exp >= 0)) {
    return(as.numeric(exp(kappa * h_fnt) / (1 + A_exp)))
  }
  # Keep the identical BC1 result in the negative branch; NA/NaN propagate.
  exponential_BC1_fnt(COV, h_fnt, h_fnt_df1, h_fnt_df2,
                      b_eta = b_eta, n = n, kappa = kappa)
}

# ------------------------------------------------------------
# Bias-Correction Functions: Ratio of Exponential Forms
# ------------------------------------------------------------

# Alternative ratio of two exponential terms
exponential_ratio_fnt_2 <- function(exp_h_fnt1, exp_h_fnt2) {
  as.numeric((1 + exp_h_fnt1) / (1 + exp_h_fnt2))
}


# ------------------------------------------------------------
# Bias-Correction Functions: Ratio Form
# ------------------------------------------------------------

# Ratio BC1/BC2 applies directly to ordinary numerator/denominator functions.
# For MP in ALL cases, h1, h2, gradients, Hessians, and the leading ratio
# are evaluated from the same ordinary plug-in effects.
# CB/BB effect components also use ordinary functions for direct ratio BC.
# b_eta = n * coefficient bias, so divide its contribution by n exactly once.
# The optional arguments keep legacy model-specific callers compatible until updated.
ratio_BC1_fnt <- function(COV,
                          h1, h2,
                          h1_df1, h1_df2,
                          h2_df1, h2_df2,
                          b_eta = NULL, n = NULL, MP_base = NULL) {
  MP <- if (is.null(MP_base)) h1 / h2 else MP_base
  coef_bias <- 0
  if (!is.null(b_eta)) {
    if (is.null(n) || length(n) != 1L || !is.finite(n) || n <= 0 ||
        length(b_eta) != ncol(h1_df1)) stop("Invalid n or b_eta in ratio BC1")
    coef_bias <- as.numeric(
      (h1_df1 / as.numeric(h1) - h2_df1 / as.numeric(h2)) %*% b_eta
    ) / n
  }
  as.numeric(MP * {
    1 - coef_bias -
      tr(h1_df2 %*% COV) / (2 * h1) +
      (h1_df1 %*% COV %*% t(h2_df1)) / (h1 * h2) +
      tr(h2_df2 %*% COV) / (2 * h2) -
      (h2_df1 %*% COV %*% t(h2_df1)) / (h2^2)
  })
}

# Ratio Bias Correction (BC2): combine ALL signed relative-bias terms first.
# For A_R >= 0 use the reciprocal; for A_R < 0 retain BC1.
ratio_BC2_fnt <- function(COV,
                          h1, h2,
                          h1_df1, h1_df2,
                          h2_df1, h2_df2,
                          b_eta = NULL, n = NULL, MP_base = NULL) {
  MP <- if (is.null(MP_base)) h1 / h2 else MP_base
  coef_bias <- 0
  if (!is.null(b_eta)) {
    if (is.null(n) || length(n) != 1L || !is.finite(n) || n <= 0 ||
        length(b_eta) != ncol(h1_df1)) stop("Invalid n or b_eta in ratio BC2")
    coef_bias <- as.numeric(
      (h1_df1 / as.numeric(h1) - h2_df1 / as.numeric(h2)) %*% b_eta
    ) / n
  }
  A_R <- as.numeric(
    coef_bias + tr(h1_df2 %*% COV) / (2 * h1) -
      (h1_df1 %*% COV %*% t(h2_df1)) / (h1 * h2) -
      tr(h2_df2 %*% COV) / (2 * h2) +
      (h2_df1 %*% COV %*% t(h2_df1)) / (h2^2)
  )
  if (isTRUE(A_R >= 0)) {
    return(as.numeric(MP / (1 + A_R)))
  }
  # Branch on A_R, not on the sign/order of MP: ordinary MP may be negative.
  ratio_BC1_fnt(COV, h1, h2, h1_df1, h1_df2, h2_df1, h2_df2,
                b_eta = b_eta, n = n, MP_base = MP_base)
}

# ------------------------------------------------------------
# File Preprocessing Utilities
# ------------------------------------------------------------

# Function to reshape and prepare simulation results for CSV export
make_csvfile <- function(data) {
  df <- cbind(
    reshape2::melt(data[-1, c("Case", "N", "Est", "Est1", "Est2")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "Var", "Var1", "Var2")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "Bias", "Bias1", "Bias2")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "RBias", "RBias1", "RBias2")], id.vars = c("Case", "N")) %>%
      arrange(Case, N)
  ) %>% as.data.frame()
  
  df2 <- df[, c(1, 2, 3, 4, 8, 12, 16)]
  colnames(df2) <- c("Case", "N", "Method", "Est", "Var", "Bias", "RBias")
  
  return(df2)
}

# Function to reshape and prepare MP (mediation proportion) results for CSV export
make_csvfile_MP <- function(data) {
  df <- cbind(
    reshape2::melt(data[-1, c("Case", "N", "Est", "Est11", "Est12", "Est21", "Est22")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "Var", "Var11", "Var12", "Var21", "Var22")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "Bias", "Bias11", "Bias12", "Bias21", "Bias22")], id.vars = c("Case", "N")) %>%
      arrange(Case, N),
    reshape2::melt(data[-1, c("Case", "N", "RBias", "RBias11", "RBias12", "RBias21", "RBias22")], id.vars = c("Case", "N")) %>%
      arrange(Case, N)
  ) %>% as.data.frame()
  
  df2 <- df[, c(1, 2, 3, 4, 8, 12, 16)]
  colnames(df2) <- c("Case", "N", "Method", "Est", "Var", "Bias", "RBias")
  
  return(df2)
}


# ------------------------------------------------------------
# About outlying replications
# ------------------------------------------------------------

# Report complete or quasi-complete separation
has_separation <- function(formula, data) {
  diagnostic <- glm(
    formula, data = data, family = binomial(),
    method = detectseparation::detect_separation
  )
  # Inf diagnostic coefficients indicate complete or quasi-complete separation.
  any(is.infinite(coef(diagnostic)))
}




# ============================================================
# [PERFORMANCE] Shared low-level OLS / logistic MLE implementation
# Used by BOTH Main (serial/PSOCK) and Bootstrap (serial/PSOCK).
# Same design columns/order as the original model.matrix() for this
# numeric-only simulation: (Intercept), Xc, [Mc], Uc(s), [Xc:Mc].
# The fitting engines are the same ones called internally by lm()/glm().
# Statistical specifications, separation diagnostics and BCA are unchanged.
# Rank-deficient/nonconverged cases fall back to the original high-level fit.
# ============================================================
FAST_binomial_family <- stats::binomial()

FAST_design <- function(data, role) {
  # The original simulation supplies entirely numeric columns and no missing data.
  # For other applications, use lm()/glm() with their full formula processing.
  if (!is.data.frame(data) || !all(c("Yc", "Xc", "Mc") %in% names(data)) ||
      anyNA(data) || !all(vapply(data, is.numeric, logical(1L)))) return(NULL)
  unames <- names(data)[!(names(data) %in% c("Yc", "Xc", "Mc"))]
  if (length(unames) < 1L || anyDuplicated(names(data))) return(NULL)
  n <- nrow(data)
  k <- length(unames)
  if (role == "mediator") {
    X <- matrix(1, n, 2L + k)
    X[, 2L] <- data$Xc
    X[, 2L + seq_len(k)] <- as.matrix(data[, unames, drop=FALSE])
    colnames(X) <- c("(Intercept)", "Xc", unames)
    y <- data$Mc
  } else if (role == "outcome") {
    X <- matrix(1, n, 4L + k)
    X[, 2L] <- data$Xc
    X[, 3L] <- data$Mc
    X[, 3L + seq_len(k)] <- as.matrix(data[, unames, drop=FALSE])
    X[, 4L + k] <- data$Xc * data$Mc
    colnames(X) <- c("(Intercept)", "Xc", "Mc", unames, "Xc:Mc")
    y <- data$Yc
  } else stop("Unknown FAST model role")
  list(X=X, y=y)
}

# Reproduce the QR / chol2inv path used in summary.lm / summary.glm:
# do NOT invert X'WX directly, which is less numerically stable.
FAST_qr_covariance <- function(fit, X, dispersion) {
  p <- ncol(X)
  if (fit$rank != p || fit$df.residual <= 0L || !is.finite(dispersion))
    stop("Cannot construct full-rank QR covariance")
  Qr <- fit$qr
  R <- Qr$qr[seq_len(p),seq_len(p),drop=FALSE]
  cov_pivot <- chol2inv(R) * dispersion
  pivot <- Qr$pivot[seq_len(p)]
  covariance <- matrix(NA_real_,p,p,dimnames=list(colnames(X),colnames(X)))
  covariance[pivot,pivot] <- cov_pivot
  covariance
}

# Small response object preserving the exact coef()/summary()$coefficients[,1]
# and vcov() / summary()$sigma interface of the original scripts.
coef.FAST_fit_object <- function(object, ...) object$coefficients
vcov.FAST_fit_object <- function(object, ...) object$covariance
summary.FAST_fit_object <- function(object, ...) {
  list(coefficients=matrix(object$coefficients,ncol=1L,
                           dimnames=list(names(object$coefficients),"Estimate")),
       sigma=object$sigma)
}

FAST_fit_lm <- function(formula, data, role, design = NULL) {
  if (is.null(design)) design <- FAST_design(data, role)
  if (is.null(design)) return(stats::lm(formula, data=data))
  # Retain the original lm() numerical solver (lm.fit). Exceptions use lm().
  ans <- tryCatch({
    fit <- stats::lm.fit(x=design$X,y=design$y)
    if (fit$rank != ncol(design$X) || fit$df.residual <= 0L ||
        any(!is.finite(fit$coefficients))) stop("Non-full-rank linear model")
    # summary.lm calculates sigma = sqrt(RSS / df.residual), followed
    # by vcov.lm's sigma^2 multiplier. Preserve both rounding steps.
    sigma <- sqrt(sum(fit$residuals^2) / fit$df.residual)
    cov <- FAST_qr_covariance(fit,design$X,sigma^2)
    if (any(!is.finite(cov))) stop("Nonfinite linear covariance")
    structure(list(coefficients=fit$coefficients,covariance=cov,sigma=sigma),
              class="FAST_fit_object")
  },error=function(e) NULL)
  if (is.null(ans)) stats::lm(formula,data=data) else ans
}

FAST_fit_glm <- function(formula, data, role, design = NULL) {
  if (is.null(design)) design <- FAST_design(data, role)
  if (is.null(design)) return(stats::glm(formula,family=stats::binomial(),data=data))
  # glm() calls glm.fit() internally with binomial() and the same defaults.
  ans <- tryCatch({
    fit <- stats::glm.fit(x=design$X,y=design$y,family=FAST_binomial_family)
    if (fit$rank != ncol(design$X) || fit$df.residual <= 0L ||
        !isTRUE(fit$converged) || isTRUE(fit$boundary) ||
        any(!is.finite(fit$coefficients))) stop("Exceptional logistic fit")
    # Binomial GLM has fixed dispersion 1. QR factor is calculated by glm.fit.
    cov <- FAST_qr_covariance(fit,design$X,1)
    if (any(!is.finite(cov))) stop("Nonfinite logistic covariance")
    structure(list(coefficients=fit$coefficients,covariance=cov,sigma=NA_real_),
              class="FAST_fit_object")
  },error=function(e) NULL)
  if (is.null(ans)) stats::glm(formula,family=stats::binomial(),data=data) else ans
}

# ============================================================
# [PERFORMANCE: CB/BC/BB] Separation on a precomputed design matrix.
# Uses the same detectseparation solver and arguments as the optimized
# implementation. No legacy cross-checks or automatic mode switching.
# Fail visibly on an unsupported input or solver error rather than
# silently changing the statistical procedure.
# ============================================================
FAST_has_separation <- function(formula, data, role, design = NULL) {
  if (is.null(design)) design <- FAST_design(data, role)
  if (is.null(design)) stop("FAST_has_separation requires a compatible design matrix")
  diagnostic <- detectseparation::detect_separation(
    x = design$X, y = design$y,
    weights = rep.int(1, length(design$y)),
    offset = rep.int(0, length(design$y)),
    family = FAST_binomial_family,
    intercept = TRUE, singular.ok = TRUE
  )
  any(is.infinite(stats::coef(diagnostic)))
}

# SHARED CC/CB/BC/BB: Cordeiro--McCullagh first-order LOGISTIC MLE bias.
# For any logistic fit, returned b_hat satisfies E(beta_hat)-beta ~= b_hat/n.
# For Gaussian fits the leading coefficient bias is identically zero;
# FAST_joint_bias_coefficient() selects the appropriate model for each case.
# h_ii = w_i * x_i' (X' W X)^(-1) x_i,
# and (W xi)_i = h_ii * (pi_i - 1/2).
# Works with the FAST_design list/matrix or a standard glm with model.matrix.
FAST_logistic_bias_coefficient <- function(fit, design = NULL,
                                           covariance = stats::vcov(fit)) {
  X <- if (is.null(design)) stats::model.matrix(fit) else if (is.list(design)) {
    as.matrix(design$X)
  } else as.matrix(design)
  b <- stats::coef(fit)
  V <- as.matrix(covariance)
  if (is.null(X) || is.null(dim(X)) || !is.numeric(X) || !is.numeric(b) ||
      nrow(X) < 1L || ncol(X) != length(b) ||
      nrow(V) != length(b) || ncol(V) != length(b) ||
      any(!is.finite(X)) || any(!is.finite(b)) || any(!is.finite(V)))
    stop("Invalid design, coefficient, or covariance for logistic MLE bias")
  
  # Match design/covariance to the ACTUAL fitted coefficient order.
  if (!is.null(names(b)) && !is.null(colnames(X))) {
    if (!setequal(names(b), colnames(X)))
      stop("Logistic design columns do not match fitted coefficient names")
    X <- X[, names(b), drop = FALSE]
  }
  if (!is.null(names(b)) && !is.null(rownames(V)) && !is.null(colnames(V))) {
    if (!setequal(names(b), rownames(V)) || !setequal(names(b), colnames(V)))
      stop("Logistic covariance names do not match fitted coefficient names")
    V <- V[names(b), names(b), drop = FALSE]
  }
  
  pi_hat <- stats::plogis(drop(X %*% b))
  w <- pi_hat * (1 - pi_hat)
  h_ii <- w * rowSums((X %*% V) * X)
  as.numeric(nrow(X) * (V %*% crossprod(X, h_ii * (pi_hat - 0.5))))
}

# SHARED CC/CB/BC/BB: leading MLE bias coefficient of eta=(beta, gamma).
# Gaussian block(s) are zero; logistic block(s) use the formula above.
# CRITICAL: outcome model fitting order is typically
# (Intercept), Xc, Mc, Uc(s), Xc:Mc, but target beta order is
# (Intercept), Xc, Mc, Xc:Mc, Uc(s). Reorder the OUTCOME BIAS,
# not just the outcome coefficient estimator, before concatenating.
FAST_joint_bias_coefficient <- function(case_name, outcome_fit, mediator_fit,
                                        beta, th, outcome_design = NULL,
                                        mediator_design = NULL,
                                        outcome_cov = stats::vcov(outcome_fit),
                                        mediator_cov = stats::vcov(mediator_fit)) {
  case_name <- toupper(as.character(case_name))
  if (length(case_name) != 1L || !case_name %in% c("CC", "CB", "BC", "BB"))
    stop("Unknown case for joint MLE bias: expected CC, CB, BC, or BB")
  p <- length(beta); q <- length(th)
  b_beta <- numeric(p)
  b_gamma <- numeric(q)
  
  if (case_name %in% c("BC", "BB")) {
    raw_bias <- FAST_logistic_bias_coefficient(
      outcome_fit, design = outcome_design, covariance = outcome_cov)
    raw_names <- names(stats::coef(outcome_fit))
    target_names <- names(beta)
    if (!is.null(target_names) && !is.null(raw_names) &&
        length(target_names) == p && !anyDuplicated(target_names) &&
        setequal(target_names, raw_names)) {
      beta_order <- match(target_names, raw_names)
    } else {
      # Explicit fallback for the existing simulation's model matrix order.
      if (p < 4L || length(raw_bias) != p || is.null(raw_names) ||
          !identical(raw_names[1:3], c("(Intercept)", "Xc", "Mc")) ||
          raw_names[p] != "Xc:Mc")
        stop("Cannot identify outcome beta/bias coefficient order")
      beta_order <- c(1L, 2L, 3L, p,
                      if (p > 4L) seq.int(4L, p - 1L))
    }
    b_beta <- raw_bias[beta_order]
  }
  if (case_name %in% c("CB", "BB")) {
    b_gamma <- FAST_logistic_bias_coefficient(
      mediator_fit, design = mediator_design, covariance = mediator_cov)
    raw_names <- names(stats::coef(mediator_fit))
    target_names <- names(th)
    if (!is.null(target_names) && !is.null(raw_names) &&
        length(target_names) == q && !anyDuplicated(target_names) &&
        setequal(target_names, raw_names))
      b_gamma <- b_gamma[match(target_names, raw_names)]
  }
  if (length(b_beta) != p || length(b_gamma) != q ||
      any(!is.finite(b_beta)) || any(!is.finite(b_gamma)))
    stop("Invalid leading MLE bias coefficient vector")
  as.numeric(c(b_beta, b_gamma))
}

# Forward shared b_eta and n to case-specific BCA functions accepting both.
# All supplied CC/CB/BC/BB estimators accept these arguments; preserve the
# dispatcher interface for existing callers.
FAST_dispatch_BCA <- function(FUN, args, b_eta, n) {
  accepts <- c("b_eta", "n") %in% names(formals(FUN))
  if (any(accepts) && !all(accepts))
    stop("BCA function must accept both b_eta and n, or neither")
  if (all(accepts)) {
    args$b_eta <- b_eta
    args$n <- n
  }
  do.call(FUN, args)
}

# ============================================================
# [PERFORMANCE] Deterministic main-simulation evaluation for PSOCK workers.
# This helper is used only when main_workers > 1.
# ============================================================
FAST_main_one <- function(Dat, case_name, u, x1, x2) {
  Xc <- Dat$x[, 1]; Mc <- Dat$x[, 2]; Uc <- Dat$x[, 3:ncol(Dat$x)]
  Yc <- Dat$y
  data <- data.frame(Yc, Xc, Mc, Uc)
  if (is.null(colnames(Uc)) == TRUE) {
    med_formula <- as.formula("Mc ~ Xc + Uc")
    out_formula <- as.formula("Yc ~ Xc + Mc + Xc:Mc + Uc")
  } else if (is.null(colnames(Uc)) == FALSE) {
    med_formula <- as.formula(paste0("Mc ~ Xc + ", paste0(colnames(Uc), collapse = "+")))
    out_formula <- as.formula(paste0("Yc ~ Xc + Mc + Xc:Mc + ", paste0(colnames(Uc), collapse = "+")))
  }
  # All four cases share the same matrix reuse and low-level fit path.
  # CC does not need separation; CB/BC require one test; BB requires two.
  .fast_med <- FAST_design(data, "mediator")
  .fast_out <- FAST_design(data, "outcome")
  sep_med <- FALSE
  sep_out <- FALSE
  if (case_name %in% c("CB", "BB"))
    sep_med <- FAST_has_separation(med_formula, data, "mediator", .fast_med)
  if (case_name %in% c("BC", "BB"))
    sep_out <- FAST_has_separation(out_formula, data, "outcome", .fast_out)
  if (sep_med || sep_out) return(list(sep_med=sep_med, sep_out=sep_out, values=NULL))
  
  Med <- if (case_name %in% c("CB", "BB"))
    FAST_fit_glm(med_formula, data = data, role = "mediator", design = .fast_med)
  else FAST_fit_lm(med_formula, data = data, role = "mediator", design = .fast_med)
  if (any(is.na(coef(Med)))) return(list(sep_med=sep_med, sep_out=sep_out, values=NULL))
  th <- summary(Med)$coefficients[, 1]
  sig_theta <- vcov(Med)
  if (case_name %in% c("CC", "BC")) sig2_med <- summary(Med)$sigma^2
  
  Outcome <- if (case_name %in% c("BC", "BB"))
    FAST_fit_glm(out_formula, data = data, role = "outcome", design = .fast_out)
  else FAST_fit_lm(out_formula, data = data, role = "outcome", design = .fast_out)
  if (any(is.na(coef(Outcome)))) return(list(sep_med=sep_med, sep_out=sep_out, values=NULL))
  beta <- summary(Outcome)$coefficients[, 1]
  beta <- c(beta[1], beta[2], beta[3], beta[length(beta)], beta[4:(length(beta) - 1)])
  sig_beta <- vcov(Outcome)
  COV <- VAR.C(beta = beta, th = th, u = u, sig.beta = sig_beta, sig.th = sig_theta)
  # Identical shared construction for ALL four cases in PSOCK workers.
  # CC: 0_beta,0_gamma; CB: 0_beta,b_gamma;
  # BC: b_beta,0_gamma; BB: b_beta,b_gamma.
  # The beta block is aligned with the reordered 'beta' used in BCA.*.
  b_eta <- FAST_joint_bias_coefficient(
    case_name = case_name, outcome_fit = Outcome, mediator_fit = Med,
    beta = beta, th = th, outcome_design = .fast_out,
    mediator_design = .fast_med,
    outcome_cov = sig_beta, mediator_cov = sig_theta)
  # One generic dispatch passes the same bias vector and sample size to
  # the CC, CB, BC, and BB estimators in the parallel evaluation path.
  values <- switch(case_name,
                   CC = FAST_dispatch_BCA(BCA.cc,
                                          list(beta=beta, th=th, u=u, x1=x1, x2=x2, COV=COV),
                                          b_eta=b_eta, n=nrow(data)),
                   CB = FAST_dispatch_BCA(BCA.cb,
                                          list(beta=beta, th=th, u=u, x1=x1, x2=x2, COV=COV),
                                          b_eta=b_eta, n=nrow(data)),
                   BC = FAST_dispatch_BCA(BCA.bc,
                                          list(beta=beta, th=th, u=u, x1=x1, x2=x2, sig2=sig2_med, COV=COV),
                                          b_eta=b_eta, n=nrow(data)),
                   BB = FAST_dispatch_BCA(BCA.bb,
                                          list(beta=beta, th=th, u=u, x1=x1, x2=x2, COV=COV),
                                          b_eta=b_eta, n=nrow(data))
  )
  list(sep_med=sep_med, sep_out=sep_out, values=values)
}

FAST_main_batch <- function(datasets, case_name, u, x1, x2) {
  lapply(datasets, FAST_main_one, case_name=case_name, u=u, x1=x1, x2=x2)
}
