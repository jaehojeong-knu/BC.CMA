# Shared regression helpers; percentile bootstrap confidence intervals.
# Complete CB simulation copy with percentile-bootstrap NDE, NIE and MP coverage.
# Based on the original 02.CB_Simulation.R and the supplied CC CP script.
# Bootstrap sampling, estimators and failure handling retain the original settings.
# Output folders and CSV filenames are identical to the original CP script.
# A bootstrap separation or other failure yields an unavailable CI, not a redraw.

# ============================================================
# 02.CB_Simulation.R
# ------------------------------------------------------------
# Simulation script for Continuous Outcome and Binary Mediator case
# corresponding to Section 4.2 in the manuscript.
#
# This script performs:
#   1) Parameter setting and true-value calculation
#   2) Monte Carlo simulation for multiple sample sizes
#   3) Estimation of NDE, NIE, MP and their bias-corrected versions
#   4) Summary and visualization-ready data generation
#
# Dependencies:
#   - Requires 00.basic_functions.R and 02.CB_functions.R
# ============================================================

# [M5-CP] One native math thread per R process; inherited by PSOCK workers.
# The optional background launcher also sets these before R starts.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
           BLIS_NUM_THREADS = "1")

source('./functions/00.basic_functions.R')
source('./functions/02.CB_functions.R')

# [CP-1] Percentile-bootstrap settings and the two helper functions.
# Run this complete script with the GitHub project root as the working directory.
# The outer simulation retains all original N values and its original seed.
# Only the N values below receive bootstrap confidence intervals.
bootstrap_B <- 1000
alpha_tail <- 0.025
bootstrap_seed <- 2026
coverage_N_values <- c(200, 300, 600)

# [M5-CP] Budget for FOUR simultaneously running CP scripts.
# Reserve four physical cores for the main processes / interactive work.
# Default per script: floor((physical cores - 4) / 4), bounded to 1..4.
# If detection is unavailable, use 2; CMA_CP_WORKERS overrides per script.
.cp_cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
.cp_default_workers <- if (length(.cp_cores) == 1L && is.finite(.cp_cores)) {
  max(1L, min(4L, as.integer(floor((.cp_cores - 4L) / 4L))))
} else 2L
bootstrap_workers <- suppressWarnings(as.numeric(
  Sys.getenv("CMA_CP_WORKERS", unset = as.character(.cp_default_workers))))
stopifnot(length(bootstrap_workers) == 1L, is.finite(bootstrap_workers),
          bootstrap_workers >= 1L, bootstrap_workers <= .Machine$integer.max,
          bootstrap_workers == floor(bootstrap_workers))
bootstrap_workers <- as.integer(bootstrap_workers)

# One column corresponds to one estimator; all use the same resampled rows.
CP_columns <- c("NDE", "NDE_BC1", "NDE_BC2", "NIE", "NIE_BC1", "NIE_BC2", "MP", "MP_BC1", "MP_BC2")
CP_effects <- c(rep("NDE", 3), rep("NIE", 3), rep("MP", 3))
CP_methods <- c("Est", "Est1", "Est2", "Est", "Est1", "Est2", "Est", "Est1", "Est2")

# Refit both models and recalculate ALL estimators for one bootstrap sample.
# Separation is diagnosed only for the logistic model(s).
CB_bootstrap_estimates <- function(data_boot, med_formula, out_formula, u, x1, x2,
                                  design_med = NULL, design_out = NULL) {
  estimate_columns <- c("NDE", "NDE_BC1", "NDE_BC2", "NIE", "NIE_BC1", "NIE_BC2", "MP", "MP_BC1", "MP_BC2")
  result <- list(
    estimates = setNames(rep(NA_real_, length(estimate_columns)), estimate_columns),
    separation_mediator = NA,
    separation_outcome = FALSE
  )
  
  suppressWarnings(tryCatch({
    if (is.null(design_med)) design_med <- FAST_design(data_boot, "mediator")
    if (is.null(design_out)) design_out <- FAST_design(data_boot, "outcome")
    result$separation_mediator <- FAST_has_separation(med_formula, data_boot, "mediator", design_med)
    # Skip only after diagnosing the logistic model.
    if (isTRUE(result$separation_mediator) || isTRUE(result$separation_outcome))
      return(result)
    if (anyNA(c(result$separation_mediator, result$separation_outcome)))
      return(result)
    
    Med_boot <- FAST_fit_glm(med_formula, data = data_boot, role = "mediator", design = design_med)
    Outcome_boot <- FAST_fit_lm(out_formula, data = data_boot, role = "outcome", design = design_out)
    if (any(!is.finite(coef(Med_boot))) || any(!is.finite(coef(Outcome_boot))))
      return(result)
    
    th_boot <- coef(Med_boot)
    beta_boot <- coef(Outcome_boot)
    # Match the original estimator's coefficient order: intercept, X, M, X:M, U.
    beta_boot <- c(beta_boot[1], beta_boot[2], beta_boot[3],
                   beta_boot[length(beta_boot)], beta_boot[4:(length(beta_boot) - 1)])
    # Pass raw vcov matrices: VAR.C() itself reorders the outcome covariance.
    COV_boot <- VAR.C(beta = beta_boot, th = th_boot, u = u,
                      sig.beta = vcov(Outcome_boot), sig.th = vcov(Med_boot))
    if (any(!is.finite(COV_boot))) return(result)
    
    # Recompute b_eta = (0_beta, b_gamma) from this bootstrap refit.
    b_eta_boot <- FAST_joint_bias_coefficient(
      case_name = "CB", outcome_fit = Outcome_boot, mediator_fit = Med_boot,
      beta = beta_boot, th = th_boot,
      outcome_design = design_out, mediator_design = design_med,
      outcome_cov = vcov(Outcome_boot), mediator_cov = vcov(Med_boot))
    estimates <- BCA.cb(beta = beta_boot, th = th_boot, u = u,
                        x1 = x1, x2 = x2, COV = COV_boot,
                        b_eta = b_eta_boot, n = nrow(data_boot))
    # A nonfinite MP does not invalidate a finite NDE or NIE, or another MP method.
    result$estimates <- c(
      NDE = as.numeric(estimates$NDE),
      NDE_BC1 = as.numeric(estimates$NDE_BC1),
      NDE_BC2 = as.numeric(estimates$NDE_BC2),
      NIE = as.numeric(estimates$NIE),
      NIE_BC1 = as.numeric(estimates$NIE_BC1),
      NIE_BC2 = as.numeric(estimates$NIE_BC2),
      MP = as.numeric(estimates$MP),
      MP_BC1 = as.numeric(estimates$MP_BC1),
      MP_BC2 = as.numeric(estimates$MP_BC2)
    )
    result
  }, error = function(e) result))
}

# [SPEED-2] Evaluate one contiguous chunk of ORIGINAL bootstrap resamples.
# Only the repeated model fitting is parallelized. Statistical functions,
# coefficient ordering, failure handling and output columns are unchanged.
CB_bootstrap_chunk <- function(rows_list, data, med_formula, out_formula,
                               u, x1, x2, n_estimators) {
  # [SPEED] Original-sample design matrices computed only once per chunk.
  .base_med <- FAST_design(data, "mediator")
  .base_out <- FAST_design(data, "outcome")
  ans <- matrix(NA_real_, nrow = length(rows_list), ncol = n_estimators)
  sep_med <- rep(NA, length(rows_list))
  sep_out <- rep(NA, length(rows_list))
  for (k in seq_along(rows_list)) {
    data_boot <- data[rows_list[[k]], , drop = FALSE]
    .dmed <- if (is.null(.base_med)) NULL else list(
      X = .base_med$X[rows_list[[k]], , drop = FALSE], y = .base_med$y[rows_list[[k]]])
    .dout <- if (is.null(.base_out)) NULL else list(
      X = .base_out$X[rows_list[[k]], , drop = FALSE], y = .base_out$y[rows_list[[k]]])
    fit <- CB_bootstrap_estimates(data_boot, med_formula, out_formula, u, x1, x2,
                                    design_med = .dmed, design_out = .dout)
    ans[k, ] <- fit$estimates
    sep_med[k] <- fit$separation_mediator
    sep_out[k] <- fit$separation_outcome
  }
  list(estimates = ans, separation_mediator = sep_med,
       separation_outcome = sep_out)
}

# Percentile CI for each estimator: lower and upper bootstrap quantiles.
CB_percentile_bootstrap_CI <- function(data, point_estimate, med_formula, out_formula,
                                     u, x1, x2, bootstrap_B, alpha_tail, seed) {
  estimate_columns <- c("NDE", "NDE_BC1", "NDE_BC2", "NIE", "NIE_BC1", "NIE_BC2", "MP", "MP_BC1", "MP_BC2")
  stopifnot(length(u) == 1L, nrow(data) > 0L,
            length(bootstrap_B) == 1L, is.finite(bootstrap_B),
            bootstrap_B >= 2, bootstrap_B == as.integer(bootstrap_B),
            length(alpha_tail) == 1L, is.finite(alpha_tail),
            alpha_tail > 0, alpha_tail < 0.5,
            identical(names(point_estimate), estimate_columns))
  
  # Bootstrap draws must not change the RNG stream of the outer simulation.
  had_simulation_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_simulation_rng) simulation_rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_simulation_rng) assign(".Random.seed", simulation_rng, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  
  BOOT.estimates <- matrix(NA_real_, nrow = bootstrap_B, ncol = length(estimate_columns),
                           dimnames = list(NULL, estimate_columns))
  BOOT.separation_mediator <- rep(NA, bootstrap_B)
  BOOT.separation_outcome <- rep(NA, bootstrap_B)
  if (is.null(bootstrap_cluster)) {
    .base_med <- FAST_design(data, "mediator")
    .base_out <- FAST_design(data, "outcome")
    # Original serial path, exactly as before (bootstrap_workers = 1).
    for (b in seq_len(bootstrap_B)) {
      rows_boot <- sample.int(nrow(data), size = nrow(data), replace = TRUE)
      data_boot <- data[rows_boot, , drop = FALSE]
      .dmed <- if (is.null(.base_med)) NULL else list(
        X = .base_med$X[rows_boot, , drop = FALSE], y = .base_med$y[rows_boot])
      .dout <- if (is.null(.base_out)) NULL else list(
        X = .base_out$X[rows_boot, , drop = FALSE], y = .base_out$y[rows_boot])
      boot_result <- CB_bootstrap_estimates(data_boot, med_formula, out_formula, u, x1, x2,
                                            design_med = .dmed, design_out = .dout)
      BOOT.estimates[b, ] <- boot_result$estimates
      BOOT.separation_mediator[b] <- boot_result$separation_mediator
      BOOT.separation_outcome[b] <- boot_result$separation_outcome
    }
  } else {
    # [SPEED-3] Draw the SAME B resamples, in the SAME order, using the
    # original per-replication seed BEFORE sending fitting work to workers.
    # This preserves each bootstrap sample and the outer simulation RNG.
    rows_all <- lapply(seq_len(bootstrap_B), function(b)
      sample.int(nrow(data), size = nrow(data), replace = TRUE))
    
    # A few contiguous chunks, rather than 1,000 separate socket tasks.
    chunk_size <- ceiling(bootstrap_B / length(bootstrap_cluster))
    chunk_ids <- split(seq_len(bootstrap_B),
                       ceiling(seq_len(bootstrap_B) / chunk_size))
    rows_chunks <- lapply(chunk_ids, function(idx) rows_all[idx])
    chunk_results <- parallel::parLapply(
      bootstrap_cluster, rows_chunks, CB_bootstrap_chunk,
      data = data, med_formula = med_formula, out_formula = out_formula,
      u = u, x1 = x1, x2 = x2, n_estimators = length(estimate_columns)
    )
    # Because the chunks are contiguous and parLapply keeps input order,
    # output rows match b = 1, ..., B (the original bootstrap order).
    BOOT.estimates[,] <- do.call(rbind, lapply(chunk_results, `[[`, "estimates"))
    BOOT.separation_mediator[] <- unlist(
      lapply(chunk_results, `[[`, "separation_mediator"), use.names = FALSE)
    BOOT.separation_outcome[] <- unlist(
      lapply(chunk_results, `[[`, "separation_outcome"), use.names = FALSE)
  }
  
  CI_lower <- CI_upper <- setNames(rep(NA_real_, length(estimate_columns)), estimate_columns)
  N_boot_valid <- colSums(is.finite(BOOT.estimates))
  N_boot_failed <- bootstrap_B - N_boot_valid
  for (j in seq_along(estimate_columns)) {
    # Same policy as the supplied CC script: fixed B, no replacement or deletion.
    # Any failed bootstrap estimate makes this method's CI unavailable.
    # All finite extreme values remain in the bootstrap quantiles.
    if (!is.finite(point_estimate[j]) || N_boot_failed[j] > 0L) next
    q_boot <- quantile(BOOT.estimates[, j], probs = c(alpha_tail, 1 - alpha_tail),
                       names = FALSE, type = 7)
    lower <- q_boot[1]
    upper <- q_boot[2]
    if (is.finite(lower) && is.finite(upper) && lower <= upper && is.finite(upper - lower)) {
      CI_lower[j] <- lower
      CI_upper[j] <- upper
    }
  }
  
  BOOT.separation_any <- BOOT.separation_mediator | BOOT.separation_outcome
  list(CI_lower = CI_lower, CI_upper = CI_upper,
       N_boot_valid = N_boot_valid, N_boot_failed = N_boot_failed,
       N_boot_separation_mediator = sum(BOOT.separation_mediator, na.rm = TRUE),
       N_boot_separation_outcome = sum(BOOT.separation_outcome, na.rm = TRUE),
       N_boot_separation_any = sum(BOOT.separation_any, na.rm = TRUE),
       N_boot_diagnostic_failed = sum(is.na(BOOT.separation_mediator) | is.na(BOOT.separation_outcome)))
}

# [SPEED-4] Start a persistent PSOCK cluster ONCE per script, not once per
# Monte Carlo replication. PSOCK avoids fork-related RStudio/macOS hazards.
bootstrap_cluster <- NULL
if (bootstrap_workers > 1L) {
  bootstrap_cluster <- tryCatch({
    cl <- parallel::makeCluster(bootstrap_workers, type = "PSOCK")
    tryCatch({
      # PSOCK processes have their own global environments; load the SAME
      # project functions on each worker (no statistical code is modified).
      parallel::clusterCall(cl, function(wd) setwd(wd), getwd())
      parallel::clusterEvalQ(cl, {
        source("./functions/00.basic_functions.R")
        source("./functions/02.CB_functions.R")
        NULL
      })
      parallel::clusterExport(
        cl, varlist = c("CB_bootstrap_estimates", "CB_bootstrap_chunk"),
        envir = .GlobalEnv
      )
      # Fail early instead of silently returning all-NA bootstrap estimates
      # if a required project function was not loaded on a worker.
      parallel::clusterEvalQ(cl, {
        needed <- c("FAST_joint_bias_coefficient", "FAST_logistic_bias_coefficient", "has_separation", "VAR.C", "BCA.cb",
                    "CB_bootstrap_estimates", "CB_bootstrap_chunk")
        missing <- needed[!vapply(needed, exists, logical(1),
                                  mode = "function", inherits = TRUE)]
        if (length(missing)) stop("Missing worker functions: ", paste(missing, collapse = ", "))
        NULL
      })
      cl
    }, error = function(e) {
      parallel::stopCluster(cl)
      stop(e)
    })
  }, error = function(e) {
    stop("CB parallel cluster initialization failed: ", conditionMessage(e))
  })
}
message("CB Bootstrap: ", if (is.null(bootstrap_cluster)) 1L else length(bootstrap_cluster),
        " active worker(s). B = ", bootstrap_B)

# Create the new raw-data folder before the first write.csv().
dir.create("./Sec4.Simulation/Simulation_data/02.CB_data_CP/",
           recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 1) Parameter and True-Value Setting
# ------------------------------------------------------------
# Set exposure levels (x1, x2), covariate value u, and parameter sets.
u  <- 4
x1 <- 1
x2 <- 0

# Three parameter sets roughly targeting MP ≈ 50%, 30%, and 10%
# (Mediator model parameters: th*, Outcome model parameters: beta*)
th1   <- c(-3.50, 2.20, 1.10)
beta1 <- c(0.50, 0.10, 2.00, 1.00, 1.00)

th2   <- c(-3.00, 2.20, 1.10)
beta2 <- c(0.50, 0.20, 1.50, 1.00, 1.00)

th3   <- c(-2.20, 2.20, 1.10)
beta3 <- c(0.50, 0.20, 0.60, 2.20, 1.00)

theta_true <- cbind(th1, th2, th3)
beta_true  <- cbind(beta1, beta2, beta3)

# Compute "true" effects using CMA.cb (analytical target)
TrueNIE <- rep(0, 3)
TrueNDE <- rep(0, 3)
TrueMP  <- rep(0, 3)

for (m in 1:3) {
  i      <- m
  th.T   <- theta_true[, i]
  beta.T <- beta_true[, i]
  True   <- CMA.cb(beta.T, th.T, sig2 = 1, u, x1 = x1, x2 = x2)
  TrueNIE[i] <- True$NIE
  TrueNDE[i] <- True$NDE
  TrueMP[i]  <- True$MP
}
true_value_CB <- cbind(TrueNDE, TrueNIE, TrueMP, t(beta_true), t(theta_true)); true_value_CB


# ------------------------------------------------------------
# 2) Simulation Data Containers
# ------------------------------------------------------------
# Pre-allocate arrays for Monte Carlo results.
CASE.NIE     <- array()
CASE.NIE_BC1 <- array(); CASE.NIE_BC2 <- array()
CASE.NDE     <- array()
CASE.NDE_BC1 <- array(); CASE.NDE_BC2 <- array()
CASE.MP      <- array()
CASE.MP_BC1 <- array(); CASE.MP_BC2 <- array()


# ------------------------------------------------------------
# 2-1) Simulation Loop (Data Generation → Estimation → Store)
# ------------------------------------------------------------
separation_summary <- data.frame()
# For each scenario i and sample size N, run M Monte Carlo iterations.
set.seed(2025)
for (i in c(1, 2, 3)) {
  for (N in c(200, 300, 600)) {
    theta_sim <- theta_true[, i]
    beta_sim  <- beta_true[, i]
    M <- 5000
    
    # Reset all results for this scenario; skipped rows remain NA.
    CASE.NIE <- rep(NA_real_, M)
    CASE.NIE_BC1 <- rep(NA_real_, M)
    CASE.NIE_BC2 <- rep(NA_real_, M)
    CASE.NDE <- rep(NA_real_, M)
    CASE.NDE_BC1 <- rep(NA_real_, M)
    CASE.NDE_BC2 <- rep(NA_real_, M)
    CASE.MP <- rep(NA_real_, M)
    CASE.MP_BC1 <- rep(NA_real_, M)
    CASE.MP_BC2 <- rep(NA_real_, M)
    CASE.separation_med <- rep(FALSE, M)
    CASE.separation_out <- rep(FALSE, M)
    # Keep the original fixed M draws. Separated draws are not replaced.
    
    # [CP-2] One CI/failure-count column for each estimate in CP_columns.
    CASE.CI_lower <- matrix(NA_real_, M, length(CP_columns))
    CASE.CI_upper <- matrix(NA_real_, M, length(CP_columns))
    CASE.Covered <- matrix(NA_integer_, M, length(CP_columns))
    CASE.N_boot_valid <- matrix(NA_integer_, M, length(CP_columns))
    CASE.N_boot_failed <- matrix(NA_integer_, M, length(CP_columns))
    CASE.N_boot_separation_mediator <- rep(NA_integer_, M)
    CASE.N_boot_separation_outcome <- rep(NA_integer_, M)
    CASE.N_boot_separation_any <- rep(NA_integer_, M)
    CASE.N_boot_diagnostic_failed <- rep(NA_integer_, M)
    
    ############################# Simulation ##############################
    for (m in 1:M) {
      
      # --------------------------------------------------------
      # Data Generation
      # --------------------------------------------------------
      Dat <- Surv.sim.cb(n = N, beta = beta_sim, theta = theta_sim)
      Xc <- Dat$x[, 1]; Mc <- Dat$x[, 2]; Uc <- Dat$x[, 3:ncol(Dat$x)]
      Yc <- Dat$y
      data <- data.frame(Yc, Xc, Mc, Uc)
      # [SPEED] Reuse the same designs for fitting and separation (if needed).
      .fast_med <- FAST_design(data, "mediator")
      .fast_out <- FAST_design(data, "outcome")
      
      # Build model formulas depending on the dimensionality of U
      if (is.null(colnames(Uc)) == TRUE) {
        med_formula <- as.formula("Mc ~ Xc + Uc")
        out_formula <- as.formula("Yc ~ Xc + Mc + Xc:Mc + Uc")
      } else if (is.null(colnames(Uc)) == FALSE) {
        med_formula <- as.formula(paste0("Mc ~ Xc + ", paste0(colnames(Uc), collapse = "+")))
        out_formula <- as.formula(paste0("Yc ~ Xc + Mc + Xc:Mc + ", paste0(colnames(Uc), collapse = "+")))
      }
      
      # Diagnose logistic models before ordinary fitting.
      CASE.separation_med[m] <- FAST_has_separation(med_formula, data, "mediator", .fast_med)
      if (CASE.separation_med[m] || CASE.separation_out[m]) {
        # All effect estimates for this replication remain NA.
        next
      }
      
      # --------------------------------------------------------
      # Mediation Model (Logistic for Binary Mediator)
      # --------------------------------------------------------
      Med <- FAST_fit_glm(med_formula, data = data, role = "mediator", design = .fast_med)
      # Skip this iteration if coefficients contain NA
      if (any(is.na(coef(Med)))) {
        cat(paste0("NA detected in mediation model at iteration ", m, ". Skipping...\n"))
        next
      }
      th        <- summary(Med)$coefficients[, 1]  # theta estimates
      sig_theta <- vcov(Med)                       # Var-Cov of theta
      
      # --------------------------------------------------------
      # Outcome Model (Linear for Continuous Outcome)
      # --------------------------------------------------------
      Outcome <- FAST_fit_lm(out_formula, data = data, role = "outcome", design = .fast_out)
      # Skip this iteration if coefficients contain NA
      if (any(is.na(coef(Outcome)))) {
        cat(paste0("NA detected in outcome model at iteration ", m, ". Skipping...\n"))
        next
      }
      beta <- summary(Outcome)$coefficients[, 1]
      # Reorder to (Intercept, X, M, X:M, U's) as used in downstream functions
      beta <- c(beta[1], beta[2], beta[3], beta[length(beta)], beta[4:(length(beta) - 1)])
      sig_beta     <- vcov(Outcome)            # Var-Cov of beta
      sig2_outcome <- summary(Outcome)$sigma^2 # Residual variance (not directly used here)
      
      # --------------------------------------------------------
      # Joint Covariance–Variance Matrix of (beta, theta)
      # --------------------------------------------------------
      COV <- VAR.C(beta = beta, th = th, u = u, sig.beta = sig_beta, sig.th = sig_theta)
      
      # --------------------------------------------------------
      # Estimation (Ordinary + Bias-Corrected)
      # --------------------------------------------------------
      b_eta <- FAST_joint_bias_coefficient(
        case_name = "CB", outcome_fit = Outcome, mediator_fit = Med,
        beta = beta, th = th,
        outcome_design = .fast_out, mediator_design = .fast_med,
        outcome_cov = sig_beta, mediator_cov = sig_theta)
      CASE.CMA       <- BCA.cb(beta = beta, th = th, u = u, x1 = x1, x2 = x2,
                               COV = COV, b_eta = b_eta, n = nrow(data))
      CASE.NIE[m]     <- CASE.CMA$NIE
      CASE.NIE_BC1[m] <- CASE.CMA$NIE_BC1
      CASE.NIE_BC2[m] <- CASE.CMA$NIE_BC2
      CASE.NDE[m]     <- CASE.CMA$NDE
      CASE.NDE_BC1[m] <- CASE.CMA$NDE_BC1
      CASE.NDE_BC2[m] <- CASE.CMA$NDE_BC2
      CASE.MP[m]      <- CASE.CMA$MP
      CASE.MP_BC1[m] <- CASE.CMA$MP_BC1
      CASE.MP_BC2[m] <- CASE.CMA$MP_BC2
      
      # [CP-3] Recompute each estimator inside the SAME bootstrap resamples.
      if (N %in% coverage_N_values) {
        point_estimate <- c(
          NDE = as.numeric(CASE.CMA$NDE),
          NDE_BC1 = as.numeric(CASE.CMA$NDE_BC1),
          NDE_BC2 = as.numeric(CASE.CMA$NDE_BC2),
          NIE = as.numeric(CASE.CMA$NIE),
          NIE_BC1 = as.numeric(CASE.CMA$NIE_BC1),
          NIE_BC2 = as.numeric(CASE.CMA$NIE_BC2),
          MP = as.numeric(CASE.CMA$MP),
          MP_BC1 = as.numeric(CASE.CMA$MP_BC1),
          MP_BC2 = as.numeric(CASE.CMA$MP_BC2)
        )
        CI_CB <- CB_percentile_bootstrap_CI(
          data = data, point_estimate = point_estimate,
          med_formula = med_formula, out_formula = out_formula,
          u = u, x1 = x1, x2 = x2,
          bootstrap_B = bootstrap_B, alpha_tail = alpha_tail,
          seed = bootstrap_seed + i * 10000000L + N * 10000L + m
        )
        true_effect <- c(rep(TrueNDE[i], 3), rep(TrueNIE[i], 3), rep(TrueMP[i], 3))
        CASE.CI_lower[m, ] <- CI_CB$CI_lower
        CASE.CI_upper[m, ] <- CI_CB$CI_upper
        CASE.Covered[m, ] <- as.integer(
          CI_CB$CI_lower <= true_effect & true_effect <= CI_CB$CI_upper
        )
        CASE.N_boot_valid[m, ] <- CI_CB$N_boot_valid
        CASE.N_boot_failed[m, ] <- CI_CB$N_boot_failed
        CASE.N_boot_separation_mediator[m] <- CI_CB$N_boot_separation_mediator
        CASE.N_boot_separation_outcome[m] <- CI_CB$N_boot_separation_outcome
        CASE.N_boot_separation_any[m] <- CI_CB$N_boot_separation_any
        CASE.N_boot_diagnostic_failed[m] <- CI_CB$N_boot_diagnostic_failed
      }
      
      # [SPEED-6] Reduce console I/O; does not change any simulation results.
      if (m %% 100L == 0L || m == M)
        print(paste0("End ", i, " / ", N, " / ", m, " / ", M))
    }
    
    # Count separated replications once, even if both models separate.
    scenario_counts <- data.frame(
      Case = i, N = N, Total = M,
      Separation_mediator = sum(CASE.separation_med),
      Separation_outcome = sum(CASE.separation_out),
      Separation_both = sum(CASE.separation_med & CASE.separation_out),
      Separation_total = sum(CASE.separation_med | CASE.separation_out),
      Separation_pct = 100 * mean(CASE.separation_med | CASE.separation_out),
      Nonseparated = sum(!(CASE.separation_med | CASE.separation_out))
    )
    separation_summary <- rbind(separation_summary, scenario_counts)
    print(scenario_counts)
    
    # --------------------------------------------------------
    # Save raw simulation outputs for this (i, N)
    # --------------------------------------------------------
    assign(
      paste0("LIST_CB_i", i, "_N", N),
      data.frame(
        NDE      = CASE.NDE,
        NDE_BC1  = CASE.NDE_BC1,
        NDE_BC2  = CASE.NDE_BC2,
        NIE      = CASE.NIE,
        NIE_BC1  = CASE.NIE_BC1,
        NIE_BC2  = CASE.NIE_BC2,
        MP       = CASE.MP,
        MP_BC1   = CASE.MP_BC1,
        MP_BC2   = CASE.MP_BC2,
        rep_id = seq_len(M),
        separation_mediator = CASE.separation_med,
        separation_outcome = CASE.separation_out,
        separation_any = CASE.separation_med | CASE.separation_out
      )
    )
    # [CP-4] Append the CI endpoints, coverage indicators and bootstrap counts.
    # Original point-estimate columns and the 5,000 replication IDs are preserved.
    raw_CP <- get(paste0("LIST_CB_i", i, "_N", N))
    for (j in seq_along(CP_columns)) {
      raw_CP[[paste0(CP_columns[j], "_CI_lower")]] <- CASE.CI_lower[, j]
      raw_CP[[paste0(CP_columns[j], "_CI_upper")]] <- CASE.CI_upper[, j]
      raw_CP[[paste0(CP_columns[j], "_Covered")]] <- CASE.Covered[, j]
      raw_CP[[paste0(CP_columns[j], "_N_boot_valid")]] <- CASE.N_boot_valid[, j]
      raw_CP[[paste0(CP_columns[j], "_N_boot_failed")]] <- CASE.N_boot_failed[, j]
    }
    raw_CP$N_boot_separation_mediator <- CASE.N_boot_separation_mediator
    raw_CP$N_boot_separation_outcome <- CASE.N_boot_separation_outcome
    raw_CP$N_boot_separation_any <- CASE.N_boot_separation_any
    raw_CP$N_boot_diagnostic_failed <- CASE.N_boot_diagnostic_failed
    raw_CP$CI_method <- "percentile"
    raw_CP$Bootstrap_B <- bootstrap_B
    raw_CP$Alpha_tail <- alpha_tail
    raw_CP$Coverage_requested <- N %in% coverage_N_values
    raw_CP$CI_TrueNDE <- TrueNDE[i]
    raw_CP$CI_TrueNIE <- TrueNIE[i]
    raw_CP$CI_TrueMP <- TrueMP[i]
    assign(paste0("LIST_CB_i", i, "_N", N), raw_CP)
    
    write.csv(
      get(paste0("LIST_CB_i", i, "_N", N)),
      paste0(
        "./Sec4.Simulation/Simulation_data/02.CB_data_CP/",
        paste0("LIST_CB_i", i, "_N", N), ".csv"
      ),
      row.names = FALSE
    )
  }
}


# [SPEED-5] Stop persistent workers after the simulation and before summary.
if (!is.null(bootstrap_cluster)) {
  parallel::stopCluster(bootstrap_cluster)
  bootstrap_cluster <- NULL
}

# Separation report for the fixed 5,000 generated replications per scenario.
write.csv(
  separation_summary,
  "./Sec4.Simulation/Simulation_data/02.CB_data_CP/CB_separation_summary.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 3-1) Load Simulation Data & Prepare for Summary
# ------------------------------------------------------------
# Read back the saved CSV files for selected N and cases.
folder_path <- "./Sec4.Simulation/Simulation_data/02.CB_data_CP/"

i_values     <- 1:3
N_values     <- coverage_N_values
CB_data_list <- list()

# Load all (i, N) datasets
for (i in i_values) {
  for (N in N_values) {
    var_name  <- paste0("LIST_CB_i", i, "_N", N)
    file_path <- paste0(folder_path, var_name, ".csv")
    CB_data_list[[var_name]] <- read.csv(file_path)
  }
}

# ------------------------------------------------------------
# 3-2) Prepare for alpha-trimmed Summary
# ------------------------------------------------------------
# Run after true_value_CB and the existing make_csvfile helpers have been loaded.
alpha_trim <- 0.001  # Remove this fraction from EACH tail of each estimate column.
stopifnot(length(alpha_trim) == 1L, is.finite(alpha_trim), alpha_trim >= 0, alpha_trim < 0.5)
# Keep the middle values of ONE column after removing NA/NaN.
# Inf is not silently removed; it follows the same rank-trimming rule.
alpha_trim_values <- function(x, alpha) {
  x <- x[!is.na(x)]
  k <- floor(alpha * length(x))
  if (k == 0) return(x)
  sort(x)[seq.int(k + 1, length(x) - k)]
}

# ------------------------------------------------------------
# 4) Summary Calculations (Bias, Relative Bias, Variance)
# ------------------------------------------------------------
# Output tables for NDE, NIE, and MP (with BC variants).
result_NDE <- data.frame(
  Case = 0, N = 0, TrueNDE = 0,
  Est  = 0, Var = 0, Bias  = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)
result_NIE <- data.frame(
  Case = 0, N = 0, TrueNIE = 0,
  Est  = 0, Var = 0, Bias  = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)
result_MP <- data.frame(
  Case = 0, N = 0, TrueMP = 0,
  Est   = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)

# alpha = 0: overall; alpha = alpha_trim: trimmed.
# Each mean and variance uses the same vector below.
Simulation_summary_CB <- function(df, i, N, alpha = 0) {
  
  #### NDE
  NDE <- alpha_trim_values(df$NDE, alpha)
  Est_NDE     <- mean(NDE, na.rm = TRUE)
  Var10_NDE   <- 10 * var(NDE, na.rm = TRUE)
  Bias_NDE    <- Est_NDE - true_value_CB[i, "TrueNDE"]
  Rbias100_NDE <- 100 * (Est_NDE - true_value_CB[i, "TrueNDE"]) / true_value_CB[i, "TrueNDE"]
  
  NDE_BC1 <- alpha_trim_values(df$NDE_BC1, alpha)
  Est_NDE_BC1   <- mean(NDE_BC1, na.rm = TRUE)
  Var10_NDE_BC1 <- 10 * var(NDE_BC1, na.rm = TRUE)
  Bias_NDE_BC1  <- Est_NDE_BC1 - true_value_CB[i, "TrueNDE"]
  Rbias100_NDE_BC1 <- 100 * (Est_NDE_BC1 - true_value_CB[i, "TrueNDE"]) / true_value_CB[i, "TrueNDE"]
  
  NDE_BC2 <- alpha_trim_values(df$NDE_BC2, alpha)
  Est_NDE_BC2   <- mean(NDE_BC2, na.rm = TRUE)
  Var10_NDE_BC2 <- 10 * var(NDE_BC2, na.rm = TRUE)
  Bias_NDE_BC2  <- Est_NDE_BC2 - true_value_CB[i, "TrueNDE"]
  Rbias100_NDE_BC2 <- 100 * (Est_NDE_BC2 - true_value_CB[i, "TrueNDE"]) / true_value_CB[i, "TrueNDE"]
  
  #### NIE
  NIE <- alpha_trim_values(df$NIE, alpha)
  Est_NIE     <- mean(NIE, na.rm = TRUE)
  Var10_NIE   <- 10 * var(NIE, na.rm = TRUE)
  Bias_NIE    <- Est_NIE - true_value_CB[i, "TrueNIE"]
  Rbias100_NIE <- 100 * (Est_NIE - true_value_CB[i, "TrueNIE"]) / true_value_CB[i, "TrueNIE"]
  
  NIE_BC1 <- alpha_trim_values(df$NIE_BC1, alpha)
  Est_NIE_BC1   <- mean(NIE_BC1, na.rm = TRUE)
  Var10_NIE_BC1 <- 10 * var(NIE_BC1, na.rm = TRUE)
  Bias_NIE_BC1  <- Est_NIE_BC1 - true_value_CB[i, "TrueNIE"]
  Rbias100_NIE_BC1 <- 100 * (Est_NIE_BC1 - true_value_CB[i, "TrueNIE"]) / true_value_CB[i, "TrueNIE"]
  
  NIE_BC2 <- alpha_trim_values(df$NIE_BC2, alpha)
  Est_NIE_BC2   <- mean(NIE_BC2, na.rm = TRUE)
  Var10_NIE_BC2 <- 10 * var(NIE_BC2, na.rm = TRUE)
  Bias_NIE_BC2  <- Est_NIE_BC2 - true_value_CB[i, "TrueNIE"]
  Rbias100_NIE_BC2 <- 100 * (Est_NIE_BC2 - true_value_CB[i, "TrueNIE"]) / true_value_CB[i, "TrueNIE"]
  
  #### MP
  MP <- alpha_trim_values(df$MP, alpha)
  Est_MP     <- mean(MP, na.rm = TRUE)
  Var10_MP   <- 10 * var(MP, na.rm = TRUE)
  Bias_MP    <- Est_MP - true_value_CB[i, "TrueMP"]
  Rbias100_MP <- 100 * (Est_MP - true_value_CB[i, "TrueMP"]) / true_value_CB[i, "TrueMP"]
  
  MP_BC1 <- alpha_trim_values(df$MP_BC1, alpha)
  Est_MP_BC1   <- mean(MP_BC1, na.rm = TRUE)
  Var10_MP_BC1 <- 10 * var(MP_BC1, na.rm = TRUE)
  Bias_MP_BC1  <- Est_MP_BC1 - true_value_CB[i, "TrueMP"]
  Rbias100_MP_BC1 <- 100 * (Est_MP_BC1 - true_value_CB[i, "TrueMP"]) / true_value_CB[i, "TrueMP"]
  
  MP_BC2 <- alpha_trim_values(df$MP_BC2, alpha)
  Est_MP_BC2   <- mean(MP_BC2, na.rm = TRUE)
  Var10_MP_BC2 <- 10 * var(MP_BC2, na.rm = TRUE)
  Bias_MP_BC2  <- Est_MP_BC2 - true_value_CB[i, "TrueMP"]
  Rbias100_MP_BC2 <- 100 * (Est_MP_BC2 - true_value_CB[i, "TrueMP"]) / true_value_CB[i, "TrueMP"]
  
  # Assemble summary rows
  result_NDE <- data.frame(
    Case = i, N = N,
    TrueNDE = t(true_value_CB[i, c(1)]),
    Est  = round(Est_NDE, 5),
    Var  = round(Var10_NDE, 5),
    Bias = round(Bias_NDE, 5),
    RBias = round(Rbias100_NDE, 5),
    Est1  = round(Est_NDE_BC1, 5),
    Var1  = round(Var10_NDE_BC1, 5),
    Bias1 = round(Bias_NDE_BC1, 5),
    RBias1 = round(Rbias100_NDE_BC1, 5),
    Est2  = round(Est_NDE_BC2, 5),
    Var2  = round(Var10_NDE_BC2, 5),
    Bias2 = round(Bias_NDE_BC2, 5),
    RBias2 = round(Rbias100_NDE_BC2, 5)
  )
  
  result_NIE <- data.frame(
    Case = i, N = N,
    TrueNIE = t(true_value_CB[i, c(2)]),
    Est  = round(Est_NIE, 5),
    Var  = round(Var10_NIE, 5),
    Bias = round(Bias_NIE, 5),
    RBias = round(Rbias100_NIE, 5),
    Est1  = round(Est_NIE_BC1, 5),
    Var1  = round(Var10_NIE_BC1, 5),
    Bias1 = round(Bias_NIE_BC1, 5),
    RBias1 = round(Rbias100_NIE_BC1, 5),
    Est2  = round(Est_NIE_BC2, 5),
    Var2  = round(Var10_NIE_BC2, 5),
    Bias2 = round(Bias_NIE_BC2, 5),
    RBias2 = round(Rbias100_NIE_BC2, 5)
  )
  
  result_MP <- data.frame(
    Case = i, N = N,
    TrueMP = t(true_value_CB[i, c(3)]),
    Est  = round(Est_MP, 5),
    Var  = round(Var10_MP, 5),
    Bias = round(Bias_MP, 5),
    RBias = round(Rbias100_MP, 5),
    Est1  = round(Est_MP_BC1, 5),
    Var1  = round(Var10_MP_BC1, 5),
    Bias1 = round(Bias_MP_BC1, 5),
    RBias1 = round(Rbias100_MP_BC1, 5),
    Est2  = round(Est_MP_BC2, 5),
    Var2  = round(Var10_MP_BC2, 5),
    Bias2 = round(Bias_MP_BC2, 5),
    RBias2 = round(Rbias100_MP_BC2, 5)
  )
  
  return(list(result_NDE, result_NIE, result_MP))
}

# The existing make_csvfile() helpers remove the initial dummy row.
final_list_overall <- list(result_NDE, result_NIE, result_MP)
final_list_trimmed <- list(result_NDE, result_NIE, result_MP)
result_CB_separation_counts <- NULL
result_CB_trimming_counts <- NULL

for (i in i_values) {
  for (N in N_values) {
    var_name <- paste0("LIST_CB_i", i, "_N", N)
    df <- CB_data_list[[var_name]]
    
    # Overall: use all non-missing estimates, including extreme values.
    temp_overall <- Simulation_summary_CB(df, i, N, alpha = 0)
    final_list_overall[[1]] <- rbind(final_list_overall[[1]], temp_overall[[1]])
    final_list_overall[[2]] <- rbind(final_list_overall[[2]], temp_overall[[2]])
    final_list_overall[[3]] <- rbind(final_list_overall[[3]], temp_overall[[3]])
    
    # Trimmed: calculate each column after removing both tails.
    temp_trimmed <- Simulation_summary_CB(df, i, N, alpha = alpha_trim)
    final_list_trimmed[[1]] <- rbind(final_list_trimmed[[1]], temp_trimmed[[1]])
    final_list_trimmed[[2]] <- rbind(final_list_trimmed[[2]], temp_trimmed[[2]])
    final_list_trimmed[[3]] <- rbind(final_list_trimmed[[3]], temp_trimmed[[3]])
    
    # Separation counts: use the saved diagnostic flags, not estimate magnitudes.
    # Without diagnostic flags, the count is unknown (NA).
    separation_mediator <- if ("separation_mediator" %in% names(df))
      as.logical(df$separation_mediator) else rep(NA, nrow(df))
    separation_outcome <- if ("separation_outcome" %in% names(df))
      as.logical(df$separation_outcome) else rep(NA, nrow(df))
    separation_any <- if ("separation_any" %in% names(df))
      as.logical(df$separation_any) else
        if (all(c("separation_mediator", "separation_outcome") %in% names(df)))
          separation_mediator | separation_outcome else rep(NA, nrow(df))
    
    separation_counts <- data.frame(
      Case = i, N = N, N_total = nrow(df),
      N_separation_mediator = sum(separation_mediator),
      N_separation_outcome = sum(separation_outcome),
      N_separation_both = if (anyNA(separation_mediator) || anyNA(separation_outcome))
        NA_integer_ else sum(separation_mediator & separation_outcome),
      N_separation = sum(separation_any),
      Separation_pct = if (nrow(df) > 0) 100 * sum(separation_any) / nrow(df) else NA_real_
    )
    result_CB_separation_counts <- rbind(result_CB_separation_counts, separation_counts)
    
    # Trimming counts exclude NA/NaN and are recorded separately for each column.
    # Do not add these columns: different estimates can trim different replications.
    trimming_counts <- data.frame(
      Case = i, N = N, N_total = nrow(df), Alpha = alpha_trim,
      N_trimmed_NDE = 2 * floor(alpha_trim * sum(!is.na(df$NDE))),
      N_trimmed_NDE_BC1 = 2 * floor(alpha_trim * sum(!is.na(df$NDE_BC1))),
      N_trimmed_NDE_BC2 = 2 * floor(alpha_trim * sum(!is.na(df$NDE_BC2))),
      N_trimmed_NIE = 2 * floor(alpha_trim * sum(!is.na(df$NIE))),
      N_trimmed_NIE_BC1 = 2 * floor(alpha_trim * sum(!is.na(df$NIE_BC1))),
      N_trimmed_NIE_BC2 = 2 * floor(alpha_trim * sum(!is.na(df$NIE_BC2))),
      N_trimmed_MP = 2 * floor(alpha_trim * sum(!is.na(df$MP))),
      N_trimmed_MP_BC1 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC1))),
      N_trimmed_MP_BC2 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC2)))
    )
    result_CB_trimming_counts <- rbind(result_CB_trimming_counts, trimming_counts)
  }
}

# Keep the existing publication-table format.
result_NDE_CB_overall <- make_csvfile(final_list_overall[[1]])
result_NIE_CB_overall <- make_csvfile(final_list_overall[[2]])
result_MP_CB_overall <- make_csvfile(final_list_overall[[3]])

result_NDE_CB_trimmed <- make_csvfile(final_list_trimmed[[1]])
result_NIE_CB_trimmed <- make_csvfile(final_list_trimmed[[2]])
result_MP_CB_trimmed <- make_csvfile(final_list_trimmed[[3]])

# ------------------------------------------------------------
# 5) Save Results
# Reformat to publication-ready CSV
# ------------------------------------------------------------
result_folder <- "./Sec4.Simulation/Simulation_result/02.CB_result_CP/"
dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)

write.csv(result_NDE_CB_overall, paste0(result_folder, "Simul_result_CB_NDE_overall.csv"), row.names = FALSE)
write.csv(result_NIE_CB_overall, paste0(result_folder, "Simul_result_CB_NIE_overall.csv"), row.names = FALSE)
write.csv(result_MP_CB_overall, paste0(result_folder, "Simul_result_CB_MP_overall.csv"), row.names = FALSE)
write.csv(result_NDE_CB_trimmed, paste0(result_folder, "Simul_result_CB_NDE_trimmed.csv"), row.names = FALSE)
write.csv(result_NIE_CB_trimmed, paste0(result_folder, "Simul_result_CB_NIE_trimmed.csv"), row.names = FALSE)
write.csv(result_MP_CB_trimmed, paste0(result_folder, "Simul_result_CB_MP_trimmed.csv"), row.names = FALSE)
write.csv(result_CB_separation_counts, paste0(result_folder, "Simul_result_CB_separation_counts.csv"), row.names = FALSE)
write.csv(result_CB_trimming_counts, paste0(result_folder, "Simul_result_CB_trimming_counts.csv"), row.names = FALSE)

print(result_MP_CB_overall)
print(result_MP_CB_trimmed)
print(result_CB_separation_counts)
print(result_CB_trimming_counts)




# [CP-5] Coverage from the UNTRIMMED raw replications, separately for each method.
# CP uses the available CIs; CI failures and bootstrap separations are reported.
# Do not apply alpha_trim_values() to estimates, CIs or coverage indicators here.
result_CP_CB <- data.frame()
for (i in i_values) {
  for (N in N_values) {
    df <- CB_data_list[[paste0("LIST_CB_i", i, "_N", N)]]
    for (j in seq_along(CP_columns)) {
      lower <- df[[paste0(CP_columns[j], "_CI_lower")]]
      upper <- df[[paste0(CP_columns[j], "_CI_upper")]]
      boot_failed <- df[[paste0(CP_columns[j], "_N_boot_failed")]]
      stopifnot(length(lower) == nrow(df), length(upper) == nrow(df))
      
      valid_CI <- is.finite(lower) & is.finite(upper) & lower <= upper
      N_CI_valid <- sum(valid_CI)
      N_CI_failed <- nrow(df) - N_CI_valid
      true_effect <- true_value_CB[i, paste0("True", CP_effects[j])]
      covered <- lower[valid_CI] <= true_effect & true_effect <= upper[valid_CI]
      CI_length <- upper[valid_CI] - lower[valid_CI]
      CP <- if (N_CI_valid > 0) mean(covered) else NA_real_
      MCSE <- if (N_CI_valid > 0) sqrt(CP * (1 - CP) / N_CI_valid) else NA_real_
      
      CP_row <- data.frame(
        Case = i, N = N, Effect = CP_effects[j], Method = CP_methods[j],
        Bootstrap_B = bootstrap_B, Alpha_tail = alpha_tail, CI_method = "percentile",
        N_total = nrow(df), N_CI_valid = N_CI_valid,
        N_CI_failed = N_CI_failed, N_covered = sum(covered),
        CP = round(CP, 5), CP_pct = round(100 * CP, 3), MCSE = round(MCSE, 6),
        Mean_CI_length = if (N_CI_valid > 0) round(mean(CI_length), 5) else NA_real_,
        Median_CI_length = if (N_CI_valid > 0) round(median(CI_length), 5) else NA_real_,
        N_boot_failed_total = sum(boot_failed, na.rm = TRUE),
        N_boot_separation_mediator_total = sum(df$N_boot_separation_mediator, na.rm = TRUE),
        N_boot_separation_outcome_total = sum(df$N_boot_separation_outcome, na.rm = TRUE),
        N_boot_separation_any_total = sum(df$N_boot_separation_any, na.rm = TRUE),
        N_boot_diagnostic_failed_total = sum(df$N_boot_diagnostic_failed, na.rm = TRUE)
      )
      result_CP_CB <- rbind(result_CP_CB, CP_row)
    }
  }
}

write.csv(result_CP_CB,
          paste0(result_folder, "Simul_result_CB_coverage.csv"),
          row.names = FALSE)

# Three separate coverage tables, keeping Case / N / Method as in the CC table.
result_NDE_CB_coverage <- result_CP_CB[result_CP_CB$Effect == "NDE", ]
result_NIE_CB_coverage <- result_CP_CB[result_CP_CB$Effect == "NIE", ]
result_MP_CB_coverage <- result_CP_CB[result_CP_CB$Effect == "MP", ]
result_NDE_CB_coverage$Effect <- NULL
result_NIE_CB_coverage$Effect <- NULL
result_MP_CB_coverage$Effect <- NULL
rownames(result_NDE_CB_coverage) <- NULL
rownames(result_NIE_CB_coverage) <- NULL
rownames(result_MP_CB_coverage) <- NULL

# Current MP methods match the Table/TE scripts: Est, Est1 and Est2.
write.csv(result_NDE_CB_coverage, paste0(result_folder, "Simul_result_CB_NDE_coverage.csv"), row.names = FALSE)
write.csv(result_NIE_CB_coverage, paste0(result_folder, "Simul_result_CB_NIE_coverage.csv"), row.names = FALSE)
write.csv(result_MP_CB_coverage, paste0(result_folder, "Simul_result_CB_MP_coverage.csv"), row.names = FALSE)
print(result_NDE_CB_coverage)
print(result_NIE_CB_coverage)
print(result_MP_CB_coverage)

