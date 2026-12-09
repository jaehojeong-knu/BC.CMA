# Shared regression helpers; percentile bootstrap confidence intervals.
# Complete CC simulation copy with percentile-bootstrap MP coverage.
# Run with the GitHub project root as the R working directory.
# Original function files and parameter values are used unchanged.

# ============================================================
# 01.CC_Simulation.R
# ------------------------------------------------------------
# Simulation script for Continuous Outcome and Continuous Mediator case
# corresponding to Section 4.1 in the manuscript.
#
# This script performs:
#   1) Parameter setting and true-value calculation
#   2) Monte Carlo simulation for multiple sample sizes
#   3) Estimation of NDE, NIE, MP and their bias-corrected versions
#   4) Summary and visualization-ready data generation
#
# Dependencies:
#   - Requires 00.basic_functions.R and 01.CC_functions.R
# ============================================================

# [M5-CP] One native math thread per R process; inherited by PSOCK workers.
# The optional background launcher also sets these before R starts.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
           BLIS_NUM_THREADS = "1")

source('./functions/00.basic_functions.R')
source('./functions/01.CC_functions.R')

# ------------------------------------------------------------
# 1) Parameter and True-Value Setting
# ------------------------------------------------------------
# Set exposure levels (x1, x2), covariate value u, and parameter sets.
u  <- 4
x1 <- 1
x2 <- 0

# Three parameter sets roughly targeting MP ≈ 50%, 30%, and 10%
# (Mediator model parameters: th*, Outcome model parameters: beta*)
th1   <- c(-3.00, 0.35, 0.50)
beta1 <- c(0.50, 2.00, 1.55, 1.00, 1.00)

th2   <- c(-3.00, 0.20, 1.00)
beta2 <- c(0.50, 0.50, 1.25, 0.50, 1.00)

th3   <- c(-3.00, 0.10, 1.15)
beta3 <- c(0.50, 0.20, 0.70, 0.50, 1.00)

theta_true <- cbind(th1, th2, th3)
beta_true  <- cbind(beta1, beta2, beta3)

# Compute "true" effects using CMA.cc (analytical target)
TrueNIE <- rep(0, 3)
TrueNDE <- rep(0, 3)
TrueMP  <- rep(0, 3)

for (m in 1:3) {
  i      <- m
  th.T   <- theta_true[, i]
  beta.T <- beta_true[, i]
  True   <- CMA.cc(beta.T, th.T, u = u, x1 = x1, x2 = x2)
  TrueNIE[i] <- True$NIE
  TrueNDE[i] <- True$NDE
  TrueMP[i]  <- True$MP
}
true_value_CC <- cbind(TrueNDE, TrueNIE, TrueMP, t(beta_true), t(theta_true)); true_value_CC

# ------------------------------------------------------------
# [CP-1] Bootstrap settings and functions
# ------------------------------------------------------------
bootstrap_B <- 1000
alpha_tail <- 0.025             # 2.5% in EACH tail gives nominal 95% CI.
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

# n = 100, 400 are still generated for the original point-estimate RNG sequence,
# but bootstrap is run only for sample sizes in the publication summaries.

# Percentile bootstrap confidence intervals for CC MP.
# Current study scope: one covariate U, x1 = 1, x2 = 0.

# Refit BOTH regressions and recompute all three MP estimators.
CC_bootstrap_MP <- function(data_boot, med_formula, out_formula, u, x1, x2,
                            design_med = NULL, design_out = NULL) {
  tryCatch({
    if (is.null(design_med)) design_med <- FAST_design(data_boot, "mediator")
    if (is.null(design_out)) design_out <- FAST_design(data_boot, "outcome")
    Med_boot <- FAST_fit_lm(med_formula, data = data_boot, role = "mediator", design = design_med)
    Outcome_boot <- FAST_fit_lm(out_formula, data = data_boot, role = "outcome", design = design_out)
    
    th_boot <- coef(Med_boot)
    beta_boot <- coef(Outcome_boot)
    if (any(!is.finite(th_boot)) || any(!is.finite(beta_boot))) {
      return(c(Est = NA_real_, Est1 = NA_real_, Est2 = NA_real_))
    }
    
    # beta order: Intercept, X, M, X:M, U.
    beta_boot <- c(beta_boot[1], beta_boot[2], beta_boot[3],
                   beta_boot[length(beta_boot)],
                   beta_boot[4:(length(beta_boot) - 1)])
    COV_boot <- VAR.C(
      beta = beta_boot, th = th_boot, u = u,
      sig.beta = vcov(Outcome_boot), sig.th = vcov(Med_boot)
    )
    
    # Recompute the leading coefficient-bias vector after each model refit.
    # Both Gaussian blocks are zero in CC, matching the Table/TE path.
    b_eta_boot <- FAST_joint_bias_coefficient(
      case_name = "CC", outcome_fit = Outcome_boot, mediator_fit = Med_boot,
      beta = beta_boot, th = th_boot,
      outcome_design = design_out, mediator_design = design_med,
      outcome_cov = vcov(Outcome_boot), mediator_cov = vcov(Med_boot))
    estimate_boot <- BCA.cc(
      beta = beta_boot, th = th_boot, u = u,
      x1 = x1, x2 = x2, COV = COV_boot,
      b_eta = b_eta_boot, n = nrow(data_boot)
    )
    c(Est = as.numeric(estimate_boot$MP),
      Est1 = as.numeric(estimate_boot$MP_BC1),
      Est2 = as.numeric(estimate_boot$MP_BC2))
  }, error = function(e) {
    c(Est = NA_real_, Est1 = NA_real_, Est2 = NA_real_)
  })
}

# [SPEED-2] Parallel worker: fit each bootstrap sample with the UNCHANGED estimator.
CC_bootstrap_chunk <- function(rows_list, data, med_formula, out_formula, u, x1, x2) {
  # [SPEED] Original-sample design matrices computed only once per chunk.
  .base_med <- FAST_design(data, "mediator")
  .base_out <- FAST_design(data, "outcome")
  ans <- matrix(NA_real_, nrow = length(rows_list), ncol = 3L)
  for (k in seq_along(rows_list)) {
    data_boot <- data[rows_list[[k]], , drop = FALSE]
    .dmed <- if (is.null(.base_med)) NULL else list(
      X = .base_med$X[rows_list[[k]], , drop = FALSE], y = .base_med$y[rows_list[[k]]])
    .dout <- if (is.null(.base_out)) NULL else list(
      X = .base_out$X[rows_list[[k]], , drop = FALSE], y = .base_out$y[rows_list[[k]]])
    ans[k, ] <- CC_bootstrap_MP(data_boot, med_formula, out_formula, u, x1, x2,
                                design_med = .dmed, design_out = .dout)
  }
  ans
}

CC_percentile_bootstrap_CI <- function(data, point_estimate,
                                     med_formula, out_formula, u, x1, x2,
                                     bootstrap_B, alpha_tail, seed) {
  stopifnot(length(u) == 1L,
            length(bootstrap_B) == 1L, is.finite(bootstrap_B),
            bootstrap_B >= 2, bootstrap_B == floor(bootstrap_B),
            length(alpha_tail) == 1L, is.finite(alpha_tail),
            alpha_tail > 0, alpha_tail < 0.5,
            length(point_estimate) == 3L)
  
  simulation_rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(assign(".Random.seed", simulation_rng, envir = .GlobalEnv))
  set.seed(seed)
  
  methods <- c("Est", "Est1", "Est2")
  BOOT.MP <- matrix(NA_real_, nrow = bootstrap_B, ncol = 3,
                    dimnames = list(NULL, methods))
  
  if (is.null(bootstrap_cluster)) {
    .base_med <- FAST_design(data, "mediator")
    .base_out <- FAST_design(data, "outcome")
    # Original serial path, unchanged if bootstrap_workers = 1.
    for (b in seq_len(bootstrap_B)) {
      index_boot <- sample.int(nrow(data), size = nrow(data), replace = TRUE)
      data_boot <- data[index_boot, , drop = FALSE]
      .dmed <- if (is.null(.base_med)) NULL else list(
        X = .base_med$X[index_boot, , drop = FALSE], y = .base_med$y[index_boot])
      .dout <- if (is.null(.base_out)) NULL else list(
        X = .base_out$X[index_boot, , drop = FALSE], y = .base_out$y[index_boot])
      BOOT.MP[b, ] <- CC_bootstrap_MP(
        data_boot, med_formula, out_formula, u, x1, x2,
        design_med = .dmed, design_out = .dout
      )
    }
  } else {
    # [SPEED-3] Generate the EXACT bootstrap resamples in the original order,
    # on the main process. Parallel workers only perform deterministic fits.
    rows_all <- lapply(seq_len(bootstrap_B), function(b)
      sample.int(nrow(data), size = nrow(data), replace = TRUE))
    chunk_size <- ceiling(bootstrap_B / length(bootstrap_cluster))
    chunk_ids <- split(seq_len(bootstrap_B),
                       ceiling(seq_len(bootstrap_B) / chunk_size))
    rows_chunks <- lapply(chunk_ids, function(idx) rows_all[idx])
    chunk_results <- parallel::parLapply(
      bootstrap_cluster, rows_chunks, CC_bootstrap_chunk,
      data = data, med_formula = med_formula, out_formula = out_formula,
      u = u, x1 = x1, x2 = x2
    )
    BOOT.MP[,] <- do.call(rbind, chunk_results)
  }
  
  CI_lower <- CI_upper <- setNames(rep(NA_real_, 3), methods)
  N_boot_valid <- colSums(is.finite(BOOT.MP))
  N_boot_failed <- bootstrap_B - N_boot_valid
  
  for (j in seq_along(methods)) {
    # Do not trim bootstrap estimates or silently remove failed values.
    # A method's CI is unavailable if ANY of its B draws is nonfinite.
    if (!is.finite(point_estimate[j]) || N_boot_failed[j] > 0) next
    
    q_boot <- quantile(BOOT.MP[, j],
                       probs = c(alpha_tail, 1 - alpha_tail),
                       names = FALSE, type = 7)
    lower <- q_boot[1]
    upper <- q_boot[2]
    
    if (all(is.finite(c(lower, upper, upper - lower))) && lower <= upper) {
      CI_lower[j] <- lower
      CI_upper[j] <- upper
    }
  }
  
  list(CI_lower = CI_lower, CI_upper = CI_upper,
       N_boot_valid = N_boot_valid, N_boot_failed = N_boot_failed)
}


# [SPEED-4] Create one persistent PSOCK cluster (macOS-compatible).
# Stop on initialization errors instead of accidentally running serially for days.
bootstrap_cluster <- NULL
if (bootstrap_workers > 1L) {
  bootstrap_cluster <- parallel::makeCluster(bootstrap_workers, type = "PSOCK")
  tryCatch({
    parallel::clusterCall(bootstrap_cluster, function(wd) setwd(wd), getwd())
    parallel::clusterEvalQ(bootstrap_cluster, {
      source("./functions/00.basic_functions.R")
      source("./functions/01.CC_functions.R")
      NULL
    })
    parallel::clusterExport(
      bootstrap_cluster,
      varlist = c("CC_bootstrap_MP", "CC_bootstrap_chunk"),
      envir = .GlobalEnv
    )
    parallel::clusterEvalQ(bootstrap_cluster, {
      needed <- c("FAST_joint_bias_coefficient", "FAST_logistic_bias_coefficient", "VAR.C", "BCA.cc", "CC_bootstrap_MP", "CC_bootstrap_chunk")
      missing <- needed[!vapply(needed, exists, logical(1),
                                mode = "function", inherits = TRUE)]
      if (length(missing)) stop("Missing worker functions: ", paste(missing, collapse = ", "))
      NULL
    })
  }, error = function(e) {
    parallel::stopCluster(bootstrap_cluster)
    bootstrap_cluster <<- NULL
    stop("CC parallel cluster initialization failed: ", conditionMessage(e))
  })
}
message("CC Bootstrap: ", if (is.null(bootstrap_cluster)) 1L else length(bootstrap_cluster),
        " worker(s); B = ", bootstrap_B)

dir.create("./Sec4.Simulation/Simulation_data/01.CC_data_CP/",
           recursive = TRUE, showWarnings = FALSE)



# ------------------------------------------------------------
# 2) Simulation Data Containers
# ------------------------------------------------------------
# Pre-allocate arrays for Monte Carlo results.
CASE.NIE    <- array()
CASE.NDE    <- array()
CASE.MP     <- array()
CASE.MP_BC1 <- array(); CASE.MP_BC2 <- array()


# ------------------------------------------------------------
# 2-1) Simulation Loop (Data Generation → Estimation → Store)
# ------------------------------------------------------------
# Both CC models are linear; logistic separation is not applicable.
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
    CASE.NDE <- rep(NA_real_, M)
    CASE.MP <- rep(NA_real_, M)
    CASE.MP_BC1 <- rep(NA_real_, M)
    CASE.MP_BC2 <- rep(NA_real_, M)
    CASE.separation_med <- rep(FALSE, M)
    CASE.separation_out <- rep(FALSE, M)
    
    # [CP-2] One CI and coverage indicator per simulation replication/method.
    CASE.CI_lower <- matrix(NA_real_, M, 3)
    CASE.CI_upper <- matrix(NA_real_, M, 3)
    CASE.Covered <- matrix(NA_integer_, M, 3)
    CASE.N_boot_valid <- matrix(NA_integer_, M, 3)
    CASE.N_boot_failed <- matrix(NA_integer_, M, 3)
    # Keep the original fixed M draws. Separated draws are not replaced.
    
    ############################# Simulation ##############################
    for (m in 1:M) {
      
      # --------------------------------------------------------
      # Data Generation
      # --------------------------------------------------------
      Dat <- Surv.sim.cc(n = N, beta = beta_sim, theta = theta_sim)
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
      
      # --------------------------------------------------------
      # Mediation Model (Linear for Continuous Mediator)
      # --------------------------------------------------------
      Med <- FAST_fit_lm(med_formula, data = data, role = "mediator", design = .fast_med)
      # Skip this iteration if coefficients contain NA
      if (any(is.na(coef(Med)))) {
        cat(paste0("NA detected in mediation model at iteration ", m, ". Skipping...\n"))
        next
      }
      th        <- summary(Med)$coefficients[, 1]  # theta estimates
      sig_theta <- vcov(Med)                       # Var-Cov of theta
      sig2_med  <- summary(Med)$sigma^2            # Residual variance (mediator)
      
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
      sig2_outcome <- summary(Outcome)$sigma^2 # Residual variance
      
      # --------------------------------------------------------
      # Joint Covariance–Variance Matrix of (beta, theta)
      # --------------------------------------------------------
      COV <- VAR.C(beta = beta, th = th, u = u, sig.beta = sig_beta, sig.th = sig_theta)
      
      # --------------------------------------------------------
      # Estimation (Ordinary + Bias-Corrected)
      # --------------------------------------------------------
      b_eta <- FAST_joint_bias_coefficient(
        case_name = "CC", outcome_fit = Outcome, mediator_fit = Med,
        beta = beta, th = th,
        outcome_design = .fast_out, mediator_design = .fast_med,
        outcome_cov = sig_beta, mediator_cov = sig_theta)
      CASE.CMA       <- BCA.cc(beta = beta, th = th, u = u, x1 = x1, x2 = x2,
                               COV = COV, b_eta = b_eta, n = nrow(data))
      CASE.NIE[m]    <- CASE.CMA$NIE
      CASE.NDE[m]    <- CASE.CMA$NDE
      CASE.MP[m]     <- CASE.CMA$MP
      CASE.MP_BC1[m] <- CASE.CMA$MP_BC1
      CASE.MP_BC2[m] <- CASE.CMA$MP_BC2
      
      # [CP-3] Add immediately after storing the three MP estimates.
      if (N %in% coverage_N_values) {
        point_estimate <- c(
          Est = as.numeric(CASE.CMA$MP),
          Est1 = as.numeric(CASE.CMA$MP_BC1),
          Est2 = as.numeric(CASE.CMA$MP_BC2)
        )
        CI_CC <- CC_percentile_bootstrap_CI(
          data = data, point_estimate = point_estimate,
          med_formula = med_formula, out_formula = out_formula,
          u = u, x1 = x1, x2 = x2,
          bootstrap_B = bootstrap_B, alpha_tail = alpha_tail,
          seed = bootstrap_seed + i * 10000000L + N * 10000L + m
        )
        CASE.CI_lower[m, ] <- CI_CC$CI_lower
        CASE.CI_upper[m, ] <- CI_CC$CI_upper
        CASE.Covered[m, ] <- as.integer(
          CI_CC$CI_lower <= TrueMP[i] & TrueMP[i] <= CI_CC$CI_upper
        )
        CASE.N_boot_valid[m, ] <- CI_CC$N_boot_valid
        CASE.N_boot_failed[m, ] <- CI_CC$N_boot_failed
      }
      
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
      paste0("LIST_CC_i", i, "_N", N),
      data.frame(
        NIE    = CASE.NIE,
        NDE    = CASE.NDE,
        MP     = CASE.MP,
        MP_BC1 = CASE.MP_BC1,
        MP_BC2 = CASE.MP_BC2,
        rep_id = seq_len(M),
        separation_mediator = CASE.separation_med,
        separation_outcome = CASE.separation_out,
        separation_any = CASE.separation_med | CASE.separation_out,
        
        # [CP-4] Save the per-replication CI, indicator and failed-bootstrap count.
        MP_CI_lower = CASE.CI_lower[, 1],
        MP_CI_upper = CASE.CI_upper[, 1],
        MP_Covered = CASE.Covered[, 1],
        MP_N_boot_valid = CASE.N_boot_valid[, 1],
        MP_N_boot_failed = CASE.N_boot_failed[, 1],
        MP_BC1_CI_lower = CASE.CI_lower[, 2],
        MP_BC1_CI_upper = CASE.CI_upper[, 2],
        MP_BC1_Covered = CASE.Covered[, 2],
        MP_BC1_N_boot_valid = CASE.N_boot_valid[, 2],
        MP_BC1_N_boot_failed = CASE.N_boot_failed[, 2],
        MP_BC2_CI_lower = CASE.CI_lower[, 3],
        MP_BC2_CI_upper = CASE.CI_upper[, 3],
        MP_BC2_Covered = CASE.Covered[, 3],
        MP_BC2_N_boot_valid = CASE.N_boot_valid[, 3],
        MP_BC2_N_boot_failed = CASE.N_boot_failed[, 3],
        Bootstrap_B = bootstrap_B,
        Alpha_tail = alpha_tail,
        CI_method = "percentile",
        CI_TrueMP = TrueMP[i]
      )
    )
    
    write.csv(
      get(paste0("LIST_CC_i", i, "_N", N)),
      paste0(
        "./Sec4.Simulation/Simulation_data/01.CC_data_CP/",
        paste0("LIST_CC_i", i, "_N", N), ".csv"
      ),
      row.names = FALSE
    )
  }
}


# [SPEED-5] Stop workers only after ALL simulation combinations have finished.
if (!is.null(bootstrap_cluster)) {
  parallel::stopCluster(bootstrap_cluster)
  bootstrap_cluster <- NULL
}

# Separation report for the fixed 5,000 generated replications per scenario.
write.csv(
  separation_summary,
  "./Sec4.Simulation/Simulation_data/01.CC_data_CP/CC_separation_summary.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 3-1) Load Simulation Data & Prepare for Summary
# ------------------------------------------------------------
# Read back the saved CSV files for selected N and cases.
folder_path <- "./Sec4.Simulation/Simulation_data/01.CC_data_CP/"

i_values     <- 1:3
N_values     <- coverage_N_values
CC_data_list <- list()

# Load all (i, N) datasets
for (i in i_values) {
  for (N in N_values) {
    var_name  <- paste0("LIST_CC_i", i, "_N", N)
    file_path <- paste0(folder_path, var_name, ".csv")
    CC_data_list[[var_name]] <- read.csv(file_path)
  }
}

# ------------------------------------------------------------
# 3-2) Prepare for alpha-trimmed Summary
# ------------------------------------------------------------
# Append after the existing CC summary section.
# Run after true_value_CC and make_csvfile() have been loaded.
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
# Output tables for MP.
result_MP <- data.frame(
  Case = 0, N = 0, TrueMP = 0,
  Est = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)

# Wrapper to compute summary metrics for one dataset
# (i, N are parsed from the object/file names)
# alpha = 0: overall; alpha = alpha_trim: trimmed.
Simulation_summary_CC <- function(df, i, N, alpha = 0) {
  
  #### MP
  MP <- alpha_trim_values(df$MP, alpha)
  Est_MP        <- mean(MP, na.rm = TRUE)
  Var10_MP      <- 10 * var(MP, na.rm = TRUE)
  Bias_MP       <- Est_MP - true_value_CC[i, "TrueMP"]
  Rbias100_MP   <- 100 * (Est_MP - true_value_CC[i, "TrueMP"]) / true_value_CC[i, "TrueMP"]
  
  MP_BC1 <- alpha_trim_values(df$MP_BC1, alpha)
  Est_MP_BC1    <- mean(MP_BC1, na.rm = TRUE)
  Var10_MP_BC1  <- 10 * var(MP_BC1, na.rm = TRUE)
  Bias_MP_BC1   <- Est_MP_BC1 - true_value_CC[i, "TrueMP"]
  Rbias100_MP_BC1 <- 100 * (Est_MP_BC1 - true_value_CC[i, "TrueMP"]) / true_value_CC[i, "TrueMP"]
  
  MP_BC2 <- alpha_trim_values(df$MP_BC2, alpha)
  Est_MP_BC2    <- mean(MP_BC2, na.rm = TRUE)
  Var10_MP_BC2  <- 10 * var(MP_BC2, na.rm = TRUE)
  Bias_MP_BC2   <- Est_MP_BC2 - true_value_CC[i, "TrueMP"]
  Rbias100_MP_BC2 <- 100 * (Est_MP_BC2 - true_value_CC[i, "TrueMP"]) / true_value_CC[i, "TrueMP"]
  
  result_MP <- data.frame(
    Case = i, N = N,
    TrueMP = t(true_value_CC[i, c(3)]),
    Est = round(Est_MP, 5),
    Var = round(Var10_MP, 5),
    Bias = round(Bias_MP, 5),
    RBias = round(Rbias100_MP, 5),
    Est1 = round(Est_MP_BC1, 5),
    Var1 = round(Var10_MP_BC1, 5),
    Bias1 = round(Bias_MP_BC1, 5),
    RBias1 = round(Rbias100_MP_BC1, 5),
    Est2 = round(Est_MP_BC2, 5),
    Var2 = round(Var10_MP_BC2, 5),
    Bias2 = round(Bias_MP_BC2, 5),
    RBias2 = round(Rbias100_MP_BC2, 5)
  )
  return(list(result_MP))
}

# The existing make_csvfile() removes the initial dummy row.
final_list_overall <- list(result_MP)
final_list_trimmed <- list(result_MP)
result_CC_separation_counts <- NULL
result_CC_trimming_counts <- NULL

# Run summaries across all loaded datasets
for (i in i_values) {
  for (N in N_values) {
    var_name <- paste0("LIST_CC_i", i, "_N", N)
    df <- CC_data_list[[var_name]]
    
    # Overall: use all non-missing estimates, including extreme values.
    temp_overall <- Simulation_summary_CC(df, i, N, alpha = 0)
    final_list_overall[[1]] <- rbind(final_list_overall[[1]], temp_overall[[1]])
    
    # Trimmed: calculate each column after removing both tails.
    temp_trimmed <- Simulation_summary_CC(df, i, N, alpha = alpha_trim)
    final_list_trimmed[[1]] <- rbind(final_list_trimmed[[1]], temp_trimmed[[1]])
    
    # Both CC models are linear, so logistic separation is not applicable.
    # Missing CC estimates are not counted as separation.
    separation_counts <- data.frame(
      Case = i, N = N, N_total = nrow(df),
      N_separation_mediator = 0L,
      N_separation_outcome = 0L,
      N_separation_both = 0L,
      N_separation = 0L,
      Separation_pct = if (nrow(df) > 0) 0 else NA_real_
    )
    result_CC_separation_counts <- rbind(result_CC_separation_counts, separation_counts)
    
    # Trimming counts exclude NA/NaN and are recorded separately for each column.
    # Do not add these columns: different estimates can trim different replications.
    trimming_counts <- data.frame(
      Case = i, N = N, N_total = nrow(df), Alpha = alpha_trim,
      N_trimmed_MP = 2 * floor(alpha_trim * sum(!is.na(df$MP))),
      N_trimmed_MP_BC1 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC1))),
      N_trimmed_MP_BC2 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC2)))
    )
    result_CC_trimming_counts <- rbind(result_CC_trimming_counts, trimming_counts)
  }
}

# Keep the existing publication-table format.
result_MP_CC_overall <- make_csvfile(final_list_overall[[1]])
result_MP_CC_trimmed <- make_csvfile(final_list_trimmed[[1]])

# ------------------------------------------------------------
# 5) Save Results
# Reformat to publication-ready CSV
# ------------------------------------------------------------
result_folder <- "./Sec4.Simulation/Simulation_result/01.CC_result_CP/"
dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)

write.csv(result_MP_CC_overall, paste0(result_folder, "Simul_result_CC_MP_overall.csv"), row.names = FALSE)
write.csv(result_MP_CC_trimmed, paste0(result_folder, "Simul_result_CC_MP_trimmed.csv"), row.names = FALSE)
write.csv(result_CC_separation_counts, paste0(result_folder, "Simul_result_CC_separation_counts.csv"), row.names = FALSE)
write.csv(result_CC_trimming_counts, paste0(result_folder, "Simul_result_CC_trimming_counts.csv"), row.names = FALSE)

print(result_MP_CC_overall)
print(result_MP_CC_trimmed)
print(result_CC_separation_counts)
print(result_CC_trimming_counts)

# [CP-5] Append AFTER the existing overall / trimmed summary section.
# Read coverage from the untrimmed raw data, not final_list_trimmed.

result_CP_CC <- data.frame()
CP_methods <- c("Est", "Est1", "Est2")
CP_columns <- c("MP", "MP_BC1", "MP_BC2")

for (i in i_values) {
  for (N in N_values) {
    df <- CC_data_list[[paste0("LIST_CC_i", i, "_N", N)]]
    
    for (j in seq_along(CP_methods)) {
      lower <- df[[paste0(CP_columns[j], "_CI_lower")]]
      upper <- df[[paste0(CP_columns[j], "_CI_upper")]]
      boot_failed <- df[[paste0(CP_columns[j], "_N_boot_failed")]]
      stopifnot(length(lower) == nrow(df), length(upper) == nrow(df))
      
      valid_CI <- is.finite(lower) & is.finite(upper) & lower <= upper
      N_CI_valid <- sum(valid_CI)
      N_CI_failed <- nrow(df) - N_CI_valid
      true_MP <- true_value_CC[i, "TrueMP"]
      
      covered <- lower[valid_CI] <= true_MP & true_MP <= upper[valid_CI]
      CI_length <- upper[valid_CI] - lower[valid_CI]
      
      CP <- if (N_CI_valid > 0) mean(covered) else NA_real_
      MCSE <- if (N_CI_valid > 0)
        sqrt(CP * (1 - CP) / N_CI_valid) else NA_real_
      
      CP_row <- data.frame(
        Case = i, N = N, Method = CP_methods[j],
        Bootstrap_B = bootstrap_B, Alpha_tail = alpha_tail, CI_method = "percentile",
        N_total = nrow(df), N_CI_valid = N_CI_valid,
        N_CI_failed = N_CI_failed, N_covered = sum(covered),
        CP = round(CP, 5), CP_pct = round(100 * CP, 3),
        MCSE = round(MCSE, 6),
        Mean_CI_length = if (N_CI_valid > 0) round(mean(CI_length), 5) else NA_real_,
        Median_CI_length = if (N_CI_valid > 0) round(median(CI_length), 5) else NA_real_,
        N_boot_failed_total = sum(boot_failed, na.rm = TRUE)
      )
      result_CP_CC <- rbind(result_CP_CC, CP_row)
    }
  }
}

write.csv(result_CP_CC,
          paste0(result_folder, "Simul_result_CC_coverage.csv"),
          row.names = FALSE)

write.csv(result_CP_CC,
          paste0(result_folder, "Simul_result_CC_MP_coverage.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 6-1) Diagnostic results
# ------------------------------------------------------------
# print(result_CP_CC)
# method_labels <- c(Est = 'Ordinary', Est1 = 'BC1', Est2 = 'BC2')
# plot_MP_CP_CC <- function(results, summary_name) {
#   results <- results %>% filter(Method %in% names(method_labels))
#   results$Estimator <- factor(method_labels[as.character(results$Method)],
#                               levels = c('Ordinary', 'BC1', 'BC2'))
#   
#   ggplot(results, aes(x = N, y = CP, color = Estimator,
#                       shape = Estimator, linetype = Estimator, group = Estimator)) +
#     geom_hline(yintercept = 0.95, color = 'grey40', linetype = 'dashed') +
#     geom_line(linewidth = 0.9) +
#     geom_point(size = 2.8) +
#     facet_wrap(~ Case, labeller = label_both) +
#     scale_x_continuous(breaks = c(200, 300, 600)) +
#     scale_y_continuous(
#       breaks = function(limits) pretty(limits, n = 6),
#       labels = function(x) 100 * x
#     ) +
#     scale_color_manual(values = c(Ordinary = '#333333', BC1 = '#0072B2', BC2 = '#D55E00'), drop = FALSE) +
#     scale_shape_manual(values = c(Ordinary = 16, BC1 = 17, BC2 = 15), drop = FALSE) +
#     scale_linetype_manual(values = c(Ordinary = 'solid', BC1 = 'dashed', BC2 = 'dotted'), drop = FALSE) +
#     labs(x = 'Sample size',
#          y = 'Coverage probability (%)',
#          color = NULL, shape = NULL, linetype = NULL) +
#     theme_bw(base_size = 16) +
#     theme(
#       legend.position = 'bottom',
#       legend.text = element_text(size = 15),
#       legend.key.width = grid::unit(1.2, 'cm'),
#       
#       axis.title = element_text(size = 17),
#       axis.text.x = element_text(
#         size = 14, color = 'black', angle = 45, hjust = 1
#       ),
#       axis.text.y = element_text(size = 14, color = 'black'),
#       
#       strip.text = element_text(size = 14),
#       strip.text.y = element_text(angle = 0),
#       
#       plot.title = element_text(size = 16),
#       panel.grid.minor = element_blank()
#     )
# };plot_MP_CP_CC(result_CP_CC, 'CC')
# plot_CP_CC_overall <- plot_MP_CP_CC(result_CP_CC, 'CC')
# ggsave(paste0(result_folder, 'CC_CP_overall.png'), plot_CP_CC_overall,
#        width = 13, height = 4, dpi = 300)
# ggsave(paste0(result_folder, 'CC_CP_overall.pdf'), plot_CP_CC_overall,
#        width = 13, height = 4)
