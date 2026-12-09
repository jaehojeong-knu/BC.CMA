# ============================================================
# 03.BC_Simulation.R
# ------------------------------------------------------------
# Simulation script for Binary Outcome and Continuous Mediator case
# corresponding to Section 4.3 in the manuscript.
#
# This script performs:
#   1) Parameter setting and true-value calculation
#   2) Monte Carlo simulation for multiple sample sizes
#   3) Estimation of NDE, NIE, MP and their bias-corrected versions
#   4) Summary and visualization-ready data generation
#
# Dependencies:
#   - Requires 00.basic_functions.R and 03.BC_functions.R
# ============================================================

source('./functions/00.basic_functions.R')
source('./functions/03.BC_functions.R')

# ------------------------------------------------------------
# 1) Parameter and True-Value Setting
# ------------------------------------------------------------
# Set exposure levels (x1, x2), covariate value u, and parameter sets.
u  <- 4
x1 <- 1
x2 <- 0

# Three parameter sets roughly targeting MP ≈ 50%, 30%, and 10%
# (Mediator model parameters: th*, Outcome model parameters: beta*)
th1   <- c(0.15, 1.25, 0.10)
beta1 <- c(0.50, 0.80, 0.50, 0.25, 0.10)

th2   <- c(0.15, 0.80, 0.10)
beta2 <- c(0.50, 0.80, 0.20, 0.25, 0.10)

th3   <- c(0.15, 0.20, 0.10)
beta3 <- c(0.50, 0.70, 0.45, 0.25, 0.10)

theta_true <- cbind(th1, th2, th3)
beta_true  <- cbind(beta1, beta2, beta3)

# Compute "true" effects using CMA.bc (analytical target)
TrueNIE <- rep(0, 3)
TrueNDE <- rep(0, 3)
TrueMP  <- rep(0, 3)

for (m in 1:3) {
  i      <- m
  th.T   <- theta_true[, i]
  beta.T <- beta_true[, i]
  True   <- CMA.bc(beta.T, th.T, sig2 = 1, u, x1 = x1, x2 = x2)
  TrueNIE[i] <- True$NIE
  TrueNDE[i] <- True$NDE
  TrueMP[i]  <- True$MP
}
true_value_BC <- cbind(TrueNDE, TrueNIE, TrueMP, t(beta_true), t(theta_true)); true_value_BC


# ------------------------------------------------------------
# 2) Simulation Data Containers
# ------------------------------------------------------------
# Pre-allocate arrays for Monte Carlo results.
CASE.NIE     <- array()
CASE.NIE_BC1 <- array(); CASE.NIE_BC2 <- array()
CASE.NDE     <- array()
CASE.NDE_BC1 <- array(); CASE.NDE_BC2 <- array()
CASE.MP      <- array()
CASE.MP_BC1  <- array(); CASE.MP_BC2  <- array()


# ------------------------------------------------------------
# 2-1) Simulation Loop (Data Generation → Estimation → Store)
# ------------------------------------------------------------
separation_summary <- data.frame()
# For each scenario i and sample size N, run M Monte Carlo iterations.
# [PERFORMANCE] Main Monte Carlo PSOCK worker setting (Mac/Windows).
# main_workers=1L uses original, strictly serial code.
# main_workers>1L generates ALL Surv.sim draws on parent in the old order;
# only deterministic model fitting and BCA are distributed.
main_workers <- 2L
main_batch_size <- 400L
stopifnot(length(main_workers)==1L, main_workers>=1L, main_workers==as.integer(main_workers),
          length(main_batch_size)==1L, main_batch_size>=1L)
main_cluster <- NULL
if (main_workers > 1L) {
  main_cluster <- parallel::makeCluster(main_workers, type="PSOCK")
  tryCatch({
    parallel::clusterCall(main_cluster, function(wd) setwd(wd), getwd())
    parallel::clusterEvalQ(main_cluster, {
      source("./functions/00.basic_functions.R")
      source("./functions/03.BC_functions.R")
      NULL
    })
  }, error=function(e) {
    parallel::stopCluster(main_cluster)
    main_cluster <<- NULL
    stop("Main cluster initialization failed: ", conditionMessage(e))
  })
}

set.seed(2025)
for (i in c(1, 2, 3)) {
  for (N in c(100, 200, 300, 400, 600)) {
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
    
    ############################# Simulation ##############################
    if (is.null(main_cluster)) {
    for (m in 1:M) {
      
      # --------------------------------------------------------
      # Data Generation
      # --------------------------------------------------------
      Dat <- Surv.sim.bc(n = N, beta = beta_sim, theta = theta_sim)
      Xc <- Dat$x[, 1]; Mc <- Dat$x[, 2]; Uc <- Dat$x[, 3:ncol(Dat$x)]
      Yc <- Dat$y
      data <- data.frame(Yc, Xc, Mc, Uc)
      # [SPEED] Shared design matrices for separation and low-level fitting.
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
      CASE.separation_out[m] <- FAST_has_separation(out_formula, data, "outcome", .fast_out)
      if (CASE.separation_med[m] || CASE.separation_out[m]) {
        # All effect estimates for this replication remain NA.
        next
      }
      
      # --------------------------------------------------------
      # Mediator Model (Linear for Continuous Mediator)
      # --------------------------------------------------------
      Med <- FAST_fit_lm(med_formula, data = data, role = "mediator", design = .fast_med)
      # Skip this iteration if coefficients contain NA
      if (any(is.na(coef(Med)))) {
        cat(paste0("NA detected in mediation model at iteration ", m, ". Skipping...\n"))
        next
      }
      th        <- summary(Med)$coefficients[, 1]  # theta estimates
      sig_theta <- vcov(Med)                       # Var-Cov of theta
      sig2_med  <- summary(Med)$sigma^2            # Residual variance of mediator
      
      # --------------------------------------------------------
      # Outcome Model (Logistic for Binary Outcome)
      # --------------------------------------------------------
      Outcome <- FAST_fit_glm(out_formula, data = data, role = "outcome", design = .fast_out)
      # Skip this iteration if coefficients contain NA
      if (any(is.na(coef(Outcome)))) {
        cat(paste0("NA detected in outcome model at iteration ", m, ". Skipping...\n"))
        next
      }
      beta <- summary(Outcome)$coefficients[, 1]
      # Reorder to (Intercept, X, M, X:M, U's) as used in downstream functions
      beta     <- c(beta[1], beta[2], beta[3], beta[length(beta)], beta[4:(length(beta) - 1)])
      sig_beta <- vcov(Outcome)  # Var-Cov of beta
      
      # --------------------------------------------------------
      # Joint Covariance–Variance Matrix of (beta, theta)
      # --------------------------------------------------------
      COV <- VAR.C(beta = beta, th = th, u = u, sig.beta = sig_beta, sig.th = sig_theta)
      
      # --------------------------------------------------------
      # Leading coefficient-induced bias for eta = (beta, theta)
      # --------------------------------------------------------
      b_eta <- FAST_joint_bias_coefficient(
        case_name = "BC", outcome_fit = Outcome, mediator_fit = Med,
        beta = beta, th = th,
        outcome_design = .fast_out, mediator_design = .fast_med,
        outcome_cov = sig_beta, mediator_cov = sig_theta)

      # --------------------------------------------------------
      # Estimation (Ordinary + Bias-Corrected)
      # --------------------------------------------------------
      CASE.CMA        <- BCA.bc(beta = beta, th = th, u = u, x1 = x1, x2 = x2,
                                sig2 = sig2_med, COV = COV, b_eta = b_eta, n = nrow(data))
      CASE.NIE[m]     <- CASE.CMA$NIE
      CASE.NIE_BC1[m] <- CASE.CMA$NIE_BC1
      CASE.NIE_BC2[m] <- CASE.CMA$NIE_BC2
      CASE.NDE[m]     <- CASE.CMA$NDE
      CASE.NDE_BC1[m] <- CASE.CMA$NDE_BC1
      CASE.NDE_BC2[m] <- CASE.CMA$NDE_BC2
      CASE.MP[m]      <- CASE.CMA$MP
      CASE.MP_BC1[m]  <- CASE.CMA$MP_BC1
      CASE.MP_BC2[m]  <- CASE.CMA$MP_BC2
      
      if (m %% 100L == 0L || m == M) print(paste0("End ", i, " / ", N, " / ", m, " / ", M))
    }
    } else {
    # [PERFORMANCE] Main simulation: original draws on parent, deterministic fits on workers.
    for (.start in seq.int(1L, M, by = main_batch_size)) {
      .ids <- seq.int(.start, min(M, .start + main_batch_size - 1L))
      # Unchanged Surv.sim call and RNG order relative to original for(m in 1:M).
      .datasets <- lapply(.ids, function(.m) Surv.sim.bc(n = N, beta = beta_sim, theta = theta_sim))
      .parts <- split(seq_along(.datasets), rep(seq_len(length(main_cluster)), length.out=length(.datasets)))
      .tasks <- lapply(.parts, function(.idx) .datasets[.idx])
      .res_by_worker <- parallel::parLapply(
        main_cluster, .tasks, FAST_main_batch, case_name="BC", u=u, x1=x1, x2=x2
      )
      # Place results by ORIGINAL Monte Carlo replication index, regardless of worker.
      for (.w in seq_along(.parts)) {
        for (.k in seq_along(.parts[[.w]])) {
          mm <- .ids[.parts[[.w]][.k]]
          fit <- .res_by_worker[[.w]][[.k]]
          CASE.separation_med[mm] <- fit$sep_med
          CASE.separation_out[mm] <- fit$sep_out
          if (is.null(fit$values)) next
          CASE.NIE[mm] <- fit$values$NIE
          CASE.NIE_BC1[mm] <- fit$values$NIE_BC1
          CASE.NIE_BC2[mm] <- fit$values$NIE_BC2
          CASE.NDE[mm] <- fit$values$NDE
          CASE.NDE_BC1[mm] <- fit$values$NDE_BC1
          CASE.NDE_BC2[mm] <- fit$values$NDE_BC2
          CASE.MP[mm] <- fit$values$MP
          CASE.MP_BC1[mm] <- fit$values$MP_BC1
          CASE.MP_BC2[mm] <- fit$values$MP_BC2
        }
      }
      print(paste0("End ", i, " / ", N, " / ", max(.ids), " / ", M))
    }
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
      paste0("LIST_BC_i", i, "_N", N),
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
    write.csv(
      get(paste0("LIST_BC_i", i, "_N", N)),
      paste0(
        "./Sec4.Simulation/Simulation_data/03.BC_data/",
        paste0("LIST_BC_i", i, "_N", N), ".csv"
      ),
      row.names = FALSE
    )
  }
}


# [PERFORMANCE] Release worker processes after all main MC fits.
if (!is.null(main_cluster)) {
  parallel::stopCluster(main_cluster)
  main_cluster <- NULL
}

# Separation report for the fixed 5,000 generated replications per scenario.
write.csv(
  separation_summary,
  "./Sec4.Simulation/Simulation_data/03.BC_data/BC_separation_summary.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 3-1) Load Simulation Data & Prepare for Summary
# ------------------------------------------------------------
# Read back the saved CSV files for selected N and cases.
folder_path <- "./Sec4.Simulation/Simulation_data/03.BC_data/"

i_values      <- 1:3
N_values      <- c(100, 200, 300, 600)
BC_data_list  <- list()

# Load all (i, N) datasets
for (i in i_values) {
  for (N in N_values) {
    var_name  <- paste0("LIST_BC_i", i, "_N", N)
    file_path <- paste0(folder_path, var_name, ".csv")
    BC_data_list[[var_name]] <- read.csv(file_path)
  }
}

# ------------------------------------------------------------
# 3-2) Prepare for alpha-trimmed Summary
# ------------------------------------------------------------
# Run after true_value_BC and the existing make_csvfile helpers have been loaded.
alpha_trim <- 0.01  # Remove this fraction from EACH tail of each estimate column.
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
  Est = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)
result_NIE <- data.frame(
  Case = 0, N = 0, TrueNIE = 0,
  Est = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0,
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)
result_MP <- data.frame(
  Case = 0, N = 0, TrueMP = 0,
  Est = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0, 
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)

# alpha = 0: overall; alpha = alpha_trim: trimmed.
# Each mean and variance uses the same vector below.
Simulation_summary_BC <- function(df, i, N, alpha = 0) {
  
  #### NDE
  NDE <- alpha_trim_values(df$NDE, alpha)
  Est_NDE       <- mean(NDE, na.rm = TRUE)
  Var10_NDE     <- 10 * var(NDE, na.rm = TRUE)
  Bias_NDE      <- Est_NDE - true_value_BC[i, "TrueNDE"]
  Rbias100_NDE  <- 100 * (Est_NDE - true_value_BC[i, "TrueNDE"]) / true_value_BC[i, "TrueNDE"]
  
  NDE_BC1 <- alpha_trim_values(df$NDE_BC1, alpha)
  Est_NDE_BC1   <- mean(NDE_BC1, na.rm = TRUE)
  Var10_NDE_BC1 <- 10 * var(NDE_BC1, na.rm = TRUE)
  Bias_NDE_BC1  <- Est_NDE_BC1 - true_value_BC[i, "TrueNDE"]
  Rbias100_NDE_BC1 <- 100 * (Est_NDE_BC1 - true_value_BC[i, "TrueNDE"]) / true_value_BC[i, "TrueNDE"]
  
  NDE_BC2 <- alpha_trim_values(df$NDE_BC2, alpha)
  Est_NDE_BC2   <- mean(NDE_BC2, na.rm = TRUE)
  Var10_NDE_BC2 <- 10 * var(NDE_BC2, na.rm = TRUE)
  Bias_NDE_BC2  <- Est_NDE_BC2 - true_value_BC[i, "TrueNDE"]
  Rbias100_NDE_BC2 <- 100 * (Est_NDE_BC2 - true_value_BC[i, "TrueNDE"]) / true_value_BC[i, "TrueNDE"]
  
  #### NIE
  NIE <- alpha_trim_values(df$NIE, alpha)
  Est_NIE       <- mean(NIE, na.rm = TRUE)
  Var10_NIE     <- 10 * var(NIE, na.rm = TRUE)
  Bias_NIE      <- Est_NIE - true_value_BC[i, "TrueNIE"]
  Rbias100_NIE  <- 100 * (Est_NIE - true_value_BC[i, "TrueNIE"]) / true_value_BC[i, "TrueNIE"]
  
  NIE_BC1 <- alpha_trim_values(df$NIE_BC1, alpha)
  Est_NIE_BC1   <- mean(NIE_BC1, na.rm = TRUE)
  Var10_NIE_BC1 <- 10 * var(NIE_BC1, na.rm = TRUE)
  Bias_NIE_BC1  <- Est_NIE_BC1 - true_value_BC[i, "TrueNIE"]
  Rbias100_NIE_BC1 <- 100 * (Est_NIE_BC1 - true_value_BC[i, "TrueNIE"]) / true_value_BC[i, "TrueNIE"]
  
  NIE_BC2 <- alpha_trim_values(df$NIE_BC2, alpha)
  Est_NIE_BC2   <- mean(NIE_BC2, na.rm = TRUE)
  Var10_NIE_BC2 <- 10 * var(NIE_BC2, na.rm = TRUE)
  Bias_NIE_BC2  <- Est_NIE_BC2 - true_value_BC[i, "TrueNIE"]
  Rbias100_NIE_BC2 <- 100 * (Est_NIE_BC2 - true_value_BC[i, "TrueNIE"]) / true_value_BC[i, "TrueNIE"]
  
  #### MP
  MP <- alpha_trim_values(df$MP, alpha)
  Est_MP       <- mean(MP, na.rm = TRUE)
  Var10_MP     <- 10 * var(MP, na.rm = TRUE)
  Bias_MP      <- Est_MP - true_value_BC[i, "TrueMP"]
  Rbias100_MP  <- 100 * (Est_MP - true_value_BC[i, "TrueMP"]) / true_value_BC[i, "TrueMP"]
  
  MP_BC1 <- alpha_trim_values(df$MP_BC1, alpha)
  Est_MP_BC1   <- mean(MP_BC1, na.rm = TRUE)
  Var10_MP_BC1 <- 10 * var(MP_BC1, na.rm = TRUE)
  Bias_MP_BC1  <- Est_MP_BC1 - true_value_BC[i, "TrueMP"]
  Rbias100_MP_BC1 <- 100 * (Est_MP_BC1 - true_value_BC[i, "TrueMP"]) / true_value_BC[i, "TrueMP"]
  
  MP_BC2 <- alpha_trim_values(df$MP_BC2, alpha)
  Est_MP_BC2   <- mean(MP_BC2, na.rm = TRUE)
  Var10_MP_BC2 <- 10 * var(MP_BC2, na.rm = TRUE)
  Bias_MP_BC2  <- Est_MP_BC2 - true_value_BC[i, "TrueMP"]
  Rbias100_MP_BC2 <- 100 * (Est_MP_BC2 - true_value_BC[i, "TrueMP"]) / true_value_BC[i, "TrueMP"]
  
  # Assemble summary rows
  result_NDE <- data.frame(
    Case   = i, N = N,
    TrueNDE = t(true_value_BC[i, c(1)]),
    Est    = round(Est_NDE, 5),
    Var    = round(Var10_NDE, 5),
    Bias   = round(Bias_NDE, 5),
    RBias  = round(Rbias100_NDE, 5),
    Est1   = round(Est_NDE_BC1, 5),
    Var1   = round(Var10_NDE_BC1, 5),
    Bias1  = round(Bias_NDE_BC1, 5),
    RBias1 = round(Rbias100_NDE_BC1, 5),
    Est2   = round(Est_NDE_BC2, 5),
    Var2   = round(Var10_NDE_BC2, 5),
    Bias2  = round(Bias_NDE_BC2, 5),
    RBias2 = round(Rbias100_NDE_BC2, 5)
  )
  
  result_NIE <- data.frame(
    Case   = i, N = N,
    TrueNIE = t(true_value_BC[i, c(2)]),
    Est    = round(Est_NIE, 5),
    Var    = round(Var10_NIE, 5),
    Bias   = round(Bias_NIE, 5),
    RBias  = round(Rbias100_NIE, 5),
    Est1   = round(Est_NIE_BC1, 5),
    Var1   = round(Var10_NIE_BC1, 5),
    Bias1  = round(Bias_NIE_BC1, 5),
    RBias1 = round(Rbias100_NIE_BC1, 5),
    Est2   = round(Est_NIE_BC2, 5),
    Var2   = round(Var10_NIE_BC2, 5),
    Bias2  = round(Bias_NIE_BC2, 5),
    RBias2 = round(Rbias100_NIE_BC2, 5)
  )
  
  result_MP <- data.frame(
    Case   = i, N = N,
    TrueMP = t(true_value_BC[i, c(3)]),
    Est    = round(Est_MP, 5),
    Var    = round(Var10_MP, 5),
    Bias   = round(Bias_MP, 5),
    RBias  = round(Rbias100_MP, 5),
    Est1   = round(Est_MP_BC1, 5),
    Var1   = round(Var10_MP_BC1, 5),
    Bias1  = round(Bias_MP_BC1, 5),
    RBias1 = round(Rbias100_MP_BC1, 5),
    Est2   = round(Est_MP_BC2, 5),
    Var2   = round(Var10_MP_BC2, 5),
    Bias2  = round(Bias_MP_BC2, 5),
    RBias2 = round(Rbias100_MP_BC2, 5)
  )
  
  return(list(result_NDE, result_NIE, result_MP))
}

# The existing make_csvfile() helpers remove the initial dummy row.
final_list_overall <- list(result_NDE, result_NIE, result_MP)
final_list_trimmed <- list(result_NDE, result_NIE, result_MP)
result_BC_separation_counts <- NULL
result_BC_trimming_counts <- NULL

for (i in i_values) {
  for (N in N_values) {
    var_name <- paste0("LIST_BC_i", i, "_N", N)
    df <- BC_data_list[[var_name]]
    
    # Overall: use all non-missing estimates, including extreme values.
    temp_overall <- Simulation_summary_BC(df, i, N, alpha = 0)
    final_list_overall[[1]] <- rbind(final_list_overall[[1]], temp_overall[[1]])
    final_list_overall[[2]] <- rbind(final_list_overall[[2]], temp_overall[[2]])
    final_list_overall[[3]] <- rbind(final_list_overall[[3]], temp_overall[[3]])
    
    # Trimmed: calculate each column after removing both tails.
    temp_trimmed <- Simulation_summary_BC(df, i, N, alpha = alpha_trim)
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
    result_BC_separation_counts <- rbind(result_BC_separation_counts, separation_counts)
    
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
    result_BC_trimming_counts <- rbind(result_BC_trimming_counts, trimming_counts)
  }
}

# Keep the existing publication-table format.
result_NDE_BC_overall <- make_csvfile(final_list_overall[[1]])
result_NIE_BC_overall <- make_csvfile(final_list_overall[[2]])
result_MP_BC_overall <- make_csvfile(final_list_overall[[3]])

result_NDE_BC_trimmed <- make_csvfile(final_list_trimmed[[1]])
result_NIE_BC_trimmed <- make_csvfile(final_list_trimmed[[2]])
result_MP_BC_trimmed <- make_csvfile(final_list_trimmed[[3]])

# ------------------------------------------------------------
# 5) Save Results
# Reformat to publication-ready CSV
# ------------------------------------------------------------
result_folder <- "./Sec4.Simulation/Simulation_result/03.BC_result/"
dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)

write.csv(result_NDE_BC_overall, paste0(result_folder, "Simul_result_BC_NDE_overall.csv"), row.names = FALSE)
write.csv(result_NIE_BC_overall, paste0(result_folder, "Simul_result_BC_NIE_overall.csv"), row.names = FALSE)
write.csv(result_MP_BC_overall, paste0(result_folder, "Simul_result_BC_MP_overall.csv"), row.names = FALSE)
write.csv(result_NDE_BC_trimmed, paste0(result_folder, "Simul_result_BC_NDE_trimmed.csv"), row.names = FALSE)
write.csv(result_NIE_BC_trimmed, paste0(result_folder, "Simul_result_BC_NIE_trimmed.csv"), row.names = FALSE)
write.csv(result_MP_BC_trimmed, paste0(result_folder, "Simul_result_BC_MP_trimmed.csv"), row.names = FALSE)
write.csv(result_BC_separation_counts, paste0(result_folder, "Simul_result_BC_separation_counts.csv"), row.names = FALSE)
write.csv(result_BC_trimming_counts, paste0(result_folder, "Simul_result_BC_trimming_counts.csv"), row.names = FALSE)

print(result_MP_BC_overall)
print(result_MP_BC_trimmed)
print(result_BC_separation_counts)
print(result_BC_trimming_counts)


