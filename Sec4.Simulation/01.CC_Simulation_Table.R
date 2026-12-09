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
      source("./functions/01.CC_functions.R")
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
    CASE.NDE <- rep(NA_real_, M)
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
      Dat <- Surv.sim.cc(n = N, beta = beta_sim, theta = theta_sim)
      Xc <- Dat$x[, 1]; Mc <- Dat$x[, 2]; Uc <- Dat$x[, 3:ncol(Dat$x)]
      Yc <- Dat$y
      data <- data.frame(Yc, Xc, Mc, Uc)
      # [SPEED] Same reusable mediator/outcome design matrices as BC and BB.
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
      # Leading coefficient-induced bias for eta = (beta, theta)
      # --------------------------------------------------------
      b_eta <- FAST_joint_bias_coefficient(
        case_name = "CC", outcome_fit = Outcome, mediator_fit = Med,
        beta = beta, th = th,
        outcome_design = .fast_out, mediator_design = .fast_med,
        outcome_cov = sig_beta, mediator_cov = sig_theta)

      # --------------------------------------------------------
      # Estimation (Ordinary + Bias-Corrected)
      # --------------------------------------------------------
      CASE.CMA       <- BCA.cc(beta = beta, th = th, u = u, x1 = x1, x2 = x2,
                               COV = COV, b_eta = b_eta, n = nrow(data))
      CASE.NIE[m]    <- CASE.CMA$NIE
      CASE.NDE[m]    <- CASE.CMA$NDE
      CASE.MP[m]     <- CASE.CMA$MP
      CASE.MP_BC1[m] <- CASE.CMA$MP_BC1
      CASE.MP_BC2[m] <- CASE.CMA$MP_BC2
      
      if (m %% 100L == 0L || m == M) print(paste0("End ", i, " / ", N, " / ", m, " / ", M))
    }
    } else {
    # [PERFORMANCE] Main simulation: original draws on parent, deterministic fits on workers.
    for (.start in seq.int(1L, M, by = main_batch_size)) {
      .ids <- seq.int(.start, min(M, .start + main_batch_size - 1L))
      # Unchanged Surv.sim call and RNG order relative to original for(m in 1:M).
      .datasets <- lapply(.ids, function(.m) Surv.sim.cc(n = N, beta = beta_sim, theta = theta_sim))
      .parts <- split(seq_along(.datasets), rep(seq_len(length(main_cluster)), length.out=length(.datasets)))
      .tasks <- lapply(.parts, function(.idx) .datasets[.idx])
      .res_by_worker <- parallel::parLapply(
        main_cluster, .tasks, FAST_main_batch, case_name="CC", u=u, x1=x1, x2=x2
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
          CASE.NDE[mm] <- fit$values$NDE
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
        separation_any = CASE.separation_med | CASE.separation_out
      )
    )
    
    write.csv(
      get(paste0("LIST_CC_i", i, "_N", N)),
      paste0(
        "./Sec4.Simulation/Simulation_data/01.CC_data/",
        paste0("LIST_CC_i", i, "_N", N), ".csv"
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
  "./Sec4.Simulation/Simulation_data/01.CC_data/CC_separation_summary.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 3-1) Load Simulation Data & Prepare for Summary
# ------------------------------------------------------------
# Read back the saved CSV files for selected N and cases.
folder_path <- "./Sec4.Simulation/Simulation_data/01.CC_data/"

i_values     <- 1:3
N_values     <- c(100, 200, 300, 600)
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
result_folder <- "./Sec4.Simulation/Simulation_result/01.CC_result/"
dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)

write.csv(result_MP_CC_overall, paste0(result_folder, "Simul_result_CC_MP_overall.csv"), row.names = FALSE)
write.csv(result_MP_CC_trimmed, paste0(result_folder, "Simul_result_CC_MP_trimmed.csv"), row.names = FALSE)
write.csv(result_CC_separation_counts, paste0(result_folder, "Simul_result_CC_separation_counts.csv"), row.names = FALSE)
write.csv(result_CC_trimming_counts, paste0(result_folder, "Simul_result_CC_trimming_counts.csv"), row.names = FALSE)

print(result_MP_CC_overall)
print(result_MP_CC_trimmed)
print(result_CC_separation_counts)
print(result_CC_trimming_counts)





