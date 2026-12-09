# ============================================================
# 04.BB_Simulation_TE.R
# Main Cases 1/2/3 x 10 true TE values x n=200/300/600.
# Tables and plots compare Ordinary, BC1 and BC2; plot rows=Case, columns=n.
# Run from the 02.Github project root (the folder containing functions/).
# Original data generators, fitting and BCA formulas are unchanged.
# ============================================================

source('./functions/00.basic_functions.R')
source('./functions/04.BB_functions.R')

# ------------------------------------------------------------
# 1) Settings and all three baseline main Cases
# ------------------------------------------------------------
u <- 4
x1 <- 1
x2 <- 0
case_values <- 1:3
TE_values <- c(0.10, 0.20, 0.30, 0.40, 0.55, 0.70, 0.85, 1.00, 1.15, 1.30)
N_values <- c(200, 300, 600)
M <- 5000L
alpha_trim <- 0.001  # Fraction from EACH tail; unchanged from main.

th1   <- c(-1.00, 2.40, 0.05)
beta1 <- c(0.50, 0.30, 0.60, 0.45, 0.10)
th2   <- c(-1.00, 2.50, 0.05)
beta2 <- c(0.50, 0.70, 0.50, 0.20, 0.10)
th3   <- c(-1.00, 2.40, 0.05)
beta3 <- c(0.50, 0.90, 0.15, 0.30, 0.10)
theta_main <- cbind(th1, th2, th3)
beta_main <- cbind(beta1, beta2, beta3)

true_effects <- function(beta, th) {
  CMA.bb(beta, th, u = u, x1 = x1, x2 = x2)
}
effect_parts <- function(effects) {
  log(as.numeric(c(NDE = effects$NDE, NIE = effects$NIE)))
}
# CC/CB use additive effects. BC/BB use LOG-OR component effects;
# TrueTE is log(NDE)+log(NIE), not the sum of the original ORs.
base_TE <- base_MP <- numeric(3)
for (current_case in case_values) {
  reference <- true_effects(beta_main[, current_case], theta_main[, current_case])
  reference_parts <- effect_parts(reference)
  base_TE[current_case] <- sum(reference_parts)
  base_MP[current_case] <- as.numeric(reference$MP)
  stopifnot(all(reference_parts > 0),
            base_MP[current_case] > 0,
            base_MP[current_case] < 1)
}
stopifnot(all(TE_values > 0), alpha_trim >= 0, alpha_trim < 0.5)

# Case means the ORIGINAL main Case (1,2,3).
# Scenario is the UNIQUE Case x TE condition (1,...,30).
scenario_grid <- rbind(
  data.frame(
    Scenario = 1:21,
    Case = rep(1:3, each = 7),
    TE_index = rep(1:7, times = 3),
    TE_target = rep(TE_values[1:7], times = 3)
  ),
  data.frame(
    Scenario = 22:30,
    Case = rep(1:3, each = 3),
    TE_index = rep(8:10, times = 3),
    TE_target = rep(TE_values[8:10], times = 3)
  )
)
n_scenarios <- nrow(scenario_grid)
theta_true <- matrix(NA_real_, nrow = 3, ncol = n_scenarios)
beta_true <- matrix(NA_real_, nrow = 5, ncol = n_scenarios)
rownames(theta_true) <- paste0('theta', 0:2)
rownames(beta_true) <- paste0('beta', 0:4)
TrueNDE <- TrueNIE <- TrueMP <- TrueTE <- numeric(n_scenarios)
TrueNDE_scale <- TrueNIE_scale <- numeric(n_scenarios)

for (i in seq_len(n_scenarios)) {
  current_case <- scenario_grid$Case[i]
  target_TE <- scenario_grid$TE_target[i]
  th_base <- theta_main[, current_case]
  beta_base <- beta_main[, current_case]
  target_NIE <- base_MP[current_case] * target_TE
  target_NDE <- (1 - base_MP[current_case]) * target_TE
  
  # Match BB log-NIE using the true formula.
  s <- uniroot(function(s) {
    beta_trial <- beta_base
    beta_trial[3:4] <- s * beta_base[3:4]
    effect_parts(true_effects(beta_trial, th_base))[2] - target_NIE
  }, interval = c(0, 2), tol = 1e-12)$root
  
  beta_i <- beta_base
  beta_i[3:4] <- s * beta_base[3:4]
  beta_i[2] <- 0
  nde_without_beta1 <- effect_parts(true_effects(beta_i, th_base))[1]
  beta_i[2] <- (target_NDE - nde_without_beta1) / (x1 - x2)
  beta_true[, i] <- beta_i
  theta_true[, i] <- th_base
  
  True <- true_effects(beta_i, th_base)
  parts <- effect_parts(True)
  TrueNDE[i] <- as.numeric(True$NDE)
  TrueNIE[i] <- as.numeric(True$NIE)
  TrueMP[i] <- as.numeric(True$MP)
  TrueTE[i] <- sum(parts)
  TrueNDE_scale[i] <- parts[1]
  TrueNIE_scale[i] <- parts[2]
}
stopifnot(max(abs(TrueTE - scenario_grid$TE_target)) < 1e-8,
          max(abs(TrueMP - base_MP[scenario_grid$Case])) < 1e-8,
          all(TrueNDE_scale > 0), all(TrueNIE_scale > 0))

# These matrices are indexed by Scenario i, not by the original Case.
# Keep the first three columns used by the original summary calculations.
true_value_BB <- cbind(TrueNDE, TrueNIE, TrueMP, t(beta_true), t(theta_true),
  TE_target = scenario_grid$TE_target, TrueTE = TrueTE)
parameter_sets_BB <- data.frame(
  scenario_grid, Effect_scale = 'log-OR',
  TrueTE = TrueTE, TrueNDE = TrueNDE, TrueNIE = TrueNIE, TrueMP = TrueMP,
  TrueNDE_scale = TrueNDE_scale, TrueNIE_scale = TrueNIE_scale,
  t(beta_true), t(theta_true), u = u, x1 = x1, x2 = x2,
  check.names = FALSE
)
print(parameter_sets_BB)

data_folder <- './Sec4.Simulation/Simulation_data/04.BB_data_TE/'
result_folder <- './Sec4.Simulation/Simulation_result/04.BB_result_TE/'
dir.create(data_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)
write.csv(parameter_sets_BB, paste0(result_folder, 'True_parameter_sets_BB_TE.csv'), row.names = FALSE)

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
      source("./functions/04.BB_functions.R")
      NULL
    })
  }, error=function(e) {
    parallel::stopCluster(main_cluster)
    main_cluster <<- NULL
    stop("Main cluster initialization failed: ", conditionMessage(e))
  })
}

set.seed(2025)
for (i in seq_len(n_scenarios)) {
  for (N in N_values) {
    theta_sim <- theta_true[, i]
    beta_sim  <- beta_true[, i]
    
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
      Dat <- Surv.sim.bb(N, beta = beta_sim, theta = theta_sim)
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
      CASE.separation_med[m] <- FAST_has_separation(med_formula, data, "mediator", .fast_med)
      CASE.separation_out[m] <- FAST_has_separation(out_formula, data, "outcome", .fast_out)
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
      beta <- c(beta[1], beta[2], beta[3], beta[length(beta)], beta[4:(length(beta) - 1)])
      sig_beta <- vcov(Outcome)  # Var-Cov of beta
      
      # --------------------------------------------------------
      # Joint Covariance–Variance Matrix of (beta, theta)
      # --------------------------------------------------------
      COV <- VAR.C(beta = beta, th = th, u = u, sig.beta = sig_beta, sig.th = sig_theta)

      # Leading coefficient-induced bias, identical to the shared worker path.
      b_eta <- FAST_joint_bias_coefficient(
        case_name = "BB", outcome_fit = Outcome, mediator_fit = Med,
        beta = beta, th = th,
        outcome_design = .fast_out, mediator_design = .fast_med,
        outcome_cov = sig_beta, mediator_cov = sig_theta)
      
      # --------------------------------------------------------
      # Estimation (Ordinary + Bias-Corrected)
      # --------------------------------------------------------
      CASE.CMA <- BCA.bb(beta = beta, th = th, u = u, x1 = x1, x2 = x2, COV = COV, b_eta = b_eta, n = nrow(data))
      CASE.NIE[m]      <- CASE.CMA$NIE
      CASE.NIE_BC1[m]  <- CASE.CMA$NIE_BC1
      CASE.NIE_BC2[m]  <- CASE.CMA$NIE_BC2
      CASE.NDE[m]      <- CASE.CMA$NDE
      CASE.NDE_BC1[m]  <- CASE.CMA$NDE_BC1
      CASE.NDE_BC2[m]  <- CASE.CMA$NDE_BC2
      CASE.MP[m]       <- CASE.CMA$MP
      CASE.MP_BC1[m]  <- CASE.CMA$MP_BC1
      CASE.MP_BC2[m]  <- CASE.CMA$MP_BC2
      
      if (m %% 100L == 0L || m == M) print(paste0("End ", i, " / ", N, " / ", m, " / ", M))
    }
    } else {
    # [PERFORMANCE] Main simulation: original draws on parent, deterministic fits on workers.
    for (.start in seq.int(1L, M, by = main_batch_size)) {
      .ids <- seq.int(.start, min(M, .start + main_batch_size - 1L))
      # Unchanged Surv.sim call and RNG order relative to original for(m in 1:M).
      .datasets <- lapply(.ids, function(.m) Surv.sim.bb(N, beta = beta_sim, theta = theta_sim))
      .parts <- split(seq_along(.datasets), rep(seq_len(length(main_cluster)), length.out=length(.datasets)))
      .tasks <- lapply(.parts, function(.idx) .datasets[.idx])
      .res_by_worker <- parallel::parLapply(
        main_cluster, .tasks, FAST_main_batch, case_name="BB", u=u, x1=x1, x2=x2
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
      Scenario = i, Case = scenario_grid$Case[i], TE_index = scenario_grid$TE_index[i],
      N = N, TE_target = scenario_grid$TE_target[i], TrueTE = TrueTE[i], Total = M,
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
    assign(paste0("LIST_BB_i", i, "_N", N),
           data.frame(NDE      = CASE.NDE,
                      NDE_BC1  = CASE.NDE_BC1,
                      NDE_BC2  = CASE.NDE_BC2,
                      NIE      = CASE.NIE,
                      NIE_BC1  = CASE.NIE_BC1,
                      NIE_BC2  = CASE.NIE_BC2,
                      MP       = CASE.MP,
                      MP_BC1  = CASE.MP_BC1,
                      MP_BC2  = CASE.MP_BC2,
                      Scenario = i, Case = scenario_grid$Case[i],
        TE_index = scenario_grid$TE_index[i], TE_target = scenario_grid$TE_target[i],
        TrueTE = TrueTE[i], rep_id = seq_len(M),
                      separation_mediator = CASE.separation_med,
                      separation_outcome = CASE.separation_out,
                      separation_any = CASE.separation_med | CASE.separation_out))
    write.csv(
      get(paste0("LIST_BB_i", i, "_N", N)),
      paste0(
        "./Sec4.Simulation/Simulation_data/04.BB_data_TE/",
        paste0("LIST_BB_i", i, "_N", N), "_TE.csv"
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
  "./Sec4.Simulation/Simulation_data/04.BB_data_TE/BB_separation_summary_TE.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 3) Read saved replications and summarize MP
# ------------------------------------------------------------
i_values <- seq_len(n_scenarios)
BB_data_list <- list()
for (i in i_values) {
  for (N in N_values) {
    var_name <- paste0('LIST_BB_i', i, '_N', N)
    BB_data_list[[var_name]] <- read.csv(paste0(data_folder, var_name, '_TE.csv'))
  }
}
alpha_trim_values <- function(x, alpha) {
  x <- x[!is.na(x)]
  k <- floor(alpha * length(x))
  if (k == 0) return(x)
  sort(x)[seq.int(k + 1, length(x) - k)]
}

result_MP <- data.frame(
  Case = 0, N = 0, TrueMP = 0,
  Est   = 0, Var = 0, Bias = 0, RBias = 0,
  Est1 = 0, Var1 = 0, Bias1 = 0, RBias1 = 0, 
  Est2 = 0, Var2 = 0, Bias2 = 0, RBias2 = 0
)

# In this unchanged helper the temporary Case column stores Scenario i.
# It is renamed to Scenario before the true original Case is joined below.
Simulation_summary_BB <- function(df, i, N, alpha = 0) {
  
  #### MP
  MP <- alpha_trim_values(df$MP, alpha)
  Est_MP     <- mean(MP, na.rm = TRUE)
  Var10_MP   <- 10 * var(MP, na.rm = TRUE)
  Bias_MP    <- Est_MP - true_value_BB[i, "TrueMP"]
  Rbias100_MP <- 100 * (Est_MP - true_value_BB[i, "TrueMP"]) / true_value_BB[i, "TrueMP"]
  
  
  MP_BC1 <- alpha_trim_values(df$MP_BC1, alpha)
  Est_MP_BC1   <- mean(MP_BC1, na.rm = TRUE)
  Var10_MP_BC1 <- 10 * var(MP_BC1, na.rm = TRUE)
  Bias_MP_BC1  <- Est_MP_BC1 - true_value_BB[i, "TrueMP"]
  Rbias100_MP_BC1 <- 100 * (Est_MP_BC1 - true_value_BB[i, "TrueMP"]) / true_value_BB[i, "TrueMP"]
  
  
  MP_BC2 <- alpha_trim_values(df$MP_BC2, alpha)
  Est_MP_BC2   <- mean(MP_BC2, na.rm = TRUE)
  Var10_MP_BC2 <- 10 * var(MP_BC2, na.rm = TRUE)
  Bias_MP_BC2  <- Est_MP_BC2 - true_value_BB[i, "TrueMP"]
  Rbias100_MP_BC2 <- 100 * (Est_MP_BC2 - true_value_BB[i, "TrueMP"]) / true_value_BB[i, "TrueMP"]
  
  result_MP <- data.frame(
    Case = i, N = N,
    TrueMP = t(true_value_BB[i, c(3)]),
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
  
  return(list(result_MP))
}

final_list_overall <- list(result_MP)
final_list_trimmed <- list(result_MP)
result_BB_separation_counts <- NULL
result_BB_trimming_counts <- NULL
for (i in i_values) {
  for (N in N_values) {
    df <- BB_data_list[[paste0('LIST_BB_i', i, '_N', N)]]
    temp_overall <- Simulation_summary_BB(df, i, N, alpha = 0)
    temp_trimmed <- Simulation_summary_BB(df, i, N, alpha = alpha_trim)
    final_list_overall[[1]] <- rbind(final_list_overall[[1]], temp_overall[[1]])
    final_list_trimmed[[1]] <- rbind(final_list_trimmed[[1]], temp_trimmed[[1]])

    separation_counts <- data.frame(
      Scenario = i, Case = scenario_grid$Case[i], TE_index = scenario_grid$TE_index[i],
      N = N, TE_target = scenario_grid$TE_target[i], TrueTE = TrueTE[i], N_total = nrow(df),
      N_separation_mediator = sum(df$separation_mediator),
      N_separation_outcome = sum(df$separation_outcome),
      N_separation_both = sum(df$separation_mediator & df$separation_outcome),
      N_separation = sum(df$separation_any),
      Separation_pct = 100 * mean(df$separation_any)
    )
    result_BB_separation_counts <- rbind(result_BB_separation_counts, separation_counts)
    trimming_counts <- data.frame(
      Scenario = i, Case = scenario_grid$Case[i], TE_index = scenario_grid$TE_index[i],
      N = N, TE_target = scenario_grid$TE_target[i], TrueTE = TrueTE[i], N_total = nrow(df), Alpha = alpha_trim,
      N_trimmed_MP = 2 * floor(alpha_trim * sum(!is.na(df$MP))),
      N_trimmed_MP_BC1 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC1))),
      N_trimmed_MP_BC2 = 2 * floor(alpha_trim * sum(!is.na(df$MP_BC2)))
    )
    result_BB_trimming_counts <- rbind(result_BB_trimming_counts, trimming_counts)
  }
}

# Preserve the original Method labels and summary columns; report Ordinary/BC1/BC2.
result_MP_BB_overall <- make_csvfile(final_list_overall[[1]]) %>%
  filter(Method %in% c('Est', 'Est1', 'Est2')) %>% rename(Scenario = Case)
result_MP_BB_trimmed <- make_csvfile(final_list_trimmed[[1]]) %>%
  filter(Method %in% c('Est', 'Est1', 'Est2')) %>% rename(Scenario = Case)
truth_columns <- parameter_sets_BB[, c('Scenario','Case','TE_index','TE_target',
  'TrueTE','TrueNDE','TrueNIE','TrueMP','Effect_scale')]
result_MP_BB_overall <- left_join(result_MP_BB_overall, truth_columns, by = 'Scenario') %>%
  arrange(Case, N, TE_index, Method) %>%
  dplyr::select(Case, N, Method, Est, Var, Bias, RBias, Scenario, everything())
result_MP_BB_trimmed <- left_join(result_MP_BB_trimmed, truth_columns, by = 'Scenario') %>%
  arrange(Case, N, TE_index, Method) %>%
  dplyr::select(Case, N, Method, Est, Var, Bias, RBias, Scenario, everything())

write.csv(result_MP_BB_overall, paste0(result_folder, 'Simul_result_BB_MP_overall_TE.csv'), row.names = FALSE)
write.csv(result_MP_BB_trimmed, paste0(result_folder, 'Simul_result_BB_MP_trimmed_TE.csv'), row.names = FALSE)
write.csv(result_BB_separation_counts, paste0(result_folder, 'Simul_result_BB_separation_counts_TE.csv'), row.names = FALSE)
write.csv(result_BB_trimming_counts, paste0(result_folder, 'Simul_result_BB_trimming_counts_TE.csv'), row.names = FALSE)

# ------------------------------------------------------------
# 4) 3 x 3 figure: rows=main Case, columns=sample size
# ------------------------------------------------------------
TE_values_plot <- c(0.10, 0.20, 0.30, 0.40, 0.55, 0.70, 0.85, 1.00, 1.15)
method_labels <- c(Est = 'Ordinary', Est1 = 'BC1', Est2 = 'BC2')
# plot_MP_RBias_BB <- function(results, summary_name) {
#   results <- results %>% filter(Method %in% names(method_labels),
#                                 round(TrueTE, 2) %in% TE_values_plot)
#   results$Estimator <- factor(method_labels[as.character(results$Method)],
#                               levels = c('Ordinary', 'BC1', 'BC2'))
#   results$Case <- factor(results$Case, levels = case_values,
#                          labels = sprintf('Case %d\nTrue MP = %.3f', case_values, base_MP[case_values]))
#   results$N <- factor(results$N, levels = N_values, labels = paste0('n = ', N_values))
#   results$RBias_plot <- pmin(abs(results$RBias), 25)
#   ggplot(results, aes(x = TrueTE, y = RBias_plot, color = Estimator,
#                       shape = Estimator, linetype = Estimator, group = Estimator)) +
#     geom_hline(yintercept = 0, color = 'grey45', linetype = 'dashed', linewidth = 0.4) +
#     geom_line(linewidth = 0.9) +
#     geom_point(size = 2.8) +
#     facet_grid(Case ~ N) +
#     scale_x_continuous(breaks = TE_values_plot,
#                        labels = sprintf('%.2f', TE_values_plot)) +
#     scale_y_continuous(transform = scales::pseudo_log_trans(sigma = 10),
#                        breaks = c(0, 1, 2, 3, 4, 10, 15, 20, 25), labels = expression(0, 1, 2, 3, 4, 10, 15, 20, "" >= 25),
#                        limits = c(0, 25), expand = expansion(mult = 0.08)) +
#     scale_color_manual(values = c(Ordinary = '#333333', BC1 = '#0072B2', BC2 = '#D55E00'), drop = FALSE) +
#     scale_shape_manual(values = c(Ordinary = 16, BC1 = 17, BC2 = 15), drop = FALSE) +
#     scale_linetype_manual(values = c(Ordinary = 'solid', BC1 = 'dashed', BC2 = 'dotted'), drop = FALSE) +
#     labs(x = 'True log-TE = log(True NDE) + log(True NIE)',
#          y = 'Absolute relative bias of MP (%)',
#          # title = 'BB: MP absolute relative bias according to the range of true total effect',
#          # subtitle = summary_name,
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
# }
plot_MP_RBias_BB <- function(results, summary_name) {
  results <- results %>%
    filter(
      Method %in% names(method_labels),
      round(TrueTE, 2) %in% TE_values_plot
    )
  results$Estimator <- factor(
    method_labels[as.character(results$Method)],
    levels = c('Ordinary', 'BC1', 'BC2')
  )
  results$Case <- factor(
    results$Case,
    levels = case_values,
    labels = sprintf(
      'Case %d\nTrue MP = %.3f', case_values, base_MP[case_values]
    )
  )
  results$N <- factor(
    results$N, levels = N_values, labels = paste0('n = ', N_values)
  )
  results$RBias_plot <- pmin(abs(results$RBias), 50)
  
  ggplot(
    results,
    aes(
      x = TrueTE, y = RBias_plot,
      color = Estimator, shape = Estimator,
      linetype = Estimator, group = Estimator
    )
  ) +
    geom_hline(
      yintercept = 0, color = 'grey45',
      linetype = 'dashed', linewidth = 0.4
    ) +
    geom_line() +
    geom_point(size = 2.8) +
    facet_grid(Case ~ N) +
    scale_x_continuous(
      breaks = TE_values_plot, labels = sprintf('%.2f', TE_values_plot)
    ) +
    scale_y_continuous(
      transform = scales::pseudo_log_trans(sigma = 10),
      breaks = c(0, 5, 10, 25, 50),
      labels = expression(0, 5, 10, 25, "" >= 50),
      limits = c(0, 50),
      expand = expansion(mult = 0.08)
    ) +
    labs(
      x = 'True log-TE = log(True NDE) + log(True NIE)',
      y = 'Absolute relative bias of MP (%)',
      color = NULL, shape = NULL, linetype = NULL
    ) +
    # scale_color_manual(
    #   values = c(Ordinary = 'black', BC1 = '#00BA38', BC2 = '#619CFF')
    # ) +
    theme_bw(base_size = 16) +
    theme(
      legend.position = 'bottom',
      legend.text = element_text(size = 15),
      
      axis.title = element_text(size = 17),
      axis.text.x = element_text(
        size = 14, color = 'black', angle = 45, hjust = 1
      ),
      axis.text.y = element_text(size = 14, color = 'black'),
      
      strip.text = element_text(size = 14),
      strip.text.y = element_text(angle = -90),
      strip.background = element_blank(),
      plot.title = element_text(size = 16)
    )
}
plot_MP_BB_overall <- plot_MP_RBias_BB(result_MP_BB_overall, 'Overall');print(plot_MP_BB_overall)
plot_MP_BB_trimmed <- plot_MP_RBias_BB(result_MP_BB_trimmed,
  sprintf('Trimmed (%.1f%% from each tail)', 100 * alpha_trim))
ggsave(paste0(result_folder, 'BB_MP_RBias_overall_TE.png'), plot_MP_BB_overall,
       width = 13, height = 9, dpi = 300)
ggsave(paste0(result_folder, 'BB_MP_RBias_overall_TE.pdf'), plot_MP_BB_overall,
       width = 13, height = 9)
ggsave(paste0(result_folder, 'BB_MP_RBias_trimmed_TE.png'), plot_MP_BB_trimmed,
       width = 13, height = 9, dpi = 300)
ggsave(paste0(result_folder, 'BB_MP_RBias_trimmed_TE.pdf'), plot_MP_BB_trimmed,
       width = 13, height = 9)
print(result_MP_BB_overall)
print(result_MP_BB_trimmed)
print(result_BB_separation_counts)
print(result_BB_trimming_counts)
print(plot_MP_BB_overall)
print(plot_MP_BB_trimmed)
