library(RTMB)
library(mvtnorm)
library(openxlsx)

# Устанавливает рабочий каталог в папку, где лежит запускаемый скрипт.
set_wd_to_script_dir <- function(verbose = TRUE) {
  script_path <- NULL
  
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    script_path <- rstudioapi::getActiveDocumentContext()$path
  }
  
  if (is.null(script_path) || !nzchar(script_path)) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0) {
      script_path <- sub("^--file=", "", file_arg)
    }
  }
  
  if (is.null(script_path) || !nzchar(script_path)) {
    if (verbose) {
      warning("Не удалось определить путь к скрипту. ",
              "Рабочий каталог остаётся: ", getwd())
    }
    return(invisible(getwd()))
  }
  
  script_dir <- dirname(normalizePath(script_path))
  setwd(script_dir)
  
  if (verbose) {
    cat("Рабочий каталог установлен:", script_dir, "\n")
  }
  
  invisible(script_dir)
}

# Создаёт папку запуска с таймстампом и все подпапки для артефактов.
create_output_dir <- function(base_dir = getwd(), prefix = "output_", verbose = TRUE) {
  
  run_timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
  output_root   <- file.path(base_dir, paste0(prefix, run_timestamp))
  
  if (dir.exists(output_root)) {
    i <- 1
    repeat {
      candidate <- paste0(output_root, "_", i)
      if (!dir.exists(candidate)) {
        output_root <- candidate
        break
      }
      i <- i + 1
    }
  }
  
  logs_dir <- file.path(output_root, "logs")
  raw_dir  <- file.path(output_root, "simulation_raw")
  
  dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
  dir.create(logs_dir,    showWarnings = FALSE)
  dir.create(raw_dir,     showWarnings = FALSE)
  
  paths <- list(
    root          = output_root,
    logs_dir      = logs_dir,
    raw_dir       = raw_dir,
    summary_xlsx  = file.path(output_root, "simulation_summary.xlsx"),
    detailed_xlsx = file.path(output_root, "simulation_detailed_results.xlsx"),
    log_file_path = file.path(logs_dir,    "MyLog.txt")
  )
  
  if (verbose) {
    cat("Папка запуска создана:", output_root, "\n")
  }
  
  invisible(paths)
}

# =============================================
# COVARIANCE MATRIX HELPERS
# =============================================
# Parameter order:
# c_lam, r_lam, u_lam, a_lam, cr_lam, cu_lam, ca_lam,
# ru_lam, ra_lam, ua_lam.
# The diagonal of L is exp(lambda[1:4]); off-diagonal entries are free.
build_R <- function(lambda) {
  stopifnot(length(lambda) == 10L)
  L <- matrix(0, 4, 4)
  diag(L) <- exp(lambda[1:4])
  L[2, 1] <- lambda[5]   # cr_lam
  L[3, 1] <- lambda[6]   # cu_lam
  L[4, 1] <- lambda[7]   # ca_lam
  L[3, 2] <- lambda[8]   # ru_lam
  L[4, 2] <- lambda[9]   # ra_lam
  L[4, 3] <- lambda[10]  # ua_lam
  R <- L %*% t(L)
  list(L = L, R = R)
}

# The true covariance matrix used both to generate data and to evaluate estimates.
# Задаётся через дисперсии и корреляции:
#   R11=0.5, R22=0.35, R33=0.2, R44=0.2
#   r12=0.2, r13=0.1, r23=0.1, r34=0.3, r14=r24=0
#   R_ij = r_ij * sqrt(R_ii) * sqrt(R_jj)
get_true_R <- function() {
  d <- c(0.50, 0.35, 0.20, 0.20)          # диагональ (дисперсии)
  s <- sqrt(d)
  corr <- matrix(
    c(
      1.0, 0.2, 0.1, 0.0,
      0.2, 1.0, 0.1, 0.0,
      0.1, 0.1, 1.0, 0.3,
      0.0, 0.0, 0.3, 1.0
    ),
    nrow = 4, byrow = TRUE
  )
  R <- corr * outer(s, s)
  dimnames(R) <- list(c("c", "r", "u", "a"), c("c", "r", "u", "a"))
  R
}

extract_covariances <- function(R) {
  c(
    r_cc = R[1, 1],
    r_rr = R[2, 2],
    r_uu = R[3, 3],
    r_aa = R[4, 4],
    r_cr = R[1, 2],
    r_cu = R[1, 3],
    r_ca = R[1, 4],
    r_ru = R[2, 3],
    r_ra = R[2, 4],
    r_ua = R[3, 4]
  )
}

covariance_names <- names(extract_covariances(get_true_R()))
lambda_names <- c("c_lam", "r_lam", "u_lam", "a_lam",
                  "cr_lam", "cu_lam", "ca_lam", "ru_lam", "ra_lam", "ua_lam")

# Delta-method standard errors for the 10 unique elements r_ij of R.
# V_fixed should be the estimated covariance matrix of the fixed effects (mu and lambda).
covariance_delta_se <- function(lambda_hat, V_fixed) {
  out <- setNames(rep(NA_real_, length(covariance_names)), covariance_names)
  if (is.null(V_fixed) || is.null(rownames(V_fixed)) || is.null(colnames(V_fixed))) return(out)
  if (!all(lambda_names %in% rownames(V_fixed)) || !all(lambda_names %in% colnames(V_fixed))) return(out)
  
  V_lambda <- V_fixed[lambda_names, lambda_names, drop = FALSE]
  if (any(!is.finite(V_lambda))) return(out)
  
  f <- function(x) extract_covariances(build_R(x)$R)
  J <- matrix(NA_real_, nrow = length(covariance_names), ncol = length(lambda_names),
              dimnames = list(covariance_names, lambda_names))
  for (j in seq_along(lambda_names)) {
    h <- 1e-6 * max(1, abs(lambda_hat[j]))
    x_plus <- lambda_hat
    x_minus <- lambda_hat
    x_plus[j] <- x_plus[j] + h
    x_minus[j] <- x_minus[j] - h
    J[, j] <- (f(x_plus) - f(x_minus)) / (2 * h)
  }
  V_sigma <- J %*% V_lambda %*% t(J)
  variances <- diag(V_sigma)
  variances[variances < 0 & variances > -1e-10] <- 0
  out[] <- ifelse(variances >= 0, sqrt(variances), NA_real_)
  out
}

# =============================================
# ФАЗА 1: ФУНКЦИИ ДЛЯ ЗАПУСКА СИМУЛЯЦИЙ
# =============================================

# Функция для проверки согласованности (stability) фиттингов.
check_fit_consistency <- function(fit_results,  require_convergence = TRUE,  require_no_na= TRUE, require_no_PdHess_RTMB_warning = TRUE) {
  
  eligible <- sapply(fit_results, function(x) {
    ok <- TRUE
    if (require_convergence)            ok <- ok && isTRUE(x$convergence_code == 0)
    if (require_no_na)                  ok <- ok && isTRUE(!x$has_na_se)
    if (require_no_PdHess_RTMB_warning) ok <- ok && isTRUE(!x$had_pdHess_RTMB_warning)
    ok
  })
  
  idx <- which(eligible)
  if (length(idx) < 2) return(FALSE)
  
  param_names <- c(
    "c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
    "c_lam_est", "r_lam_est", "u_lam_est", "a_lam_est",
    "cr_lam_est", "cu_lam_est", "ca_lam_est",
    "ru_lam_est", "ra_lam_est", "ua_lam_est"
  )
  
  for (i in seq_along(idx)[-length(idx)]) {
    for (j in (i + 1):length(idx)) {
      a <- fit_results[[idx[i]]]
      b <- fit_results[[idx[j]]]
      
      obj_match <- isTRUE(round(a$objective_value, 2) == round(b$objective_value, 2))
      if (!obj_match) next
      
      params_match <- all(sapply(param_names, function(p) {
        isTRUE(round(a[[p]], 2) == round(b[[p]], 2))
      }))
      
      if (params_match) return(TRUE)
    }
  }
  return(FALSE)
}

# Функция для одной симуляции (с n_fits_per_sim фиттингами)
run_simulation <- function(sim_id, N_people, N_questions, n_fits_per_sim) {
  
  # Истинные параметры
  mu_true <- c(0.50, 0.40, 0.25, 0.15)
  
  # Используем заданную истинную ковариационную матрицу напрямую.
  R_true <- get_true_R()
  
  # Генерация данных
  sample <- rmvnorm(n = N_people, mean = mu_true, sigma = R_true)
  normalized_sample <- pnorm(sample)
  
  c <- normalized_sample[, 1]
  r <- normalized_sample[, 2]
  u <- normalized_sample[, 3]
  a <- normalized_sample[, 4]
  
  c11 <- c * r
  c14 <- c * (1 - r) + (1 - c) * (1 - u) * (1 - u)
  c12 <- (1 - c) * u * u
  c13 <- 2 * (1 - c) * u * (1 - u)
  c21 <- a
  c22 <- 1 - a
  
  if (N_questions == 25) {
    n_P <- 20
    n_S <- 5
  } else if (N_questions == 75) {
    n_P <- 60
    n_S <- 15
  } else if (N_questions == 125) {
    n_P <- 100
    n_S <- 25
  } else {
    n_P <- round(0.8 * N_questions)
    n_S <- round(0.2 * N_questions)
  }
  
  vec_dfP <- list()
  vec_dfS <- list()
  
  for (i in 1:N_people) {
    tek_realization_P <- rmultinom(1, size = n_P, prob = c(c11[i], c12[i], c13[i], c14[i]))
    tek_realization_S <- rmultinom(1, size = n_S, prob = c(c21[i], c22[i]))
    vec_dfP[[i]] <- c(tek_realization_P)
    vec_dfS[[i]] <- c(tek_realization_S)
  }
  
  dfP <- do.call(rbind, vec_dfP)
  dfP <- as.matrix(as.data.frame(dfP, stringsAsFactors = FALSE))
  dfS <- do.call(rbind, vec_dfS)
  dfS <- as.matrix(as.data.frame(dfS, stringsAsFactors = FALSE))
  
  dlist <- list(data1 = dfP, data2 = dfS)
  nsubj <- nrow(dfP)
  
  # Функция правдоподобия с полной ковариационной матрицей через Холецкого
  fmulti <- function(parms) {
    getAll(dlist, parms, warn = FALSE)
    
    lambda <- c(c_lam, r_lam, u_lam, a_lam,
                cr_lam, cu_lam, ca_lam,
                ru_lam, ra_lam, ua_lam)
    RL <- build_R(lambda)
    R <- RL$R
    mu <- c(c_mu, r_mu, u_mu, a_mu)
    z_mat <- cbind(c_u, r_u, u_u, a_u)
    nll <- -sum(RTMB::dmvnorm(z_mat, mu = mu, Sigma = R, log = TRUE))
    
    cc <- pnorm(c_u)
    rr <- pnorm(r_u)
    uu <- pnorm(u_u)
    aa <- pnorm(a_u)
    
    p11 <- cc * rr
    p14 <- cc * (1 - rr) + (1 - cc) * (1 - uu) * (1 - uu)
    p12 <- (1 - cc) * uu * uu
    p13 <- 2 * (1 - cc) * uu * (1 - uu)
    p21 <- aa
    p22 <- 1 - aa
    
    for (i in 1:nrow(data1)) {
      nll <- nll - dmultinom(data1[i, ], prob = c(p11[i], p12[i], p13[i], p14[i]), log = TRUE)
      nll <- nll - dmultinom(data2[i, ], prob = c(p21[i], p22[i]), log = TRUE)
    }
    nll
  }
  
  # Функция для одного фиттинга со случайными стартовыми значениями
  run_single_fit <- function(fit_id, mu_ref) {
    start_c_mu  <- runif(1, 0, 1)
    start_r_mu  <- runif(1, 0, 1)
    start_u_mu  <- runif(1, 0, 1)
    start_a_mu  <- runif(1, 0, 1)
    start_c_lam <- log(runif(1, 0.1, 1.5))
    start_r_lam <- log(runif(1, 0.1, 1.5))
    start_u_lam <- log(runif(1, 0.1, 1.5))
    start_a_lam <- log(runif(1, 0.1, 1.5))
    start_cr_lam <- runif(1, -0.3, 0.3)
    start_cu_lam <- runif(1, -0.3, 0.3)
    start_ca_lam <- runif(1, -0.3, 0.3)
    start_ru_lam <- runif(1, -0.3, 0.3)
    start_ra_lam <- runif(1, -0.3, 0.3)
    start_ua_lam <- runif(1, -0.3, 0.3)
    
    parameters <- list(
      c_mu = start_c_mu, r_mu = start_r_mu, u_mu = start_u_mu, a_mu = start_a_mu,
      c_lam = start_c_lam, r_lam = start_r_lam, u_lam = start_u_lam, a_lam = start_a_lam,
      cr_lam = start_cr_lam, cu_lam = start_cu_lam, ca_lam = start_ca_lam,
      ru_lam = start_ru_lam, ra_lam = start_ra_lam, ua_lam = start_ua_lam,
      c_u = rep(0, nsubj), r_u = rep(0, nsubj),
      u_u = rep(0, nsubj), a_u = rep(0, nsubj)
    )
    
    param_names <- c(
      "c_mu", "r_mu", "u_mu", "a_mu",
      "c_lam", "r_lam", "u_lam", "a_lam",
      "cr_lam", "cu_lam", "ca_lam",
      "ru_lam", "ra_lam", "ua_lam"
    )
    
    result <- data.frame(
      fit_id = fit_id,
      success = FALSE,
      convergence_code = 1L,
      had_pdHess_RTMB_warning = TRUE,
      has_na_se = TRUE,
      objective_value = Inf,
      stringsAsFactors = FALSE
    )
    
    for (p in param_names) {
      result[[paste0(p, "_est")]] <- NA_real_
      result[[paste0(p, "_se")]]  <- NA_real_
    }
    for (p in covariance_names) {
      result[[paste0(p, "_est")]] <- NA_real_
      result[[paste0(p, "_se")]] <- NA_real_
      result[[paste0(p, "_ci_lower")]] <- NA_real_
      result[[paste0(p, "_ci_upper")]] <- NA_real_
      result[[paste0(p, "_in_ci")]] <- FALSE
    }
    result$c_mu_in_ci <- FALSE
    result$r_mu_in_ci <- FALSE
    result$u_mu_in_ci <- FALSE
    result$a_mu_in_ci <- FALSE
    
    result$start_c_mu  <- start_c_mu
    result$start_r_mu  <- start_r_mu
    result$start_u_mu  <- start_u_mu
    result$start_a_mu  <- start_a_mu
    result$start_c_lam <- start_c_lam
    result$start_r_lam <- start_r_lam
    result$start_u_lam <- start_u_lam
    result$start_a_lam <- start_a_lam
    result$start_cr_lam <- start_cr_lam
    result$start_cu_lam <- start_cu_lam
    result$start_ca_lam <- start_ca_lam
    result$start_ru_lam <- start_ru_lam
    result$start_ra_lam <- start_ra_lam
    result$start_ua_lam <- start_ua_lam
    
    log_file <- file(log_file_path, open = "wt")
    sink(log_file, type = "output")
    sink(log_file, type = "message")
    tryCatch({
      obj <- MakeADFun(fmulti, parameters,
                       random = c("c_u", "r_u", "u_u", "a_u"),
                       silent = TRUE)
      opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(trace = 0))
      
      result$convergence_code <- opt$convergence
      result$objective_value  <- opt$objective
      
      sdr <- sdreport(obj)
      summary_sdr <- summary(sdr)
      
      result$had_pdHess_RTMB_warning <- !isTRUE(sdr$pdHess)
      
      est_vec <- setNames(rep(NA_real_, length(param_names)), param_names)
      se_vec  <- setNames(rep(NA_real_, length(param_names)), param_names)
      
      for (p in param_names) {
        row_idx <- which(rownames(summary_sdr) == p)
        if (length(row_idx) > 0) {
          est_vec[p] <- as.numeric(summary_sdr[row_idx[1], "Estimate"])
          se_vec[p]  <- as.numeric(summary_sdr[row_idx[1], "Std. Error"])
        }
      }
      
      has_na_se <- any(is.na(se_vec))
      result$has_na_se <- has_na_se
      
      if (!result$had_pdHess_RTMB_warning && opt$convergence == 0 && !has_na_se) {
        result$success <- TRUE
      }
      
      for (p in param_names) {
        result[[paste0(p, "_est")]] <- est_vec[p]
        result[[paste0(p, "_se")]]  <- se_vec[p]
      }
      
      # Transform fitted Cholesky parameters into the random-effects covariance matrix R.
      lambda_hat <- unname(est_vec[lambda_names])
      names(lambda_hat) <- lambda_names
      if (all(is.finite(lambda_hat))) {
        R_hat <- build_R(lambda_hat)$R
        cov_hat <- extract_covariances(R_hat)
        V_fixed <- tryCatch(sdr$cov.fixed, error = function(e) NULL)
        cov_se <- covariance_delta_se(lambda_hat, V_fixed)
        for (p in covariance_names) {
          result[[paste0(p, "_est")]] <- unname(cov_hat[p])
          result[[paste0(p, "_se")]] <- unname(cov_se[p])
          result[[paste0(p, "_ci_lower")]] <- unname(cov_hat[p] - 1.96 * cov_se[p])
          result[[paste0(p, "_ci_upper")]] <- unname(cov_hat[p] + 1.96 * cov_se[p])
          tv <- extract_covariances(get_true_R())[p]
          result[[paste0(p, "_in_ci")]] <- if (is.finite(cov_se[p])) {
            tv >= result[[paste0(p, "_ci_lower")]] && tv <= result[[paste0(p, "_ci_upper")]]
          } else {
            NA
          }
        }
      }
      
      c_mu_ci_lower <- est_vec["c_mu"] - 1.96 * se_vec["c_mu"]
      c_mu_ci_upper <- est_vec["c_mu"] + 1.96 * se_vec["c_mu"]
      r_mu_ci_lower <- est_vec["r_mu"] - 1.96 * se_vec["r_mu"]
      r_mu_ci_upper <- est_vec["r_mu"] + 1.96 * se_vec["r_mu"]
      u_mu_ci_lower <- est_vec["u_mu"] - 1.96 * se_vec["u_mu"]
      u_mu_ci_upper <- est_vec["u_mu"] + 1.96 * se_vec["u_mu"]
      a_mu_ci_lower <- est_vec["a_mu"] - 1.96 * se_vec["a_mu"]
      a_mu_ci_upper <- est_vec["a_mu"] + 1.96 * se_vec["a_mu"]
      
      result$c_mu_in_ci <- (mu_ref[1] >= c_mu_ci_lower & mu_ref[1] <= c_mu_ci_upper)
      result$r_mu_in_ci <- (mu_ref[2] >= r_mu_ci_lower & mu_ref[2] <= r_mu_ci_upper)
      result$u_mu_in_ci <- (mu_ref[3] >= u_mu_ci_lower & mu_ref[3] <= u_mu_ci_upper)
      result$a_mu_in_ci <- (mu_ref[4] >= a_mu_ci_lower & mu_ref[4] <= a_mu_ci_upper)
      
    }, error = function(e) {
      # Оставляем значения по умолчанию
    })
    sink(type = "message")
    sink(type = "output")
    close(log_file)
    return(result)
  }
  
  fit_results <- list()
  for (fit_id in 1:n_fits_per_sim) {
    fit_results[[fit_id]] <- run_single_fit(fit_id, mu_true)
  }
  
  all_fits_df <- do.call(rbind, fit_results)
  
  all_fits_df$sim_id <- sim_id
  all_fits_df$N_people <- N_people
  all_fits_df$N_questions <- N_questions
  
  return(all_fits_df)
}

# Функция для запуска и сохранения симуляций в файлы
run_and_save_simulations <- function(N_people_values, N_questions_values, n_simulations_per_combo, n_fits_per_sim, output_dir) {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  combinations <- expand.grid(
    N_people = N_people_values,
    N_questions = N_questions_values
  )
  
  all_results <- list()
  
  for (i in 1:nrow(combinations)) {
    N_people <- combinations$N_people[i]
    N_questions <- combinations$N_questions[i]
    
    cat("\n========================================\n")
    cat("Запуск для N_people =", N_people, ", N_questions =", N_questions, "\n")
    cat("========================================\n")
    
    results_list <- vector("list", length = n_simulations_per_combo)
    
    pb <- txtProgressBar(min = 0, max = n_simulations_per_combo, style = 3)
    for (j in 1:n_simulations_per_combo) {
      setTxtProgressBar(pb, j)
      
      sim_id <- (i - 1) * n_simulations_per_combo + j
      
      results_list[[j]] <- run_simulation(sim_id, N_people, N_questions, n_fits_per_sim)
    }
    close(pb)
    
    combo_results <- do.call(rbind, results_list)
    
    filename <- paste0(output_dir, "/sim_N", N_people, "_Q", N_questions, ".rds")
    saveRDS(combo_results, file = filename)
    cat("\nСохранено в:", filename, "\n")
    
    all_results[[i]] <- combo_results
  }
  
  cat("\n========================================\n")
  cat("ВСЕ СИМУЛЯЦИИ СОХРАНЕНЫ\n")
  cat("========================================\n")
  cat("Файлы сохранены в директории:", output_dir, "\n")
  
  return(invisible(all_results))
}

# =============================================
# ФАЗА 2: ФУНКЦИИ ДЛЯ ОБРАБОТКИ РЕЗУЛЬТАТОВ
# =============================================

load_all_simulations <- function(input_dir = "simulation_raw") {
  if (!dir.exists(input_dir)) {
    stop("Директория не найдена: ", input_dir)
  }
  
  files <- list.files(input_dir, pattern = "\\.rds$", full.names = TRUE)
  
  if (length(files) == 0) {
    stop("Нет файлов .rds в директории: ", input_dir)
  }
  
  all_data <- list()
  for (file in files) {
    data <- readRDS(file)
    all_data[[file]] <- data
  }
  
  return(all_data)
}

# Функция для обработки загруженных результатов.
process_simulations <- function(sim_data_list, n_fits_per_sim, require_convergence = TRUE, require_stability   = TRUE, require_no_na       = TRUE, require_no_PdHess_RTMB_warning = TRUE) {
  
  all_fits <- do.call(rbind, sim_data_list)
  all_fits$combo <- paste0("N", all_fits$N_people, "_Q", all_fits$N_questions)
  
  unique_combos <- unique(all_fits[, c("N_people", "N_questions")])
  
  # Флаг eligible на уровне ФИТТИНГА (строка).
  # Включает проверку pdHess (по флагу require_no_PdHess_RTMB_warning).
  all_fits$fit_is_eligible <- (!isTRUE(require_convergence)            | all_fits$convergence_code == 0) &
    (!isTRUE(require_no_na)                  | !all_fits$has_na_se) &
    (!isTRUE(require_no_PdHess_RTMB_warning) | !all_fits$had_pdHess_RTMB_warning)
  
  # Флаг валидности на уровне СИМУЛЯЦИИ
  all_fits$sim_is_valid <- FALSE
  
  param_names <- c(
    "c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
    "c_lam_est", "r_lam_est", "u_lam_est", "a_lam_est",
    "cr_lam_est", "cu_lam_est", "ca_lam_est",
    "ru_lam_est", "ra_lam_est", "ua_lam_est"
  )
  
  for (i in 1:nrow(unique_combos)) {
    N_people    <- unique_combos$N_people[i]
    N_questions <- unique_combos$N_questions[i]
    
    combo_mask <- all_fits$N_people == N_people & all_fits$N_questions == N_questions
    combo_data <- all_fits[combo_mask, ]
    
    unique_sims <- unique(combo_data$sim_id)
    
    for (sim in unique_sims) {
      sim_mask <- combo_data$sim_id == sim
      sim_fits <- combo_data[sim_mask, ]
      
      fit_results <- list()
      for (fit_id in 1:n_fits_per_sim) {
        fit_mask <- sim_fits$fit_id == fit_id
        if (any(fit_mask)) {
          fit_row <- sim_fits[fit_mask, ]
          fr <- as.list(fit_row)
          fr$success          <- fit_row$success
          fr$convergence_code <- fit_row$convergence_code
          fr$has_na_se        <- fit_row$has_na_se
          fr$had_pdHess_RTMB_warning <- fit_row$had_pdHess_RTMB_warning
          fr$objective_value  <- fit_row$objective_value
          for (param in param_names) {
            fr[[param]] <- fit_row[[param]]
          }
          fit_results[[fit_id]] <- fr
        }
      }
      
      # eligible_count теперь учитывает и pdHess
      eligible_count <- sum(sapply(fit_results, function(x) {
        ok <- TRUE
        if (require_convergence)            ok <- ok && isTRUE(x$convergence_code == 0)
        if (require_no_na)                  ok <- ok && isTRUE(!x$has_na_se)
        if (require_no_PdHess_RTMB_warning) ok <- ok && isTRUE(!x$had_pdHess_RTMB_warning)
        ok
      }))
      
      stability_ok <- if (require_stability) {
        check_fit_consistency(fit_results,
                              require_convergence = require_convergence,
                              require_no_na       = require_no_na,
                              require_no_PdHess_RTMB_warning = require_no_PdHess_RTMB_warning)
      } else {
        TRUE
      }
      
      is_valid_sim <- (eligible_count >= 1) && stability_ok
      
      all_fits[combo_mask & all_fits$sim_id == sim, "sim_is_valid"] <- is_valid_sim
    }
  }
  
  # ---- Выбор лучшего фиттинга ----
  # Фильтруем по fit_is_eligible (свойство строки), а не по sim_is_valid.
  all_fits$is_best_fit <- FALSE
  
  for (i in 1:nrow(unique_combos)) {
    N_people    <- unique_combos$N_people[i]
    N_questions <- unique_combos$N_questions[i]
    
    combo_mask <- all_fits$N_people == N_people & all_fits$N_questions == N_questions
    combo_data <- all_fits[combo_mask, ]
    
    unique_sims <- unique(combo_data$sim_id)
    
    for (sim in unique_sims) {
      sim_mask <- combo_data$sim_id == sim
      sim_fits <- combo_data[sim_mask, ]
      
      valid_fits <- sim_fits[sim_fits$fit_is_eligible == TRUE, ]
      
      if (nrow(valid_fits) > 0) {
        best_fit <- valid_fits[which.min(valid_fits$objective_value), ]
      } else {
        # если ни один фиттинг не eligible — берём лучший по objective
        # среди всех; такая симуляция всё равно получит sim_is_valid = FALSE
        best_fit <- sim_fits[which.min(sim_fits$objective_value), ]
      }
      
      all_fits[combo_mask & all_fits$sim_id == sim & all_fits$fit_id == best_fit$fit_id,
               "is_best_fit"] <- TRUE
    }
  }
  
  return(all_fits)
}

# Функция для создания сводной таблицы.
# Для mu считается relative bias = (mean_est - true) / true.
# Для элементов матрицы R считается bias = mean_est - true.
# Порядок колонок: сначала все bias, затем все coverage_pct.
create_summary_table <- function(processed_data) {
  best_fits <- processed_data[processed_data$is_best_fit == TRUE, , drop = FALSE]
  true_values_mu <- c(c_mu = 0.50, r_mu = 0.40, u_mu = 0.25, a_mu = 0.15)
  true_cov <- extract_covariances(get_true_R())
  unique_combos <- unique(best_fits[, c("N_people", "N_questions"), drop = FALSE])
  summary_list <- list()
  
  for (i in seq_len(nrow(unique_combos))) {
    N_people <- unique_combos$N_people[i]
    N_questions <- unique_combos$N_questions[i]
    combo_data <- best_fits[best_fits$N_people == N_people &
                              best_fits$N_questions == N_questions, , drop = FALSE]
    n_sims_total <- length(unique(combo_data$sim_id))
    valid_data <- combo_data[combo_data$sim_is_valid == TRUE, , drop = FALSE]
    n_valid_sims <- length(unique(valid_data$sim_id))
    
    # ---- Служебные колонки (без bias/coverage) ----
    base_row <- data.frame(
      N_people = N_people,
      N_questions = N_questions,
      n_simulations = n_sims_total,
      n_valid_sims = n_valid_sims,
      valid_sims_rate = if (n_sims_total > 0) round(100 * n_valid_sims / n_sims_total, 1) else NA_real_,
      mean_objective = NA_real_,
      stringsAsFactors = FALSE
    )
    
    if (n_valid_sims > 0) {
      base_row$mean_objective <- mean(valid_data$objective_value, na.rm = TRUE)
    }
    
    # ---- 1) Все BIAS ----
    # mu: relative bias
    mu_names <- c("c", "r", "u", "a")
    mu_rel_bias <- setNames(rep(NA_real_, length(mu_names)), mu_names)
    if (n_valid_sims > 0) {
      for (p in mu_names) {
        est_mean <- mean(valid_data[[paste0(p, "_mu_est")]], na.rm = TRUE)
        tv <- true_values_mu[[paste0(p, "_mu")]]
        mu_rel_bias[p] <- (est_mean - tv) / tv
      }
    }
    base_row$mean_mu_rel_bias <- if (n_valid_sims > 0) mean(mu_rel_bias, na.rm = TRUE) else NA_real_
    for (p in mu_names) {
      base_row[[paste0(p, "_mu_rel_bias")]] <- unname(mu_rel_bias[p])
    }
    
    # R: обычный bias
    cov_bias <- setNames(rep(NA_real_, length(covariance_names)), covariance_names)
    if (n_valid_sims > 0) {
      for (p in covariance_names) {
        est <- valid_data[[paste0(p, "_est")]]
        tv <- unname(true_cov[p])
        cov_bias[p] <- mean(est, na.rm = TRUE) - tv
      }
    }
    base_row$mean_cov_bias <- if (n_valid_sims > 0) mean(cov_bias, na.rm = TRUE) else NA_real_
    for (p in covariance_names) {
      base_row[[paste0(p, "_bias")]] <- unname(cov_bias[p])
    }
    
    # ---- 2) Все COVERAGE ----
    mu_cov <- setNames(rep(NA_real_, length(mu_names)), mu_names)
    if (n_valid_sims > 0) {
      for (p in mu_names) {
        mu_cov[p] <- 100 * mean(valid_data[[paste0(p, "_mu_in_ci")]], na.rm = TRUE)
      }
    }
    base_row$mean_mu_coverage_pct <- if (n_valid_sims > 0) mean(mu_cov, na.rm = TRUE) else NA_real_
    for (p in mu_names) {
      base_row[[paste0(p, "_mu_coverage_pct")]] <- unname(mu_cov[p])
    }
    
    cov_coverage <- setNames(rep(NA_real_, length(covariance_names)), covariance_names)
    if (n_valid_sims > 0) {
      for (p in covariance_names) {
        ci_col <- paste0(p, "_in_ci")
        cov_coverage[p] <- if (ci_col %in% names(valid_data)) {
          100 * mean(valid_data[[ci_col]], na.rm = TRUE)
        } else NA_real_
      }
    }
    base_row$mean_cov_coverage_pct <- if (n_valid_sims > 0 && !all(is.na(cov_coverage))) {
      mean(cov_coverage, na.rm = TRUE)
    } else NA_real_
    for (p in covariance_names) {
      base_row[[paste0(p, "_coverage_pct")]] <- unname(cov_coverage[p])
    }
    
    # Округление числовых колонок.
    numeric_cols <- vapply(base_row, is.numeric, logical(1))
    base_row[numeric_cols] <- lapply(base_row[numeric_cols], function(x) round(x, 4))
    summary_list[[i]] <- base_row
  }
  
  if (length(summary_list) == 0) return(data.frame())
  do.call(rbind, summary_list)
}

# Функция для полной обработки и сохранения результатов.
process_and_save_results <- function(input_dir = "simulation_raw", output_summary  = "simulation_summary.xlsx", output_detailed = "simulation_detailed_results.xlsx", require_convergence = TRUE, require_stability   = TRUE, require_no_na       = TRUE, require_no_PdHess_RTMB_warning = TRUE) {
  
  cat("\n========================================\n")
  cat("ЗАГРУЗКА РЕЗУЛЬТАТОВ\n")
  cat("Фильтры: convergence =", require_convergence,
      "| stability =", require_stability,
      "| no_na =", require_no_na,
      "| no_PdHess_warning =", require_no_PdHess_RTMB_warning, "\n")
  cat("========================================\n")
  
  sim_data_list <- load_all_simulations(input_dir)
  cat("Загружено файлов:", length(sim_data_list), "\n")
  
  cat("\n========================================\n")
  cat("ОБРАБОТКА РЕЗУЛЬТАТОВ\n")
  cat("========================================\n")
  
  processed_data <- process_simulations(
    sim_data_list, n_fits_per_sim,
    require_convergence = require_convergence,
    require_stability   = require_stability,
    require_no_na       = require_no_na,
    require_no_PdHess_RTMB_warning = require_no_PdHess_RTMB_warning
  )
  cat("Обработано записей:", nrow(processed_data), "\n")
  
  cat("\n========================================\n")
  cat("СОЗДАНИЕ СВОДНОЙ ТАБЛИЦЫ\n")
  cat("========================================\n")
  
  summary_table <- create_summary_table(processed_data)
  
  # Формируем список колонок для детального вывода
  param_names <- c(
    "c_mu", "r_mu", "u_mu", "a_mu",
    "c_lam", "r_lam", "u_lam", "a_lam",
    "cr_lam", "cu_lam", "ca_lam",
    "ru_lam", "ra_lam", "ua_lam"
  )
  est_cols <- paste0(param_names, "_est")
  se_cols  <- paste0(param_names, "_se")
  
  cov_est_cols <- paste0(covariance_names, "_est")
  cov_se_cols <- paste0(covariance_names, "_se")
  cov_ci_lower_cols <- paste0(covariance_names, "_ci_lower")
  cov_ci_upper_cols <- paste0(covariance_names, "_ci_upper")
  cov_in_ci_cols <- paste0(covariance_names, "_in_ci")
  
  det_cols <- c("sim_id", "fit_id", "N_people", "N_questions", "combo",
                "success", "is_best_fit", "fit_is_eligible", "sim_is_valid",
                "convergence_code",
                "had_pdHess_RTMB_warning", "has_na_se", "objective_value",
                est_cols, se_cols,
                cov_est_cols, cov_se_cols, cov_ci_lower_cols, cov_ci_upper_cols, cov_in_ci_cols,
                "c_mu_in_ci", "r_mu_in_ci", "u_mu_in_ci", "a_mu_in_ci",
                "start_c_mu", "start_r_mu", "start_u_mu", "start_a_mu",
                "start_c_lam", "start_r_lam", "start_u_lam", "start_a_lam",
                "start_cr_lam", "start_cu_lam", "start_ca_lam",
                "start_ru_lam", "start_ra_lam", "start_ua_lam")
  
  # Retain only columns that exist, so export remains robust to failed fits/older RDS files.
  det_cols <- det_cols[det_cols %in% names(processed_data)]
  processed_data <- processed_data[, det_cols, drop = FALSE]
  
  cat("\n========================================\n")
  cat("СОХРАНЕНИЕ РЕЗУЛЬТАТОВ\n")
  cat("========================================\n")
  
  write.xlsx(summary_table, output_summary)
  cat("Сводные результаты сохранены в:", output_summary, "\n")
  
  write.xlsx(processed_data, output_detailed)
  cat("Детальные результаты сохранены в:", output_detailed, "\n")
  
  return(list(
    summary = summary_table,
    details = processed_data
  ))
}

# ============================================
# ЗАПУСК СИМУЛЯЦИЙ
# ============================================

set_wd_to_script_dir()

paths <- create_output_dir()
raw_dir       <- paths$raw_dir
log_file_path <- paths$log_file_path

# Проверяем, что заданная истинная ковариационная матрица положительно определена.
R_true_check <- get_true_R()
if (any(eigen(R_true_check, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
  stop("get_true_R() должна возвращать положительно определённую матрицу.")
}
cat("True random-effects covariance matrix R:\n")
print(R_true_check)
cat("Corresponding true correlation matrix:\n")
print(cov2cor(R_true_check))

# Параметры для исследования
N_people_values <- c(75, 125)
N_questions_values <- c(25, 75, 150)
n_simulations_per_combo <- 500
n_fits_per_sim <- 5

# Запускаем симуляции и сохраняем в файлы
run_and_save_simulations(
  N_people_values = N_people_values,
  N_questions_values = N_questions_values,
  n_simulations_per_combo = n_simulations_per_combo,
  n_fits_per_sim = n_fits_per_sim,
  output_dir = raw_dir
)

# ============================================
# ОБРАБОТКА РЕЗУЛЬТАТОВ ПОД РАЗНЫМИ УСЛОВИЯМИ ВАЛИДНОСТИ
# ============================================

results_conv_nona <- process_and_save_results(
  input_dir = raw_dir,
  output_summary  = file.path(paths$root, "summary.xlsx"),
  output_detailed = file.path(paths$root, "detailed.xlsx"),
  require_convergence = TRUE,
  require_stability   = TRUE,
  require_no_na       = TRUE,
  require_no_PdHess_RTMB_warning = TRUE
)

