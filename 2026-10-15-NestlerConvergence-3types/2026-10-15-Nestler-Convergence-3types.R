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
# ФАЗА 1: ФУНКЦИИ ДЛЯ ЗАПУСКА СИМУЛЯЦИЙ
# =============================================

# Функция для проверки согласованности (stability) фиттингов.
# Аргументы:
#   require_convergence — учитывать только фиты с convergence_code == 0
#   require_no_na       — учитывать только фиты без NA в SE
check_fit_consistency <- function(fit_results, require_convergence = TRUE, require_no_na       = TRUE) {
  
  # Отбираем фиты, прошедшие только нужные фильтры
  eligible <- sapply(fit_results, function(x) {
    ok <- TRUE
    if (require_convergence) ok <- ok && isTRUE(x$convergence_code == 0)
    if (require_no_na)       ok <- ok && isTRUE(!x$has_na_se)
    ok
  })
  
  idx <- which(eligible)
  if (length(idx) < 2) return(FALSE)
  
  param_names <- c("c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
                   "c_sd_est", "r_sd_est", "u_sd_est", "a_sd_est")
  
  if (length(idx) < 2) return(FALSE)
  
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
  
  mu <- c(0.50, 0.40, 0.25, 0.15)
  
  R <- matrix(c(0.50, 0.0, 0.0, 0.0,
                0.0, 0.35, 0.0, 0.0, 
                0.0, 0.0, 0.2, 0.0,
                0.0, 0.0, 0.0, 0.2), ncol = 4)
  
  sample <- rmvnorm(n = N_people, mean = mu, sigma = R)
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
  
  fmulti <- function(parms) {
    getAll(dlist, parms, warn = FALSE)
    
    nll <- 0
    nll <- nll - sum(dnorm(c_u, mean = c_mu, sd = c_sd, log = TRUE))
    nll <- nll - sum(dnorm(r_u, mean = r_mu, sd = r_sd, log = TRUE))
    nll <- nll - sum(dnorm(u_u, mean = u_mu, sd = u_sd, log = TRUE))
    nll <- nll - sum(dnorm(a_u, mean = a_mu, sd = a_sd, log = TRUE))
    
    c <- pnorm(c_u)
    r <- pnorm(r_u)
    u <- pnorm(u_u)
    a <- pnorm(a_u)
    
    c11 <- c * r
    c14 <- c * (1 - r) + (1 - c) * (1 - u) * (1 - u)
    c12 <- (1 - c) * u * u
    c13 <- 2 * (1 - c) * u * (1 - u)
    c21 <- a
    c22 <- 1 - a
    
    for (i in 1:nrow(data1)) {
      nll <- nll - dmultinom(x = data1[i, ], prob = c(c11[i], c12[i], c13[i], c14[i]), log = TRUE)
      nll <- nll - dmultinom(x = data2[i, ], prob = c(c21[i], c22[i]), log = TRUE)
    }
    nll
  }
  
  run_single_fit <- function(fit_id, mu_true) {
    start_c_mu <- runif(1, 0, 1)
    start_r_mu <- runif(1, 0, 1)
    start_u_mu <- runif(1, 0, 1)
    start_a_mu <- runif(1, 0, 1)
    start_c_sd <- runif(1, 0, 1)
    start_r_sd <- runif(1, 0, 1)
    start_u_sd <- runif(1, 0, 1)
    start_a_sd <- runif(1, 0, 1)
    
    parameters <- list(
      c_mu = start_c_mu, 
      r_mu = start_r_mu, 
      u_mu = start_u_mu, 
      a_mu = start_a_mu,
      c_sd = start_c_sd, 
      r_sd = start_r_sd, 
      u_sd = start_u_sd, 
      a_sd = start_a_sd,
      c_u = rep(0, nsubj), 
      r_u = rep(0, nsubj),
      u_u = rep(0, nsubj), 
      a_u = rep(0, nsubj)
    )
    
    result <- data.frame(
      fit_id = integer(1),
      success = logical(1),
      convergence_code = integer(1),
      had_pdHess_RTMB_warning = logical(1),
      has_na_se = logical(1),
      objective_value = numeric(1),
      c_mu_est = numeric(1), 
      r_mu_est = numeric(1), 
      u_mu_est = numeric(1), 
      a_mu_est = numeric(1),
      c_sd_est = numeric(1), 
      r_sd_est = numeric(1), 
      u_sd_est = numeric(1), 
      a_sd_est = numeric(1),
      c_mu_se = numeric(1), 
      r_mu_se = numeric(1), 
      u_mu_se = numeric(1), 
      a_mu_se = numeric(1),
      c_sd_se = numeric(1), 
      r_sd_se = numeric(1), 
      u_sd_se = numeric(1), 
      a_sd_se = numeric(1),
      c_mu_in_ci = logical(1), 
      r_mu_in_ci = logical(1), 
      u_mu_in_ci = logical(1), 
      a_mu_in_ci = logical(1),
      start_c_mu = numeric(1),
      start_r_mu = numeric(1),
      start_u_mu = numeric(1),
      start_a_mu = numeric(1),
      start_c_sd = numeric(1),
      start_r_sd = numeric(1),
      start_u_sd = numeric(1),
      start_a_sd = numeric(1),
      stringsAsFactors = FALSE
    )
    
    result$fit_id <- fit_id
    result$success <- FALSE
    result$convergence_code <- 1
    result$had_pdHess_RTMB_warning <- TRUE
    result$has_na_se <- TRUE
    result$objective_value <- Inf
    result$c_mu_est <- NA
    result$r_mu_est <- NA
    result$u_mu_est <- NA
    result$a_mu_est <- NA
    result$c_sd_est <- NA
    result$r_sd_est <- NA
    result$u_sd_est <- NA
    result$a_sd_est <- NA
    result$c_mu_se <- NA
    result$r_mu_se <- NA
    result$u_mu_se <- NA
    result$a_mu_se <- NA
    result$c_sd_se <- NA
    result$r_sd_se <- NA
    result$u_sd_se <- NA
    result$a_sd_se <- NA
    result$c_mu_in_ci <- FALSE
    result$r_mu_in_ci <- FALSE
    result$u_mu_in_ci <- FALSE
    result$a_mu_in_ci <- FALSE
    result$start_c_mu <- start_c_mu
    result$start_r_mu <- start_r_mu
    result$start_u_mu <- start_u_mu
    result$start_a_mu <- start_a_mu
    result$start_c_sd <- start_c_sd
    result$start_r_sd <- start_r_sd
    result$start_u_sd <- start_u_sd
    result$start_a_sd <- start_a_sd
    
    log_file <- file(log_file_path, open = "wt")
    sink(log_file, type = "output")    
    sink(log_file, type = "message")
    tryCatch({
      obj <- MakeADFun(fmulti, parameters, random = paste0(c("c", "r", "u", "a"), "_u"), silent = TRUE)
      opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(trace = 0))
      
      result$convergence_code <- opt$convergence
      result$objective_value <- opt$objective
      
      sdr <- sdreport(obj)
      summary_sdr <- summary(sdr)
      
      if (!sdr$pdHess) {
        result$had_pdHess_RTMB_warning <- TRUE
      } else {
        result$had_pdHess_RTMB_warning <- FALSE
      }
      
      c_mu_est <- summary_sdr[rownames(summary_sdr) == "c_mu", "Estimate"]
      r_mu_est <- summary_sdr[rownames(summary_sdr) == "r_mu", "Estimate"]
      u_mu_est <- summary_sdr[rownames(summary_sdr) == "u_mu", "Estimate"]
      a_mu_est <- summary_sdr[rownames(summary_sdr) == "a_mu", "Estimate"]
      c_sd_est <- summary_sdr[rownames(summary_sdr) == "c_sd", "Estimate"]
      r_sd_est <- summary_sdr[rownames(summary_sdr) == "r_sd", "Estimate"]
      u_sd_est <- summary_sdr[rownames(summary_sdr) == "u_sd", "Estimate"]
      a_sd_est <- summary_sdr[rownames(summary_sdr) == "a_sd", "Estimate"]
      
      c_mu_se <- summary_sdr[rownames(summary_sdr) == "c_mu", "Std. Error"]
      r_mu_se <- summary_sdr[rownames(summary_sdr) == "r_mu", "Std. Error"]
      u_mu_se <- summary_sdr[rownames(summary_sdr) == "u_mu", "Std. Error"]
      a_mu_se <- summary_sdr[rownames(summary_sdr) == "a_mu", "Std. Error"]
      c_sd_se <- summary_sdr[rownames(summary_sdr) == "c_sd", "Std. Error"]
      r_sd_se <- summary_sdr[rownames(summary_sdr) == "r_sd", "Std. Error"]
      u_sd_se <- summary_sdr[rownames(summary_sdr) == "u_sd", "Std. Error"]
      a_sd_se <- summary_sdr[rownames(summary_sdr) == "a_sd", "Std. Error"]
      
      has_na_se <- any(is.na(c(c_mu_se, r_mu_se, u_mu_se, a_mu_se, 
                               c_sd_se, r_sd_se, u_sd_se, a_sd_se)))
      result$has_na_se <- has_na_se
      
      if (!result$had_pdHess_RTMB_warning && opt$convergence == 0 && !has_na_se) {
        result$success <- TRUE
      }
      
      result$c_mu_est <- as.numeric(c_mu_est)
      result$r_mu_est <- as.numeric(r_mu_est)
      result$u_mu_est <- as.numeric(u_mu_est)
      result$a_mu_est <- as.numeric(a_mu_est)
      result$c_sd_est <- as.numeric(c_sd_est)
      result$r_sd_est <- as.numeric(r_sd_est)
      result$u_sd_est <- as.numeric(u_sd_est)
      result$a_sd_est <- as.numeric(a_sd_est)
      
      result$c_mu_se <- as.numeric(c_mu_se)
      result$r_mu_se <- as.numeric(r_mu_se)
      result$u_mu_se <- as.numeric(u_mu_se)
      result$a_mu_se <- as.numeric(a_mu_se)
      result$c_sd_se <- as.numeric(c_sd_se)
      result$r_sd_se <- as.numeric(r_sd_se)
      result$u_sd_se <- as.numeric(u_sd_se)
      result$a_sd_se <- as.numeric(a_sd_se)
      
      c_mu_ci_lower <- c_mu_est - 1.96 * c_mu_se
      c_mu_ci_upper <- c_mu_est + 1.96 * c_mu_se
      r_mu_ci_lower <- r_mu_est - 1.96 * r_mu_se
      r_mu_ci_upper <- r_mu_est + 1.96 * r_mu_se
      u_mu_ci_lower <- u_mu_est - 1.96 * u_mu_se
      u_mu_ci_upper <- u_mu_est + 1.96 * u_mu_se
      a_mu_ci_lower <- a_mu_est - 1.96 * a_mu_se
      a_mu_ci_upper <- a_mu_est + 1.96 * a_mu_se
      
      result$c_mu_in_ci <- (mu_true[1] >= c_mu_ci_lower & mu_true[1] <= c_mu_ci_upper)
      result$r_mu_in_ci <- (mu_true[2] >= r_mu_ci_lower & mu_true[2] <= r_mu_ci_upper)
      result$u_mu_in_ci <- (mu_true[3] >= u_mu_ci_lower & mu_true[3] <= u_mu_ci_upper)
      result$a_mu_in_ci <- (mu_true[4] >= a_mu_ci_lower & mu_true[4] <= a_mu_ci_upper)
      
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
    fit_results[[fit_id]] <- run_single_fit(fit_id, mu)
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
# Гибкие фильтры валидности:
#   require_convergence — учитывать convergence_code == 0
#   require_stability   — требовать совпадения ≥2 фитов
#   require_no_na       — требовать отсутствие NA в SE
process_simulations <- function(sim_data_list, n_fits_per_sim, require_convergence = TRUE, require_stability = TRUE, require_no_na       = TRUE) {
  
  all_fits <- do.call(rbind, sim_data_list)
  all_fits$combo <- paste0("N", all_fits$N_people, "_Q", all_fits$N_questions)
  
  unique_combos <- unique(all_fits[, c("N_people", "N_questions")])
  
  all_fits$is_valid <- FALSE
  
  param_names <- c("c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
                   "c_sd_est", "r_sd_est", "u_sd_est", "a_sd_est")
  
  for (i in 1:nrow(unique_combos)) {
    N_people <- unique_combos$N_people[i]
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
          fr$objective_value  <- fit_row$objective_value
          for (param in param_names) {
            fr[[param]] <- fit_row[[param]]
          }
          fit_results[[fit_id]] <- fr
        }
      }
      
      # Считаем сколько фитов проходит базовые фильтры (без stability)
      eligible_count <- sum(sapply(fit_results, function(x) {
        ok <- TRUE
        if (require_convergence) ok <- ok && isTRUE(x$convergence_code == 0)
        if (require_no_na)       ok <- ok && isTRUE(!x$has_na_se)
        ok
      }))
      
      # Проверяем stability (если выключена — считаем TRUE)
      stability_ok <- if (require_stability) {
        check_fit_consistency(fit_results,
                              require_convergence = require_convergence,
                              require_no_na       = require_no_na)
      } else {
        TRUE
      }
      
      # Валидность: должен быть хотя бы один фит, прошедший базовые фильтры,
      # и (если требуется) stability.
      is_valid <- (eligible_count >= 1) && stability_ok
      
      all_fits[combo_mask & all_fits$sim_id == sim, "is_valid"] <- is_valid
    }
  }
  
  # Определяем лучший фит для каждой симуляции
  all_fits$is_best_fit <- FALSE
  
  for (i in 1:nrow(unique_combos)) {
    N_people <- unique_combos$N_people[i]
    N_questions <- unique_combos$N_questions[i]
    
    combo_mask <- all_fits$N_people == N_people & all_fits$N_questions == N_questions
    combo_data <- all_fits[combo_mask, ]
    
    unique_sims <- unique(combo_data$sim_id)
    
    for (sim in unique_sims) {
      sim_mask <- combo_data$sim_id == sim
      sim_fits <- combo_data[sim_mask, ]
      
      valid_fits <- sim_fits[sim_fits$is_valid == TRUE, ]
      
      if (nrow(valid_fits) > 0) {
        best_fit <- valid_fits[which.min(valid_fits$objective_value), ]
      } else {
        best_fit <- sim_fits[which.min(sim_fits$objective_value), ]
      }
      
      all_fits[combo_mask & all_fits$sim_id == sim & all_fits$fit_id == best_fit$fit_id, "is_best_fit"] <- TRUE
    }
  }
  
  return(all_fits)
}

# Функция для создания сводной таблицы
create_summary_table <- function(processed_data) {
  
  best_fits <- processed_data[processed_data$is_best_fit == TRUE, ]
  
  true_values_mu <- c(c = 0.50, r = 0.40, u = 0.25, a = 0.15)
  true_values_sd <- c(c_sd = sqrt(0.50), r_sd = sqrt(0.35), 
                      u_sd = sqrt(0.20), a_sd = sqrt(0.20))
  
  unique_combos <- unique(best_fits[, c("N_people", "N_questions")])
  
  summary_list <- list()
  
  for (i in 1:nrow(unique_combos)) {
    N_people <- unique_combos$N_people[i]
    N_questions <- unique_combos$N_questions[i]
    
    combo_data <- best_fits[best_fits$N_people == N_people & 
                              best_fits$N_questions == N_questions, ]
    
    n_sims_total <- length(unique(combo_data$sim_id))
    
    valid_data <- combo_data[combo_data$is_valid == TRUE, ]
    n_valid_sims <- nrow(valid_data)
    
    if (n_valid_sims == 0) {
      summary_list[[i]] <- data.frame(
        N_people = N_people,
        N_questions = N_questions,
        n_simulations = n_sims_total,
        n_valid_sims = n_valid_sims,
        valid_sims_rate = round(100 * n_valid_sims / n_sims_total, 1),
        mean_objective = NA,
        mean_mu_rel_bias = NA,
        mean_mu_coverage = NA,
        mean_sd_rel_bias = NA,
        c_mu_rel_bias = NA, r_mu_rel_bias = NA, u_mu_rel_bias = NA, a_mu_rel_bias = NA,
        c_mu_coverage = NA, r_mu_coverage = NA, u_mu_coverage = NA, a_mu_coverage = NA,
        c_sd_rel_bias = NA, r_sd_rel_bias = NA, u_sd_rel_bias = NA, a_sd_rel_bias = NA
      )
      next
    }
    
    mean_objective <- mean(valid_data$objective_value, na.rm = TRUE)
    
    bias_c_mu <- mean(valid_data$c_mu_est, na.rm = TRUE) - true_values_mu["c"]
    bias_r_mu <- mean(valid_data$r_mu_est, na.rm = TRUE) - true_values_mu["r"]
    bias_u_mu <- mean(valid_data$u_mu_est, na.rm = TRUE) - true_values_mu["u"]
    bias_a_mu <- mean(valid_data$a_mu_est, na.rm = TRUE) - true_values_mu["a"]
    
    rel_bias_c_mu <- 100 * bias_c_mu / true_values_mu["c"]
    rel_bias_r_mu <- 100 * bias_r_mu / true_values_mu["r"]
    rel_bias_u_mu <- 100 * bias_u_mu / true_values_mu["u"]
    rel_bias_a_mu <- 100 * bias_a_mu / true_values_mu["a"]
    
    bias_c_sd <- mean(valid_data$c_sd_est, na.rm = TRUE) - true_values_sd["c_sd"]
    bias_r_sd <- mean(valid_data$r_sd_est, na.rm = TRUE) - true_values_sd["r_sd"]
    bias_u_sd <- mean(valid_data$u_sd_est, na.rm = TRUE) - true_values_sd["u_sd"]
    bias_a_sd <- mean(valid_data$a_sd_est, na.rm = TRUE) - true_values_sd["a_sd"]
    
    rel_bias_c_sd <- 100 * bias_c_sd / true_values_sd["c_sd"]
    rel_bias_r_sd <- 100 * bias_r_sd / true_values_sd["r_sd"]
    rel_bias_u_sd <- 100 * bias_u_sd / true_values_sd["u_sd"]
    rel_bias_a_sd <- 100 * bias_a_sd / true_values_sd["a_sd"]
    
    coverage_c_mu <- sum(valid_data$c_mu_in_ci, na.rm = TRUE) / n_valid_sims * 100
    coverage_r_mu <- sum(valid_data$r_mu_in_ci, na.rm = TRUE) / n_valid_sims * 100
    coverage_u_mu <- sum(valid_data$u_mu_in_ci, na.rm = TRUE) / n_valid_sims * 100
    coverage_a_mu <- sum(valid_data$a_mu_in_ci, na.rm = TRUE) / n_valid_sims * 100
    
    summary_list[[i]] <- data.frame(
      N_people = N_people,
      N_questions = N_questions,
      n_simulations = n_sims_total,
      n_valid_sims = n_valid_sims,
      valid_sims_rate = round(100 * n_valid_sims / n_sims_total, 1),
      mean_objective = round(mean_objective, 2),
      mean_mu_rel_bias = round(mean(c(rel_bias_c_mu, rel_bias_r_mu, 
                                      rel_bias_u_mu, rel_bias_a_mu)), 2),
      mean_mu_coverage = round(mean(c(coverage_c_mu, coverage_r_mu, 
                                      coverage_u_mu, coverage_a_mu)), 1),
      mean_sd_rel_bias = round(mean(c(rel_bias_c_sd, rel_bias_r_sd, 
                                      rel_bias_u_sd, rel_bias_a_sd)), 2),
      c_mu_rel_bias = round(rel_bias_c_mu, 2),
      r_mu_rel_bias = round(rel_bias_r_mu, 2),
      u_mu_rel_bias = round(rel_bias_u_mu, 2),
      a_mu_rel_bias = round(rel_bias_a_mu, 2),
      c_mu_coverage = round(coverage_c_mu, 1),
      r_mu_coverage = round(coverage_r_mu, 1),
      u_mu_coverage = round(coverage_u_mu, 1),
      a_mu_coverage = round(coverage_a_mu, 1),
      c_sd_rel_bias = round(rel_bias_c_sd, 2),
      r_sd_rel_bias = round(rel_bias_r_sd, 2),
      u_sd_rel_bias = round(rel_bias_u_sd, 2),
      a_sd_rel_bias = round(rel_bias_a_sd, 2)
    )
  }
  
  return(do.call(rbind, summary_list))
}

# Функция для полной обработки и сохранения результатов.
# Принимает флаги валидности и прокидывает их в process_simulations.
process_and_save_results <- function(input_dir = "simulation_raw", output_summary = "simulation_summary.xlsx", output_detailed = "simulation_detailed_results.xlsx", require_convergence = TRUE, require_stability   = TRUE, require_no_na       = TRUE) {
  
  cat("\n========================================\n")
  cat("ЗАГРУЗКА РЕЗУЛЬТАТОВ\n")
  cat("Фильтры: convergence =", require_convergence,
      "| stability =", require_stability,
      "| no_na =", require_no_na, "\n")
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
    require_no_na       = require_no_na
  )
  cat("Обработано записей:", nrow(processed_data), "\n")
  
  cat("\n========================================\n")
  cat("СОЗДАНИЕ СВОДНОЙ ТАБЛИЦЫ\n")
  cat("========================================\n")
  
  summary_table <- create_summary_table(processed_data)
  
  cat("\nСводная таблица:\n")
  print(summary_table)
  
  processed_data <- processed_data[, c("sim_id", "fit_id", "N_people", "N_questions", "combo",
                                       "success", "is_best_fit", "is_valid", "convergence_code", 
                                       "had_pdHess_RTMB_warning", "has_na_se", "objective_value",
                                       "c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
                                       "c_sd_est", "r_sd_est", "u_sd_est", "a_sd_est",
                                       "c_mu_se", "r_mu_se", "u_mu_se", "a_mu_se",
                                       "c_sd_se", "r_sd_se", "u_sd_se", "a_sd_se",
                                       "c_mu_in_ci", "r_mu_in_ci", "u_mu_in_ci", "a_mu_in_ci",
                                       "start_c_mu", "start_r_mu", "start_u_mu", "start_a_mu",
                                       "start_c_sd", "start_r_sd", "start_u_sd", "start_a_sd")]
  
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

# Параметры для исследования
N_people_values <- c(75, 125)
N_questions_values <- c(25, 75, 150)
n_simulations_per_combo <- 1000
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

# 1) convergence + stability + no NaN  (текущее полное условие)
results_full <- process_and_save_results(
  input_dir = raw_dir,
  output_summary  = file.path(paths$root, "summary_conv_stab_nona.xlsx"),
  output_detailed = file.path(paths$root, "detailed_conv_stab_nona.xlsx"),
  require_convergence = TRUE,
  require_stability   = TRUE,
  require_no_na       = TRUE
)

# 2) stability + no NaN (без проверки convergence_code)
results_stab_nona <- process_and_save_results(
  input_dir = raw_dir,
  output_summary  = file.path(paths$root, "summary_stab_nona.xlsx"),
  output_detailed = file.path(paths$root, "detailed_stab_nona.xlsx"),
  require_convergence = FALSE,
  require_stability   = TRUE,
  require_no_na       = TRUE
)

# 3) convergence + no NaN (без проверки stability)
results_conv_nona <- process_and_save_results(
  input_dir = raw_dir,
  output_summary  = file.path(paths$root, "summary_conv_nona.xlsx"),
  output_detailed = file.path(paths$root, "detailed_conv_nona.xlsx"),
  require_convergence = TRUE,
  require_stability   = FALSE,
  require_no_na       = TRUE
)

