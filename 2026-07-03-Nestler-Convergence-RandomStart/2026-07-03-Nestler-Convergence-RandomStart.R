library(RTMB)
library(mvtnorm)
library(openxlsx)

# Функция для одной симуляции (с 3 фиттингами) - теперь возвращает все фитты
run_simulation <- function(sim_id, N_people, N_questions) {
  
  # Истинные параметры (на z-шкале)
  mu <- c(0.50, 0.40, 0.25, 0.15)
  
  # Матрица ковариации
  R <- matrix(c(0.50, 0.0, 0.0, 0.0,
                0.0, 0.35, 0.0, 0.0, 
                0.0, 0.0, 0.2, 0.0,
                0.0, 0.0, 0.0, 0.2), ncol=4)
  
  # Генерация данных
  sample <- rmvnorm(n = N_people, mean = mu, sigma = R)
  normalized_sample <- pnorm(sample)
  
  c <- normalized_sample[,1]
  r <- normalized_sample[,2]
  u <- normalized_sample[,3]
  a <- normalized_sample[,4]
  
  # Вероятности для pair-clustering модели
  c11 <- c*r
  c14 <- c*(1-r) + (1-c)*(1-u)*(1-u)
  c12 <- (1-c)*u*u
  c13 <- 2*(1-c)*u*(1-u)
  c21 <- a
  c22 <- 1-a
  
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
    # Для других значений - пропорционально 80/20
    n_P <- round(0.8 * N_questions)
    n_S <- round(0.2 * N_questions)
  }
  
  # Генерация ответов
  vec_dfP <- list()
  vec_dfS <- list()
  
  for (i in 1:N_people){
    tek_realization_P <- rmultinom(1, size = n_P, prob = c(c11[i], c12[i], c13[i], c14[i]))
    tek_realization_S <- rmultinom(1, size = n_S, prob = c(c21[i], c22[i]))
    vec_dfP[[i]] <- c(tek_realization_P)
    vec_dfS[[i]] <- c(tek_realization_S)
  }
  
  dfP <- do.call(rbind, vec_dfP)
  dfP <- as.matrix(as.data.frame(dfP, stringsAsFactors = FALSE))
  dfS <- do.call(rbind, vec_dfS)
  dfS <- as.matrix(as.data.frame(dfS, stringsAsFactors = FALSE))
  
  # Подготовка к фиттингу
  dlist <- list(data1 = dfP, data2 = dfS)
  nsubj <- nrow(dfP)
  
  # Функция правдоподобия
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
    
    c11 <- c*r
    c14 <- c*(1-r) + (1-c)*(1-u)*(1-u)
    c12 <- (1-c)*u*u
    c13 <- 2*(1-c)*u*(1-u)
    c21 <- a
    c22 <- 1-a
    
    for (i in 1:nrow(data1)) {
      nll <- nll - dmultinom(x = data1[i,], prob = c(c11[i], c12[i], c13[i], c14[i]), log = TRUE)
      nll <- nll - dmultinom(x = data2[i,], prob = c(c21[i], c22[i]), log = TRUE)
    }
    nll
  }
  
  # Функция для одного фиттинга со случайными стартовыми значениями
  run_single_fit <- function(fit_id, mu_true) {
    # Генерация случайных стартовых значений из [0,1]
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
      # Оценки для всех 8 параметров (4 средних + 4 SD)
      c_mu_est = numeric(1), 
      r_mu_est = numeric(1), 
      u_mu_est = numeric(1), 
      a_mu_est = numeric(1),
      c_sd_est = numeric(1), 
      r_sd_est = numeric(1), 
      u_sd_est = numeric(1), 
      a_sd_est = numeric(1),
      # Стандартные ошибки для всех 8 параметров
      c_mu_se = numeric(1), 
      r_mu_se = numeric(1), 
      u_mu_se = numeric(1), 
      a_mu_se = numeric(1),
      c_sd_se = numeric(1), 
      r_sd_se = numeric(1), 
      u_sd_se = numeric(1), 
      a_sd_se = numeric(1),
      # CI для средних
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
    # Все 8 параметров
    result$c_mu_est <- NA
    result$r_mu_est <- NA
    result$u_mu_est <- NA
    result$a_mu_est <- NA
    result$c_sd_est <- NA
    result$r_sd_est <- NA
    result$u_sd_est <- NA
    result$a_sd_est <- NA
    # Стандартные ошибки для всех 8
    result$c_mu_se <- NA
    result$r_mu_se <- NA
    result$u_mu_se <- NA
    result$a_mu_se <- NA
    result$c_sd_se <- NA
    result$r_sd_se <- NA
    result$u_sd_se <- NA
    result$a_sd_se <- NA
    # CI для средних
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
    
    tryCatch({
      obj <- MakeADFun(fmulti, parameters, random = paste0(c("c", "r", "u", "a"), "_u"))
      opt <- nlminb(obj$par, obj$fn, obj$gr, 
                    control = list(iter.max = 500, eval.max = 500))
      
      result$convergence_code <- opt$convergence
      result$objective_value <- opt$objective
      
      sdr <- sdreport(obj)
      summary_sdr <- summary(sdr)
      
      if (!sdr$pdHess) {
        result$had_pdHess_RTMB_warning <- TRUE
      } else {
        result$had_pdHess_RTMB_warning <- FALSE
      }
      
      # Извлекаем оценки для ВСЕХ 8 параметров
      c_mu_est <- summary_sdr[rownames(summary_sdr) == "c_mu", "Estimate"]
      r_mu_est <- summary_sdr[rownames(summary_sdr) == "r_mu", "Estimate"]
      u_mu_est <- summary_sdr[rownames(summary_sdr) == "u_mu", "Estimate"]
      a_mu_est <- summary_sdr[rownames(summary_sdr) == "a_mu", "Estimate"]
      c_sd_est <- summary_sdr[rownames(summary_sdr) == "c_sd", "Estimate"]
      r_sd_est <- summary_sdr[rownames(summary_sdr) == "r_sd", "Estimate"]
      u_sd_est <- summary_sdr[rownames(summary_sdr) == "u_sd", "Estimate"]
      a_sd_est <- summary_sdr[rownames(summary_sdr) == "a_sd", "Estimate"]
      
      # Стандартные ошибки для всех 8
      c_mu_se <- summary_sdr[rownames(summary_sdr) == "c_mu", "Std. Error"]
      r_mu_se <- summary_sdr[rownames(summary_sdr) == "r_mu", "Std. Error"]
      u_mu_se <- summary_sdr[rownames(summary_sdr) == "u_mu", "Std. Error"]
      a_mu_se <- summary_sdr[rownames(summary_sdr) == "a_mu", "Std. Error"]
      c_sd_se <- summary_sdr[rownames(summary_sdr) == "c_sd", "Std. Error"]
      r_sd_se <- summary_sdr[rownames(summary_sdr) == "r_sd", "Std. Error"]
      u_sd_se <- summary_sdr[rownames(summary_sdr) == "u_sd", "Std. Error"]
      a_sd_se <- summary_sdr[rownames(summary_sdr) == "a_sd", "Std. Error"]
      
      # Проверяем наличие NA среди всех 8
      has_na_se <- any(is.na(c(c_mu_se, r_mu_se, u_mu_se, a_mu_se, 
                               c_sd_se, r_sd_se, u_sd_se, a_sd_se)))
      result$has_na_se <- has_na_se
      
      if(!result$had_pdHess_RTMB_warning && opt$convergence == 0 && !has_na_se) {
        result$success <- TRUE
      }
      
      # Все 8 оценок
      result$c_mu_est <- as.numeric(c_mu_est)
      result$r_mu_est <- as.numeric(r_mu_est)
      result$u_mu_est <- as.numeric(u_mu_est)
      result$a_mu_est <- as.numeric(a_mu_est)
      result$c_sd_est <- as.numeric(c_sd_est)
      result$r_sd_est <- as.numeric(r_sd_est)
      result$u_sd_est <- as.numeric(u_sd_est)
      result$a_sd_est <- as.numeric(a_sd_est)
      
      # Все 8 стандартных ошибок
      result$c_mu_se <- as.numeric(c_mu_se)
      result$r_mu_se <- as.numeric(r_mu_se)
      result$u_mu_se <- as.numeric(u_mu_se)
      result$a_mu_se <- as.numeric(a_mu_se)
      result$c_sd_se <- as.numeric(c_sd_se)
      result$r_sd_se <- as.numeric(r_sd_se)
      result$u_sd_se <- as.numeric(u_sd_se)
      result$a_sd_se <- as.numeric(a_sd_se)
      
      # CI для средних (mu)
      c_mu_ci_lower <- c_mu_est - 1.96 * c_mu_se
      c_mu_ci_upper <- c_mu_est + 1.96 * c_mu_se
      r_mu_ci_lower <- r_mu_est - 1.96 * r_mu_se
      r_mu_ci_upper <- r_mu_est + 1.96 * r_mu_se
      u_mu_ci_lower <- u_mu_est - 1.96 * u_mu_se
      u_mu_ci_upper <- u_mu_est + 1.96 * u_mu_se
      a_mu_ci_lower <- a_mu_est - 1.96 * a_mu_se
      a_mu_ci_upper <- a_mu_est + 1.96 * a_mu_se
      
      # Проверяем попадание истинных значений в CI для средних
      result$c_mu_in_ci <- (mu_true[1] >= c_mu_ci_lower & mu_true[1] <= c_mu_ci_upper)
      result$r_mu_in_ci <- (mu_true[2] >= r_mu_ci_lower & mu_true[2] <= r_mu_ci_upper)
      result$u_mu_in_ci <- (mu_true[3] >= u_mu_ci_lower & mu_true[3] <= u_mu_ci_upper)
      result$a_mu_in_ci <- (mu_true[4] >= a_mu_ci_lower & mu_true[4] <= a_mu_ci_upper)
      
    }, error = function(e) {
      # Оставляем значения по умолчанию
    })
    
    return(result)
  }
  
  # Запускаем 3 фиттинга с разными стартовыми значениями
  fit_results <- list()
  for (fit_id in 1:3) {
    fit_results[[fit_id]] <- run_single_fit(fit_id, mu)
  }
  
  # Объединяем все фитты в один data.frame
  all_fits_df <- do.call(rbind, fit_results)
  
  # Добавляем информацию о симуляции
  all_fits_df$sim_id <- sim_id
  all_fits_df$N_people <- N_people
  all_fits_df$N_questions <- N_questions
  
  # Определяем лучший фит (для информации, но не обязателен для детальных результатов)
  valid_fits <- all_fits_df[all_fits_df$success == TRUE, ]
  
  if (nrow(valid_fits) > 0) {
    best_fit <- valid_fits[which.min(valid_fits$objective_value), ]
    best_fit_id <- best_fit$fit_id
  } else {
    best_fit <- all_fits_df[which.min(all_fits_df$objective_value), ]
    best_fit_id <- best_fit$fit_id
  }
  
  # Добавляем колонку с указанием лучшего фитта
  all_fits_df$is_best_fit <- (all_fits_df$fit_id == best_fit_id)
  
  # Возвращаем все фитты
  return(all_fits_df)
}

# Функция для запуска симуляций для одной комбинации
run_combination <- function(N_people, N_questions, n_simulations = 50) {
  cat("\n========================================\n")
  cat("Запуск для N_people =", N_people, ", N_questions =", N_questions, "\n")
  cat("========================================\n")
  
  results_list <- vector("list", length = n_simulations)
  
  for(i in 1:n_simulations) {
    if(i %% 10 == 0) {
      cat("  Прогресс:", i, "/", n_simulations, "\n")
    }
    # Каждая симуляция возвращает data.frame с 3 строками (по одной на фитт)
    results_list[[i]] <- run_simulation(i, N_people, N_questions)
  }
  
  # Объединяем все результаты: теперь это все фитты всех симуляций
  all_fits <- do.call(rbind, results_list)
  
  # Подсчет метрик на уровне симуляций
  n_total <- n_simulations
  n_successful_sims <- 0
  
  # Для каждой симуляции проверяем, был ли хотя бы один успешный фитт
  for(i in 1:n_simulations) {
    sim_fits <- all_fits[all_fits$sim_id == i, ]
    if(any(sim_fits$success)) {
      n_successful_sims <- n_successful_sims + 1
    }
  }
  
  # Статистика по фиттингам
  total_fits <- n_simulations * 3
  n_successful_fits <- sum(all_fits$success)
  success_rate_fits <- (n_successful_fits / total_fits) * 100
  
  # Для каждой симуляции выбираем лучший фит для summary
  best_fits_list <- list()
  for(i in 1:n_simulations) {
    sim_fits <- all_fits[all_fits$sim_id == i, ]
    valid_fits <- sim_fits[sim_fits$success == TRUE, ]
    
    if(nrow(valid_fits) > 0) {
      best_fit <- valid_fits[which.min(valid_fits$objective_value), ]
    } else {
      best_fit <- sim_fits[which.min(sim_fits$objective_value), ]
    }
    best_fits_list[[i]] <- best_fit
  }
  
  best_fits <- do.call(rbind, best_fits_list)
  
  cat("\n  ДИАГНОСТИКА:\n")
  cat("    Всего симуляций:", n_total, "\n")
  cat("    Симуляций с хотя бы одним валидным фиттом:", n_successful_sims, 
      "(", round(100*n_successful_sims/n_total, 1), "%)\n")
  cat("    Успешных фиттингов (из", total_fits, "):", n_successful_fits, 
      "(", round(success_rate_fits, 1), "%)\n")
  
  # Подсчет метрик только для симуляций с валидными фиттами
  valid_sims <- best_fits[best_fits$success == TRUE, ]
  n_valid <- nrow(valid_sims)
  
  if(n_valid == 0) {
    cat("  ПРЕДУПРЕЖДЕНИЕ: Нет валидных симуляций!\n")
    return(list(
      summary = data.frame(
        N_people = N_people,
        N_questions = N_questions,
        n_total = n_total,
        n_valid = 0,
        n_successful_sims = n_successful_sims,
        n_successful_fits = n_successful_fits,
        success_rate_sims = 0,
        success_rate_fits = success_rate_fits,
        mean_objective = NA,
        c_mu_rel_bias = NA, c_mu_coverage = NA,
        r_mu_rel_bias = NA, r_mu_coverage = NA,
        u_mu_rel_bias = NA, u_mu_coverage = NA,
        a_mu_rel_bias = NA, a_mu_coverage = NA,
        c_sd_rel_bias = NA,
        r_sd_rel_bias = NA,
        u_sd_rel_bias = NA,
        a_sd_rel_bias = NA
      ),
      details = all_fits
    ))
  }
  
  # Истинные значения для средних
  true_values_mu <- c(c = 0.50, r = 0.40, u = 0.25, a = 0.15)
  # Истинные значения для SD (из матрицы ковариации)
  true_values_sd <- c(c_sd = sqrt(0.50), r_sd = sqrt(0.35), 
                      u_sd = sqrt(0.20), a_sd = sqrt(0.20))
  
  mean_objective <- mean(valid_sims$objective_value, na.rm = TRUE)
  
  # Bias для средних (mu)
  bias_c_mu <- mean(valid_sims$c_mu_est, na.rm = TRUE) - true_values_mu["c"]
  bias_r_mu <- mean(valid_sims$r_mu_est, na.rm = TRUE) - true_values_mu["r"]
  bias_u_mu <- mean(valid_sims$u_mu_est, na.rm = TRUE) - true_values_mu["u"]
  bias_a_mu <- mean(valid_sims$a_mu_est, na.rm = TRUE) - true_values_mu["a"]
  
  rel_bias_c_mu <- 100 * bias_c_mu / true_values_mu["c"]
  rel_bias_r_mu <- 100 * bias_r_mu / true_values_mu["r"]
  rel_bias_u_mu <- 100 * bias_u_mu / true_values_mu["u"]
  rel_bias_a_mu <- 100 * bias_a_mu / true_values_mu["a"]
  
  # Bias для SD
  bias_c_sd <- mean(valid_sims$c_sd_est, na.rm = TRUE) - true_values_sd["c_sd"]
  bias_r_sd <- mean(valid_sims$r_sd_est, na.rm = TRUE) - true_values_sd["r_sd"]
  bias_u_sd <- mean(valid_sims$u_sd_est, na.rm = TRUE) - true_values_sd["u_sd"]
  bias_a_sd <- mean(valid_sims$a_sd_est, na.rm = TRUE) - true_values_sd["a_sd"]
  
  rel_bias_c_sd <- 100 * bias_c_sd / true_values_sd["c_sd"]
  rel_bias_r_sd <- 100 * bias_r_sd / true_values_sd["r_sd"]
  rel_bias_u_sd <- 100 * bias_u_sd / true_values_sd["u_sd"]
  rel_bias_a_sd <- 100 * bias_a_sd / true_values_sd["a_sd"]
  
  # Coverage для средних
  coverage_c_mu <- sum(valid_sims$c_mu_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_r_mu <- sum(valid_sims$r_mu_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_u_mu <- sum(valid_sims$u_mu_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_a_mu <- sum(valid_sims$a_mu_in_ci, na.rm = TRUE) / n_valid * 100
  
  cat("\n  РЕЗУЛЬТАТЫ (только для симуляций с валидными фиттами):\n")
  cat("    Валидных симуляций:", n_valid, "/", n_simulations, 
      "(", round(100*n_valid/n_simulations, 1), "%)\n")
  cat("    Среднее значение функции (лучший фит):", round(mean_objective, 2), "\n")
  cat("    Relative Bias для MU (%): c=", round(rel_bias_c_mu, 2), 
      ", r=", round(rel_bias_r_mu, 2),
      ", u=", round(rel_bias_u_mu, 2), 
      ", a=", round(rel_bias_a_mu, 2), "\n")
  cat("    Relative Bias для SD (%): c=", round(rel_bias_c_sd, 2), 
      ", r=", round(rel_bias_r_sd, 2),
      ", u=", round(rel_bias_u_sd, 2), 
      ", a=", round(rel_bias_a_sd, 2), "\n")
  cat("    Coverage для MU (%): c=", round(coverage_c_mu, 1),
      ", r=", round(coverage_r_mu, 1),
      ", u=", round(coverage_u_mu, 1),
      ", a=", round(coverage_a_mu, 1), "\n")
  
  return(list(
    summary = data.frame(
      N_people = N_people,
      N_questions = N_questions,
      n_total = n_total,
      n_valid = n_valid,
      n_successful_sims = n_successful_sims,
      n_successful_fits = n_successful_fits,
      success_rate_sims = round(100 * n_successful_sims / n_simulations, 1),
      success_rate_fits = round(success_rate_fits, 1),
      mean_objective = round(mean_objective, 2),
      # Bias для средних
      c_mu_rel_bias = round(rel_bias_c_mu, 2),
      r_mu_rel_bias = round(rel_bias_r_mu, 2),
      u_mu_rel_bias = round(rel_bias_u_mu, 2),
      a_mu_rel_bias = round(rel_bias_a_mu, 2),
      # Coverage для средних
      c_mu_coverage = round(coverage_c_mu, 1),
      r_mu_coverage = round(coverage_r_mu, 1),
      u_mu_coverage = round(coverage_u_mu, 1),
      a_mu_coverage = round(coverage_a_mu, 1),
      # Bias для SD
      c_sd_rel_bias = round(rel_bias_c_sd, 2),
      r_sd_rel_bias = round(rel_bias_r_sd, 2),
      u_sd_rel_bias = round(rel_bias_u_sd, 2),
      a_sd_rel_bias = round(rel_bias_a_sd, 2)
    ),
    details = all_fits
  ))
}

# ====================================
# ЗАПУСК ДЛЯ ВСЕХ КОМБИНАЦИЙ
# ====================================

# Параметры для исследования
N_people_values <- c(75, 125)
N_questions_values <- c(25, 75, 150)
n_simulations_per_combo <- 5

# Создаем все комбинации
combinations <- expand.grid(
  N_people = N_people_values,
  N_questions = N_questions_values
)

start_time <- Sys.time()

# Запуск для всех комбинаций
set.seed(123)
all_detailed_results <- list()
summary_results_list <- list()

for(i in 1:nrow(combinations)) {
  combo_result <- run_combination(
    N_people = combinations$N_people[i],
    N_questions = combinations$N_questions[i],
    n_simulations = n_simulations_per_combo
  )
  summary_results_list[[i]] <- combo_result$summary
  all_detailed_results[[i]] <- combo_result$details
}

# Объединение сводных результатов
final_summary <- do.call(rbind, summary_results_list)

end_time <- Sys.time()
execution_time <- end_time - start_time

cat("\n========================================\n")
cat("ВРЕМЯ ВЫПОЛНЕНИЯ\n")
cat("========================================\n")
cat("Общее время:", round(execution_time, 2), units(execution_time), "\n")

# Объединение всех детальных результатов
all_detailed <- do.call(rbind, all_detailed_results)

# Добавляем колонку с комбинацией для удобства
all_detailed$combo <- paste0("N", all_detailed$N_people, 
                             "_Q", all_detailed$N_questions)

# Переупорядочиваем колонки для удобства чтения
all_detailed <- all_detailed[, c("sim_id", "fit_id", "N_people", "N_questions", "combo",
                                 "success", "is_best_fit", "convergence_code", 
                                 "had_pdHess_RTMB_warning", "has_na_se", "objective_value",
                                 # Все 8 оценок
                                 "c_mu_est", "r_mu_est", "u_mu_est", "a_mu_est",
                                 "c_sd_est", "r_sd_est", "u_sd_est", "a_sd_est",
                                 # Все 8 SE
                                 "c_mu_se", "r_mu_se", "u_mu_se", "a_mu_se",
                                 "c_sd_se", "r_sd_se", "u_sd_se", "a_sd_se",
                                 # CI для средних
                                 "c_mu_in_ci", "r_mu_in_ci", "u_mu_in_ci", "a_mu_in_ci",
                                 # Стартовые значения
                                 "start_c_mu", "start_r_mu", "start_u_mu", "start_a_mu",
                                 "start_c_sd", "start_r_sd", "start_u_sd", "start_a_sd")]

# Сохранение сводных результатов в Excel
write.xlsx(final_summary, "simulation_summary.xlsx")

# Сохранение детальных результатов ВСЕХ фиттингов
write.xlsx(all_detailed, "simulation_detailed_results.xlsx")




library(dplyr)

# Загрузка данных (если уже есть)
# all_detailed <- read.xlsx("simulation_detailed_results.xlsx")

# Загрузка данных (если уже есть)
# all_detailed <- read.xlsx("simulation_detailed_results.xlsx")

# Функция для расчета относительного размаха для каждой симуляции
library(dplyr)
library(dplyr)

# Добавляем колонки с относительным размахом к all_detailed
all_detailed <- all_detailed %>%
  group_by(sim_id, combo) %>%
  mutate(
    # Относительный размах в процентах для каждого параметра
    rel_range_pct_c_mu = ifelse(abs(mean(c_mu_est, na.rm = TRUE)) > 1e-10,
                                (max(c_mu_est, na.rm = TRUE) - min(c_mu_est, na.rm = TRUE)) / 
                                  abs(mean(c_mu_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_r_mu = ifelse(abs(mean(r_mu_est, na.rm = TRUE)) > 1e-10,
                                (max(r_mu_est, na.rm = TRUE) - min(r_mu_est, na.rm = TRUE)) / 
                                  abs(mean(r_mu_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_u_mu = ifelse(abs(mean(u_mu_est, na.rm = TRUE)) > 1e-10,
                                (max(u_mu_est, na.rm = TRUE) - min(u_mu_est, na.rm = TRUE)) / 
                                  abs(mean(u_mu_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_a_mu = ifelse(abs(mean(a_mu_est, na.rm = TRUE)) > 1e-10,
                                (max(a_mu_est, na.rm = TRUE) - min(a_mu_est, na.rm = TRUE)) / 
                                  abs(mean(a_mu_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_c_sd = ifelse(abs(mean(c_sd_est, na.rm = TRUE)) > 1e-10,
                                (max(c_sd_est, na.rm = TRUE) - min(c_sd_est, na.rm = TRUE)) / 
                                  abs(mean(c_sd_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_r_sd = ifelse(abs(mean(r_sd_est, na.rm = TRUE)) > 1e-10,
                                (max(r_sd_est, na.rm = TRUE) - min(r_sd_est, na.rm = TRUE)) / 
                                  abs(mean(r_sd_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_u_sd = ifelse(abs(mean(u_sd_est, na.rm = TRUE)) > 1e-10,
                                (max(u_sd_est, na.rm = TRUE) - min(u_sd_est, na.rm = TRUE)) / 
                                  abs(mean(u_sd_est, na.rm = TRUE)) * 100, NA),
    rel_range_pct_a_sd = ifelse(abs(mean(a_sd_est, na.rm = TRUE)) > 1e-10,
                                (max(a_sd_est, na.rm = TRUE) - min(a_sd_est, na.rm = TRUE)) / 
                                  abs(mean(a_sd_est, na.rm = TRUE)) * 100, NA)
  ) %>%
  ungroup()

# Сохраняем обновленный data.frame
write.xlsx(all_detailed, "simulation_detailed_with_rel_range.xlsx")
