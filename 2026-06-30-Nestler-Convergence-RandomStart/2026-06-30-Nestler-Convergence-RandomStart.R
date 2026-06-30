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
  run_single_fit <- function(fit_id) {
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
      c_est = numeric(1), 
      r_est = numeric(1), 
      u_est = numeric(1), 
      a_est = numeric(1),
      c_se = numeric(1), 
      r_se = numeric(1), 
      u_se = numeric(1), 
      a_se = numeric(1),
      c_in_ci = logical(1), 
      r_in_ci = logical(1), 
      u_in_ci = logical(1), 
      a_in_ci = logical(1),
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
    result$c_est <- NA
    result$r_est <- NA
    result$u_est <- NA
    result$a_est <- NA
    result$c_se <- NA
    result$r_se <- NA
    result$u_se <- NA
    result$a_se <- NA
    result$c_in_ci <- FALSE
    result$r_in_ci <- FALSE
    result$u_in_ci <- FALSE
    result$a_in_ci <- FALSE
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
      
      c_est <- summary_sdr[rownames(summary_sdr) == "c_mu", "Estimate"]
      r_est <- summary_sdr[rownames(summary_sdr) == "r_mu", "Estimate"]
      u_est <- summary_sdr[rownames(summary_sdr) == "u_mu", "Estimate"]
      a_est <- summary_sdr[rownames(summary_sdr) == "a_mu", "Estimate"]
      
      c_se <- summary_sdr[rownames(summary_sdr) == "c_mu", "Std. Error"]
      r_se <- summary_sdr[rownames(summary_sdr) == "r_mu", "Std. Error"]
      u_se <- summary_sdr[rownames(summary_sdr) == "u_mu", "Std. Error"]
      a_se <- summary_sdr[rownames(summary_sdr) == "a_mu", "Std. Error"]
      
      has_na_se <- any(is.na(c(c_se, r_se, u_se, a_se)))
      result$has_na_se <- has_na_se
      
      if(!result$had_pdHess_RTMB_warning && opt$convergence == 0 && !has_na_se) {
        result$success <- TRUE
      }
      
      result$c_est <- as.numeric(c_est)
      result$r_est <- as.numeric(r_est)
      result$u_est <- as.numeric(u_est)
      result$a_est <- as.numeric(a_est)
      result$c_se <- as.numeric(c_se)
      result$r_se <- as.numeric(r_se)
      result$u_se <- as.numeric(u_se)
      result$a_se <- as.numeric(a_se)
      
      c_ci_lower <- c_est - 1.96 * c_se
      c_ci_upper <- c_est + 1.96 * c_se
      r_ci_lower <- r_est - 1.96 * r_se
      r_ci_upper <- r_est + 1.96 * r_se
      u_ci_lower <- u_est - 1.96 * u_se
      u_ci_upper <- u_est + 1.96 * u_se
      a_ci_lower <- a_est - 1.96 * a_se
      a_ci_upper <- a_est + 1.96 * a_se
      
      result$c_in_ci <- (mu[1] >= c_ci_lower & mu[1] <= c_ci_upper)
      result$r_in_ci <- (mu[2] >= r_ci_lower & mu[2] <= r_ci_upper)
      result$u_in_ci <- (mu[3] >= u_ci_lower & mu[3] <= u_ci_upper)
      result$a_in_ci <- (mu[4] >= a_ci_lower & mu[4] <= a_ci_upper)
      
    }, error = function(e) {
      # Оставляем значения по умолчанию
    })
    
    return(result)
  }
  
  # Запускаем 3 фиттинга с разными стартовыми значениями
  fit_results <- list()
  for (fit_id in 1:3) {
    fit_results[[fit_id]] <- run_single_fit(fit_id)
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
        c_rel_bias = NA, c_coverage = NA,
        r_rel_bias = NA, r_coverage = NA,
        u_rel_bias = NA, u_coverage = NA,
        a_rel_bias = NA, a_coverage = NA
      ),
      details = all_fits
    ))
  }
  
  # Истинные значения
  true_values <- c(c = 0.50, r = 0.40, u = 0.25, a = 0.15)
  
  mean_objective <- mean(valid_sims$objective_value, na.rm = TRUE)
  
  bias_c <- mean(valid_sims$c_est, na.rm = TRUE) - true_values["c"]
  bias_r <- mean(valid_sims$r_est, na.rm = TRUE) - true_values["r"]
  bias_u <- mean(valid_sims$u_est, na.rm = TRUE) - true_values["u"]
  bias_a <- mean(valid_sims$a_est, na.rm = TRUE) - true_values["a"]
  
  rel_bias_c <- 100 * bias_c / true_values["c"]
  rel_bias_r <- 100 * bias_r / true_values["r"]
  rel_bias_u <- 100 * bias_u / true_values["u"]
  rel_bias_a <- 100 * bias_a / true_values["a"]
  
  coverage_c <- sum(valid_sims$c_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_r <- sum(valid_sims$r_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_u <- sum(valid_sims$u_in_ci, na.rm = TRUE) / n_valid * 100
  coverage_a <- sum(valid_sims$a_in_ci, na.rm = TRUE) / n_valid * 100
  
  cat("\n  РЕЗУЛЬТАТЫ (только для симуляций с валидными фиттами):\n")
  cat("    Валидных симуляций:", n_valid, "/", n_simulations, 
      "(", round(100*n_valid/n_simulations, 1), "%)\n")
  cat("    Среднее значение функции (лучший фит):", round(mean_objective, 2), "\n")
  cat("    Relative Bias (%): c=", round(rel_bias_c, 2), 
      ", r=", round(rel_bias_r, 2),
      ", u=", round(rel_bias_u, 2), 
      ", a=", round(rel_bias_a, 2), "\n")
  cat("    Coverage (%): c=", round(coverage_c, 1),
      ", r=", round(coverage_r, 1),
      ", u=", round(coverage_u, 1),
      ", a=", round(coverage_a, 1), "\n")
  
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
      c_rel_bias = round(rel_bias_c, 2),
      c_coverage = round(coverage_c, 1),
      r_rel_bias = round(rel_bias_r, 2),
      r_coverage = round(coverage_r, 1),
      u_rel_bias = round(rel_bias_u, 2),
      u_coverage = round(coverage_u, 1),
      a_rel_bias = round(rel_bias_a, 2),
      a_coverage = round(coverage_a, 1)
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
                                 "c_est", "r_est", "u_est", "a_est",
                                 "c_se", "r_se", "u_se", "a_se",
                                 "c_in_ci", "r_in_ci", "u_in_ci", "a_in_ci",
                                 "start_c_mu", "start_r_mu", "start_u_mu", "start_a_mu",
                                 "start_c_sd", "start_r_sd", "start_u_sd", "start_a_sd")]

# Сохранение сводных результатов в Excel
write.xlsx(final_summary, "simulation_summary.xlsx")

# Сохранение детальных результатов ВСЕХ фиттингов
write.xlsx(all_detailed, "simulation_detailed_results.xlsx")

cat("\n========================================\n")
cat("СОХРАНЕНИЕ РЕЗУЛЬТАТОВ\n")
cat("========================================\n")
cat("Сводные результаты сохранены в: simulation_summary.xlsx\n")
cat("Детальные результаты (", nrow(all_detailed), " записей, по 3 на симуляцию) сохранены в: simulation_detailed_results.xlsx\n")
cat("\nСтатистика по всем данным:\n")
cat("  Всего симуляций:", sum(final_summary$n_total), "\n")
cat("  Всего фиттингов:", nrow(all_detailed), "\n")
cat("  Успешных фиттингов:", sum(all_detailed$success), 
    "(", round(100*sum(all_detailed$success)/nrow(all_detailed), 1), "%)\n")

