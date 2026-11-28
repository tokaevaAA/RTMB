library("RTMB")
library("numDeriv")   # для проверки градиента (опционально)

data(arnold2013, package = "TreeBUGS")
d.encoding <- subset(arnold2013, group == "encoding")
freq_cols <- c("EE", "EN", "EU", "NE", "NN", "NU", "UE", "UN", "UU")
d.encoding[freq_cols] <- d.enc[freq_cols] * 100

dfE <- as.matrix(d.encoding[, c("EE", "EN", "EU")])
dfN <- as.matrix(d.encoding[, c("NE", "NN", "NU")])
dfU <- as.matrix(d.encoding[, c("UE", "UN", "UU")])

dlist <- list(data1 = dfE, data2 = dfN, data3 = dfU)
nsubj <- nrow(dfE)

# ---------- начальные значения ----------
# нижнетреугольная матрица L (4x4), диагональ = 1 (SD на пробит-шкале ~ 1)
L0 <- diag(4)
L0[lower.tri(L0)] <- 0

parameters <- list(
  b_mu  = 0,
  d2_mu = 0,
  D3_mu = 0,
  g_mu  = 0,
  L     = L0          # 4x4 нижнетреугольная
)

# ---------- функция отрицательного лог-правдоподобия ----------
fmulti <- function(parms) {
  getAll(dlist, parms, warn = FALSE)
  
  nll <- 0
  
  # --- многомерное нормальное через Холецкого ---
  # L уже в parms$L (нижнетреугольная, диагональ > 0)
  # Собираем матрицу случайных эффектов U: nsubj x 4
  U <- cbind(b_u, d2_u, D3_u, g_u)                 # nsubj x 4
  mu <- c(b_mu, d2_mu, D3_mu, g_mu)                # длина 4
  # центрируем
  Uc <- sweep(U, 2, mu, "-")                       # nsubj x 4
  # решаем L Z = Uc^T  =>  Z = L^{-1} Uc^T
  # в RTMB можно использовать solve() для треугольной матрицы
  Z <- t(solve(L, t(Uc)))                          # nsubj x 4
  # лог-плотность: -0.5*sum(Z^2) - nsubj*sum(log(diag(L))) - const
  nll <- nll + 0.5 * sum(Z^2) + nsubj * sum(log(diag(L)))
  
  # --- пробит-преобразование ---
  b  <- pnorm(b_u)
  d2 <- pnorm(d2_u)
  D3 <- pnorm(D3_u)
  g  <- pnorm(g_u)
  
  # --- вероятности категорий (2HTSM с D1=D2=D3, d1=d2, a=g) ---
  prob1 <- D3*d2 + D3*(1-d2)*g + (1-D3)*b*g
  prob2 <- (1-D3)*(1-b)
  prob3 <- D3*(1-d2)*(1-g) + (1-D3)*b*(1-g)
  prob4 <- (1-D3)*b*g
  prob5 <- D3 + (1-D3)*(1-b)
  prob6 <- (1-D3)*b*(1-g)
  prob7 <- D3*(1-d2)*g + (1-D3)*b*g
  prob8 <- (1-D3)*(1-b)
  prob9 <- D3*d2 + D3*(1-d2)*(1-g) + (1-D3)*b*(1-g)
  
  for (i in 1:nrow(data1)) {
    nll <- nll - dmultinom(x = data1[i,], prob = c(prob1[i], prob2[i], prob3[i]), log = TRUE)
    nll <- nll - dmultinom(x = data2[i,], prob = c(prob4[i], prob5[i], prob6[i]), log = TRUE)
    nll <- nll - dmultinom(x = data3[i,], prob = c(prob7[i], prob8[i], prob9[i]), log = TRUE)
  }
  nll
}

fmulti(parameters)   # проверка, что функция считается

# ---------- оптимизация ----------
obj <- MakeADFun(
  fmulti, parameters,
  random = c("b_u", "d2_u", "D3_u", "g_u")
)
opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(eval.max = 1000, iter.max = 1000))

# ---------- дельта-метод для SD и корреляций ----------
# REPORT() сообщает в sdreport производные от l к SD и R
report <- function(parms) {
  getAll(dlist, parms, warn = FALSE)
  L <- parms$L
  # SD = sqrt(сумма квадратов строк L)
  sd_vec <- sqrt(rowSums(L^2))
  # корреляции
  R <- matrix(0, 4, 4)
  for (i in 1:4) for (j in 1:4) {
    if (i == j) R[i, j] <- 1
    else R[i, j] <- sum(L[i, ] * L[j, ]) / (sd_vec[i] * sd_vec[j])
  }
  list(
    sd_b  = sd_vec[1], sd_d2 = sd_vec[2], sd_D3 = sd_vec[3], sd_g = sd_vec[4],
    R_b_d2  = R[1, 2], R_b_D3  = R[1, 3], R_b_g   = R[1, 4],
    R_d2_D3 = R[2, 3], R_d2_g  = R[2, 4], R_D3_g  = R[3, 4]
  )
}
obj$env$report <- report

sdr <- sdreport(obj, getReportCovariance = TRUE)

# ---------- вывод ----------
cat("\n--- Fixed effects (mu, probit scale) ---\n")
print(round(sdr$par.fixed, 3))

cat("\n--- SD and correlations (delta method) ---\n")
rep_est <- sdr$report
rep_sd  <- sqrt(diag(sdr$cov[names(rep_est), names(rep_est), drop = FALSE]))
out <- data.frame(
  parameter = names(rep_est),
  estimate  = as.numeric(rep_est),
  SE        = as.numeric(rep_sd)
)
print(out, row.names = FALSE)

sdr
