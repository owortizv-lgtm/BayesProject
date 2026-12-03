# GMRF en escala de grises: Gibbs (tablero de ajedrez) + MH(tau, lambda) ----------
# Condicionales en teoria.tex, \section{Escala de grises (no se re-derivan aquí):
#   X_i | . ~ N(m_i, v_i);  sigma2 | . ~ IG;  mu | . ~ N;
#   tau, lambda | . ∝ |Q|^(1/2) x núcleo Gamma  (MH en escala log), Q = tau I + lambda L.
# Solo define funciones; requiere source("01_grafo.R") antes (usa preparar_vecinos).
# Nada se ejecuta con source. Implementación solo en R (sin Rcpp).

# Barrido de Gibbs por tablero de ajedrez ----------
# X_i | . ~ N(m_i, v_i),  v_i = (1/sigma2 + tau + lambda d_i)^(-1),
#                         m_i = v_i (y_i/sigma2 + tau mu + lambda sum_{j in N_i} x_j).
# Los píxeles de un color no son vecinos: se generan todos a la vez con un rnorm().
# Los rnorm() salen en el mismo orden que en la antigua versión C++ (color 0 y luego 1,
# píxeles en orden creciente), así que con la misma semilla el resultado coincide.
barrido_gmrf <- function(x, vec, y, sigma2, mu, tau, lambda, n_barridos = 1) {
     ps <- 1 / sigma2; tm <- tau * mu
     # v_i y la parte de m_i que no depende de los vecinos: fijas durante el barrido
     fijo <- lapply(vec$color, function(cc) {
          v <- 1 / (ps + tau + lambda * cc$d)
          list(v = v, de = sqrt(v), b = y[cc$idx] * ps + tm)
     })
     z <- c(x, 0)                                     # z[P + 1] = píxel fantasma = 0
     for (b in seq_len(n_barridos)) {
          for (c in 1:2) {
               cc <- vec$color[[c]]; f <- fijo[[c]]
               s  <- z[cc$v1] + z[cc$v2] + z[cc$v3] + z[cc$v4]     # suma de vecinos
               z[cc$idx] <- rnorm(cc$n, mean = f$v * (f$b + lambda * s), sd = f$de)
          }
     }
     z[-length(z)]
}

# Forma cuadrática x' L x = sum_{i~j} (x_i - x_j)^2 (cada arista una vez) ----------
suma_dif2 <- function(x, vec) sum((x[vec$e1] - x[vec$e2])^2)

# Contaminación ----------
# y = x0 + N(0, sigma0^2), una realización con semilla declarada; sin recortar.
contaminar_gmrf <- function(x0, sigma0, seed) {
     set.seed(seed)
     x0 + rnorm(length(x0), mean = 0, sd = sigma0)
}

# Píxeles monitoreados ----------
# Fijados por posición antes de ver resultados (no dependen de la imagen ni de y):
# 4 esquinas, el centro y n_extra píxeles al azar con semilla declarada.
definir_pix_monitor <- function(M, N, n_extra = 7, seed = 4242) {
     set.seed(seed)
     fijos <- rbind(c(1, 1), c(M, 1), c(1, N), c(M, N), c(M %/% 2, N %/% 2))
     k_fij <- fijos[, 1] + (fijos[, 2] - 1) * M
     k_ext <- sample(setdiff(seq_len(M * N), k_fij), n_extra)
     k     <- c(k_fij, k_ext)
     data.frame(k = k, i = (k - 1) %% M + 1, j = (k - 1) %/% M + 1)
}

# log|Q| con Cholesky disperso ----------
# Q = lambda (L + (tau/lambda) I) => log|Q| = P log(lambda) + log|L + (tau/lambda) I|.
# La factorización simbólica de L se hace una vez (preparar_logdet); update() solo
# refactoriza numéricamente L + mult I. determinant(sqrt = FALSE) da log|A| (Matrix 1.7-6;
# verificado contra los autovalores analíticos de la malla).
preparar_logdet <- function(L) {
     Ls <- as(Matrix::forceSymmetric(L), "CsparseMatrix")   # dsCMatrix
     list(Ls = Ls, ch = Matrix::Cholesky(Ls, perm = TRUE, LDL = FALSE, super = FALSE,
                                         Imult = 1))
}
# Robustez: si la refactorización o el determinante fallan, avisan o no son finitos, se
# devuelve NA y el MH rechaza la propuesta (log_r = -Inf), contando el fallo.
logdet_Q <- function(fac, tau, lambda) {
     ld <- tryCatch({
          ch <- Matrix::update(fac$ch, fac$Ls, mult = tau / lambda)
          nrow(fac$Ls) * log(lambda) +
               as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = FALSE)$modulus)
     }, error = function(e) NA_real_, warning = function(w) NA_real_)   # p. ej., "not positive definite"
     if (is.finite(ld)) ld else NA_real_
}

# Log condicional completa en escala log (incluye el jacobiano log tau / log lambda) ----------
# tau:    0.5 log|Q| + a_t log tau - tau (b_t + 0.5 sum (x - mu)^2)
# lambda: 0.5 log|Q| + a_l log lambda - lambda (b_l + 0.5 x'Lx)
# (el exponente a - 1 de la Gamma más el jacobiano +1 da a).

# MCMC ----------
mcmc_gmrf <- function(y, g, n_iter, burn, hiper, ini, paso_ini = c(tau = 0.5, lambda = 0.5),
                      seed, adaptar = TRUE, n_ajuste = 50, pix_monitor, verbose = FALSE) {
     set.seed(seed)
     t0  <- proc.time()[["elapsed"]]
     P   <- g$P
     vec <- preparar_vecinos(g)                       # vecinos por color (una vez)
     fac <- preparar_logdet(g$L)
     h   <- hiper
     # valores iniciales declarados (nunca x0): x = ini$x (por defecto y) más, si
     # ini$sd_x > 0, ruido N(0, sd_x^2) generado aquí con la semilla de la cadena;
     # mu = ini$mu (por defecto mean(y)); sigma2, tau, lambda declarados.
     x <- if (is.null(ini$x)) y else ini$x
     if (!is.null(ini$sd_x) && ini$sd_x > 0) x <- x + rnorm(P, mean = 0, sd = ini$sd_x)
     mu <- if (is.null(ini$mu)) mean(y) else ini$mu
     sigma2 <- ini$sigma2; tau <- ini$tau; lambda <- ini$lambda
     paso <- paso_ini
     ld   <- logdet_Q(fac = fac, tau = tau, lambda = lambda)
     if (is.na(ld)) stop("log|Q| no finito en los valores iniciales.", call. = FALSE)
     fallos_chol <- c(tau = 0, lambda = 0)
     SIGMA2 <- MU <- TAU <- LAMBDA <- numeric(n_iter)
     X_MON  <- matrix(NA_real_, n_iter, length(pix_monitor),
                      dimnames = list(NULL, paste0("x", pix_monitor)))
     suma_x <- suma_x2 <- numeric(P)
     acept <- c(tau = 0, lambda = 0); acept_lote <- c(tau = 0, lambda = 0)
     for (t in 1:n_iter) {
          # 1) X | resto: un barrido de Gibbs por tablero de ajedrez
          x <- barrido_gmrf(x = x, vec = vec, y = y, sigma2 = sigma2, mu = mu,
                            tau = tau, lambda = lambda)
          # 2) sigma2 | resto ~ IG(a_s + P/2, b_s + 0.5 sum (y - x)^2)
          sigma2 <- 1 / rgamma(1, shape = h$a_s + P / 2, rate = h$b_s + 0.5 * sum((y - x)^2))
          # 3) mu | resto ~ N(m*, v*)
          v_mu <- 1 / (P * tau + 1 / h$s2_mu)
          mu   <- rnorm(1, mean = v_mu * (tau * sum(x) + h$m_mu / h$s2_mu), sd = sqrt(v_mu))
          # 4) tau | resto: MH con caminata aleatoria en log tau
          sc_tau <- h$b_t + 0.5 * sum((x - mu)^2)
          tau_p  <- exp(log(tau) + rnorm(1, mean = 0, sd = paso[["tau"]]))
          ld_p   <- logdet_Q(fac = fac, tau = tau_p, lambda = lambda)
          if (is.na(ld_p)) {
               log_r <- -Inf; fallos_chol[["tau"]] <- fallos_chol[["tau"]] + 1
          } else {
               log_r <- 0.5 * (ld_p - ld) + h$a_t * (log(tau_p) - log(tau)) - (tau_p - tau) * sc_tau
          }
          if (log(runif(1)) <= min(0, log_r)) {
               tau <- tau_p; ld <- ld_p
               acept_lote[["tau"]] <- acept_lote[["tau"]] + 1
               if (t > burn) acept[["tau"]] <- acept[["tau"]] + 1
          }
          # 5) lambda | resto: MH con caminata aleatoria en log lambda
          sc_lam <- h$b_l + 0.5 * suma_dif2(x = x, vec = vec)
          lam_p  <- exp(log(lambda) + rnorm(1, mean = 0, sd = paso[["lambda"]]))
          ld_p   <- logdet_Q(fac = fac, tau = tau, lambda = lam_p)
          if (is.na(ld_p)) {
               log_r <- -Inf; fallos_chol[["lambda"]] <- fallos_chol[["lambda"]] + 1
          } else {
               log_r <- 0.5 * (ld_p - ld) + h$a_l * (log(lam_p) - log(lambda)) -
                        (lam_p - lambda) * sc_lam
          }
          if (log(runif(1)) <= min(0, log_r)) {
               lambda <- lam_p; ld <- ld_p
               acept_lote[["lambda"]] <- acept_lote[["lambda"]] + 1
               if (t > burn) acept[["lambda"]] <- acept[["lambda"]] + 1
          }
          # calibración de los pasos solo en el calentamiento (objetivo 25-45 %)
          if (t %% n_ajuste == 0) {
               if (adaptar && t <= burn) {
                    tasa <- acept_lote / n_ajuste
                    fuera <- tasa < 0.25 | tasa > 0.45
                    paso[fuera] <- paso[fuera] * exp(2 * (tasa[fuera] - 0.35))
               }
               acept_lote[] <- 0
          }
          # almacenamiento (sumas en línea tras el calentamiento)
          SIGMA2[t] <- sigma2; MU[t] <- mu; TAU[t] <- tau; LAMBDA[t] <- lambda
          X_MON[t, ] <- x[pix_monitor]
          if (t > burn) { suma_x <- suma_x + x; suma_x2 <- suma_x2 + x^2 }
          if (verbose && t %% 500 == 0)
               cat(sprintf("iter %d | s2 = %.5f | mu = %.3f | tau = %.4f | lam = %.2f | pasos = %.3f, %.3f\n",
                           t, sigma2, mu, tau, lambda, paso[["tau"]], paso[["lambda"]]))
     }
     n_post <- n_iter - burn
     media  <- suma_x / n_post
     list(SIGMA2 = SIGMA2, MU = MU, TAU = TAU, LAMBDA = LAMBDA, X_MON = X_MON,
          media_x = media, var_x = pmax(suma_x2 / n_post - media^2, 0),
          tasa_acept = acept / n_post, paso_final = paso, fallos_chol = fallos_chol,
          tiempo = proc.time()[["elapsed"]] - t0,
          config = list(n_iter = n_iter, burn = burn, hiper = hiper,
                        ini = ini[setdiff(names(ini), "x")],   # sin el vector x inicial
                        x_ini_es_y = is.null(ini$x),
                        paso_ini = paso_ini, seed = seed, adaptar = adaptar,
                        n_ajuste = n_ajuste, pix_monitor = pix_monitor))
}

# Combinación de cadenas (ley de varianza total, pesos iguales) ----------
combinar_cadenas_gmrf <- function(cadenas) {
     Mm <- sapply(cadenas, `[[`, "media_x")
     Vv <- sapply(cadenas, `[[`, "var_x")
     x_hat <- rowMeans(Mm)
     list(x_hat = x_hat, sd_post = sqrt(rowMeans(Vv) + rowMeans((Mm - x_hat)^2)))
}

# Intervalos de los píxeles monitoreados (cadenas combinadas, post-burn) ----------
ic_pixeles_gmrf <- function(cadenas, pix, y) {
     post <- (cadenas[[1]]$config$burn + 1):cadenas[[1]]$config$n_iter
     Xm   <- do.call(rbind, lapply(cadenas, function(f) f$X_MON[post, , drop = FALSE]))
     cbind(pix, y = y[pix$k], media = colMeans(Xm),
           q2.5 = apply(Xm, 2, quantile, 0.025), q97.5 = apply(Xm, 2, quantile, 0.975))
}

# Media condicional E(X | y, theta) = Q_post^{-1} b (punto 4, solo ilustración) ----------
# Q_post = tau I + lambda L + I / sigma2, b = y / sigma2 + tau mu 1 (sistema disperso).
media_condicional_gmrf <- function(y, g, sigma2, mu, tau, lambda) {
     Qp <- Matrix::forceSymmetric(lambda * g$L + Matrix::Diagonal(g$P, tau + 1 / sigma2))
     as.vector(Matrix::solve(Qp, y / sigma2 + tau * mu))
}

# Métricas (única función, junto con contaminar, que recibe x0) ----------
# Sin recortar x_hat ni y.
metricas_gmrf <- function(x_hat, x0, y) {
     mse <- function(z) mean((z - x0)^2)
     snr <- function(z) 10 * log10(sum(x0^2) / sum((z - x0)^2))
     c(mse_restaurada = mse(x_hat), mse_y = mse(y),
       snr_restaurada = snr(x_hat), snr_y = snr(y))
}

# Diagnósticos ----------
# metricas_mcmc (ESS, EEMC, CVMC) tiene una sola fuente: 02_ising.R. Solo si no está
# cargada (p. ej., 21_piloto_gmrf.R no carga el Ising) se define aquí la misma función.
if (!exists("metricas_mcmc", mode = "function")) {
     metricas_mcmc <- function(x) {
          neff <- round(as.numeric(coda::effectiveSize(coda::mcmc(x))), 1)
          eemc <- stats::sd(x) / sqrt(neff)
          c(neff = neff, eemc = eemc, cvmc = eemc / abs(mean(x)))
     }
}

diagnosticos_gmrf <- function(cadenas) {
     post <- (cadenas[[1]]$config$burn + 1):cadenas[[1]]$config$n_iter
     pars <- c(sigma2 = "SIGMA2", mu = "MU", tau = "TAU", lambda = "LAMBDA")
     matriz <- function(f) sapply(pars, function(p) f[[p]][post])
     # resumen posterior con las cadenas combinadas
     resumen <- t(sapply(pars, function(p) {
          v <- unlist(lapply(cadenas, function(f) f[[p]][post]))
          c(media = mean(v), de = sd(v), q2.5 = unname(quantile(v, 0.025)),
            q97.5 = unname(quantile(v, 0.975)))
     }))
     # ESS, EEMC, CVMC por cadena
     por_cadena <- lapply(pars, function(p)
          t(sapply(cadenas, function(f) metricas_mcmc(f[[p]][post]))))
     # R-hat (3 cadenas)
     rhat <- NULL
     if (length(cadenas) >= 2) {
          lista <- coda::mcmc.list(lapply(cadenas, function(f) coda::mcmc(matriz(f))))
          rhat  <- coda::gelman.diag(lista, autoburnin = FALSE, multivariate = FALSE)$psrf
     }
     # Geweke (z por cadena, parte post-burn)
     geweke <- t(sapply(cadenas, function(f) coda::geweke.diag(coda::mcmc(matriz(f)))$z))
     list(resumen = resumen, por_cadena = por_cadena, rhat = rhat, geweke = geweke,
          ess_total = sapply(names(pars), function(p) sum(por_cadena[[p]][, "neff"])))
}
