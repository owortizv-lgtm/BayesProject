# Modelo de Ising: Gibbs (tablero de ajedrez) + exchange aproximado ----------
# Condicionales en teoria.tex, \section{Imagen binaria:
#   X_i | . ~ Bernoulli(sigma(eta_i)), eta_i = 2 beta S_i + y_i log((1 - rho) / rho)
#   rho | . ~ Beta(a_r + #{y != x}, b_r + #{y = x}) truncada en (0, 1/2)
#   beta | . ∝ beta^(a_b - 1) exp(-b_b beta) exp(beta S(x)) / Z(beta)  (exchange)
# Solo define funciones; requiere source("01_grafo.R") antes.
# Codificación: +1 = negro, -1 = blanco.

Rcpp::sourceCpp("src/ising.cpp")

# Contaminación ----------
# Cada píxel cambia de signo con probabilidad rho0 (una realización, semilla fija).
contaminar_ising <- function(x0, rho0, seed) {
     set.seed(seed)
     x0 * ifelse(runif(length(x0)) < rho0, -1, 1)
}

# Muestreo de rho (Beta truncada por inversión en escala log) ----------
# U ~ Unif(0, F(1/2)) => rho = F^{-1}(U); en log evita problemas si F(1/2) es pequeño.
rbeta_trunc_media <- function(a1, b1) {
     lF <- pbeta(0.5, shape1 = a1, shape2 = b1, log.p = TRUE)
     qbeta(log(runif(1)) + lF, shape1 = a1, shape2 = b1, log.p = TRUE)
}

# Comprobación del formato de A ----------
# Los barridos en C++ recorren A@p / A@i como lista completa de vecinos: A debe ser
# dgCMatrix (simétrica almacenada completa). Con dsCMatrix solo habría un triángulo.
chequear_A <- function(A) {
     if (!methods::is(A, "dgCMatrix"))
          stop("g$A debe ser 'dgCMatrix' (vecinos completos en formato CSC); se recibió '",
               class(A)[1], "'.", call. = FALSE)
     invisible(TRUE)
}

# MCMC ----------
mcmc_ising <- function(y, g, n_iter, burn, a_b = 2, b_b = 2, a_r = 1, b_r = 1,
                       delta = 0.05, K, beta0, rho_ini, seed, adaptar = TRUE,
                       n_ajuste = 50, verbose = FALSE) {
     set.seed(seed)
     t0  <- proc.time()[["elapsed"]]
     chequear_A(g$A)
     P   <- g$P
     Ap  <- g$A@p; Ai <- g$A@i
     col <- as.integer(colorear_tablero(g$M, g$N))
     h0  <- numeric(P)
     # valores iniciales: x desde y; beta, rho declarados (no desde la verdad)
     x <- y; beta <- beta0; rho <- rho_ini
     Sx <- estadistico_S(x = x, Ap = Ap, Ai = Ai)
     BETA <- RHO <- S <- numeric(n_iter)
     suma_x <- numeric(P)
     acept <- 0; acept_lote <- 0
     for (t in 1:n_iter) {
          # 1) X | resto: un barrido de Gibbs, h_i = 0.5 y_i log((1 - rho) / rho)
          x  <- barrido_ising(x = x, Ap = Ap, Ai = Ai, colores = col, beta = beta,
                              h = 0.5 * log((1 - rho) / rho) * y)
          Sx <- estadistico_S(x = x, Ap = Ap, Ai = Ai)
          # 2) rho | resto: Beta truncada en (0, 1/2)
          m   <- sum(x != y)
          rho <- rbeta_trunc_media(a1 = a_r + m, b1 = b_r + P - m)
          # 3) beta | x: exchange aproximado. La imagen auxiliar x* arranca desde el x
          #    actual y recibe K barridos con h = 0 (double Metropolis-Hastings, Liang
          #    2010): x* no es una muestra exacta de p(x | beta_p), por lo que el
          #    exchange es aproximado para todo K finito.
          beta_p <- beta + rnorm(1, mean = 0, sd = delta)
          if (beta_p > 0) {
               xs    <- barrido_ising(x = x, Ap = Ap, Ai = Ai, colores = col, beta = beta_p,
                                     h = h0, n_barridos = K)
               log_r <- dgamma(beta_p, shape = a_b, rate = b_b, log = TRUE) -
                        dgamma(beta, shape = a_b, rate = b_b, log = TRUE) +
                        (beta_p - beta) * (Sx - estadistico_S(x = xs, Ap = Ap, Ai = Ai))
               if (log(runif(1)) <= min(0, log_r)) {
                    beta <- beta_p
                    acept_lote <- acept_lote + 1
                    if (t > burn) acept <- acept + 1
               }
          }
          # calibración de delta solo en el calentamiento (objetivo 20-40 %)
          if (t %% n_ajuste == 0) {
               if (adaptar && t <= burn) {
                    tasa <- acept_lote / n_ajuste
                    if (tasa < 0.20 || tasa > 0.40) delta <- delta * exp(2 * (tasa - 0.30))
               }
               acept_lote <- 0
          }
          # almacenamiento
          BETA[t] <- beta; RHO[t] <- rho; S[t] <- Sx
          if (t > burn) suma_x <- suma_x + (x == 1)
          if (verbose && t %% 1000 == 0)
               cat(sprintf("iter %d | beta = %.3f | rho = %.3f | delta = %.4f\n",
                           t, beta, rho, delta))
     }
     pi_x <- suma_x / (n_iter - burn)
     list(BETA = BETA, RHO = RHO, S = S, pi = pi_x,
          x_hat = ifelse(pi_x > 0.5, 1, -1),
          tasa_acept = acept / (n_iter - burn), delta_final = delta,
          tiempo = proc.time()[["elapsed"]] - t0,
          config = list(n_iter = n_iter, burn = burn, a_b = a_b, b_b = b_b,
                        a_r = a_r, b_r = b_r, K = K, beta0 = beta0,
                        rho_ini = rho_ini, seed = seed, adaptar = adaptar))
}

# Métricas (única función, junto con contaminar, que recibe x0) ----------
metricas_ising <- function(x_hat, x0, y) {
     c(prop_recuperada = mean(x_hat == x0), referencia_y = mean(y == x0))
}

# Descomposición de E[rho | y] (evaluación posterior; recibe x0, no ajusta nada) ----------
# c = #{y != x0}/P; a = fracción de píxeles corruptos que X conserva iguales a y;
# b = fracción de píxeles limpios que X cambia. #{x != y}/P = c - a + b.
# Con pi_i = Pr(X_i = +1 | y) marginal, c - E[a] + E[b] = E[#{X != y} | y] / P,
# que debe aproximar la media posterior de rho (rho | x ~ Beta(a_r + m, b_r + P - m)).
descomponer_rho <- function(pi, y, x0) {
     P      <- length(y)
     p_igual <- ifelse(y == 1, pi, 1 - pi)          # Pr(X_i = y_i | y)
     corr   <- y != x0
     c_obs  <- mean(corr)
     E_a    <- sum(p_igual[corr]) / P
     E_b    <- sum(1 - p_igual[!corr]) / P
     c(c = c_obs, E_a = E_a, E_b = E_b, suma = c_obs - E_a + E_b)
}

# Comprobación sin verdad: S medio de las cadenas vs S(x_hat) ----------
# Ambos por arista; si x_hat es mucho más suave que las muestras, S(x_hat) > E[S].
comparar_S <- function(cadenas, x_hat, g) {
     chequear_A(g$A)
     burn <- cadenas[[1]]$config$burn
     post <- (burn + 1):cadenas[[1]]$config$n_iter
     n_ar <- nrow(g$aristas)
     c(S_medio_arista = mean(unlist(lapply(cadenas, function(f) f$S[post]))) / n_ar,
       S_xhat_arista  = estadistico_S(x = x_hat, Ap = g$A@p, Ai = g$A@i) / n_ar)
}

# Diagnósticos ----------
metricas_mcmc <- function(x) {
     neff <- round(as.numeric(coda::effectiveSize(coda::mcmc(x))), 1)
     eemc <- stats::sd(x) / sqrt(neff)
     c(neff = neff, eemc = eemc, cvmc = eemc / abs(mean(x)))
}

diagnosticos_ising <- function(cadenas) {
     burn <- cadenas[[1]]$config$burn
     post <- (burn + 1):cadenas[[1]]$config$n_iter
     pars <- c(beta = "BETA", rho = "RHO", S = "S")
     # resumen posterior con las cadenas combinadas
     resumen <- t(sapply(pars, function(p) {
          v <- unlist(lapply(cadenas, function(f) f[[p]][post]))
          c(media = mean(v), de = sd(v), q2.5 = unname(quantile(v, 0.025)),
            q97.5 = unname(quantile(v, 0.975)))
     }))
     # ESS, EEMC, CVMC por cadena
     por_cadena <- lapply(pars, function(p)
          t(sapply(cadenas, function(f) metricas_mcmc(f[[p]][post]))))
     # R-hat (requiere >= 2 cadenas; el proyecto usa 3)
     rhat <- NULL
     if (length(cadenas) >= 2) {
          lista <- coda::mcmc.list(lapply(cadenas, function(f)
               coda::mcmc(cbind(beta = f$BETA[post], rho = f$RHO[post], S = f$S[post]))))
          rhat <- coda::gelman.diag(lista, autoburnin = FALSE, multivariate = FALSE)$psrf
     }
     # Geweke (z por cadena; primeros 10 % vs últimos 50 % de la parte post-burn)
     geweke <- t(sapply(cadenas, function(f)
          coda::geweke.diag(coda::mcmc(cbind(beta = f$BETA[post], rho = f$RHO[post],
                                             S = f$S[post])))$z))
     list(resumen = resumen, por_cadena = por_cadena, rhat = rhat, geweke = geweke,
          ess_total = sapply(names(pars), function(p) sum(por_cadena[[p]][, "neff"])))
}

# Gibbs con beta y rho fijos (punto 4: influencia de beta; solo visualización) ----------
gibbs_ising_fijo <- function(y, g, beta, rho, n_iter, burn, seed) {
     set.seed(seed)
     chequear_A(g$A)
     Ap  <- g$A@p; Ai <- g$A@i
     col <- as.integer(colorear_tablero(g$M, g$N))
     h   <- 0.5 * log((1 - rho) / rho) * y
     x   <- y
     suma_x <- numeric(g$P)
     for (t in 1:n_iter) {
          x <- barrido_ising(x = x, Ap = Ap, Ai = Ai, colores = col, beta = beta, h = h)
          if (t > burn) suma_x <- suma_x + (x == 1)
     }
     pi_x <- suma_x / (n_iter - burn)
     list(pi = pi_x, x_hat = ifelse(pi_x > 0.5, 1, -1), beta = beta, rho = rho)
}
