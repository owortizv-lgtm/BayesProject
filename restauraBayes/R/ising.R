# Modelo de Ising: Gibbs (tablero de ajedrez) + exchange aproximado ----------
# Código movido sin cambios de lógica ni de orden de consumo del RNG desde 02_ising.R.
# Condicionales en teoria.tex, \section{Imagen binaria:
#   X_i | . ~ Bernoulli(sigma(eta_i)), eta_i = 2 beta S_i + y_i log((1 - rho) / rho)
#   rho | . ~ Beta(a_r + #{y != x}, b_r + #{y = x}) truncada en (0, 1/2)
#   beta | . ∝ beta^(a_b - 1) exp(-b_b beta) exp(beta S(x)) / Z(beta)  (exchange)
# Codificación: +1 = negro, -1 = blanco.

#' Barridos de Gibbs en C++ (Ising)
#'
#' `barrido_ising` aplica `n_barridos` barridos por tablero de ajedrez (color 0 y luego
#' color 1, píxeles en orden creciente) con
#' `P(X_i = +1 | .) = 1 / (1 + exp(-(2 beta S_i + 2 h_i)))`. Con
#' `h_i = 0.5 y_i log((1 - rho) / rho)` es la condicional de teoria.tex; con `h = 0` es el
#' Ising sin datos (imagen auxiliar del exchange). `estadistico_S` calcula
#' `S(x) = sum_{i~j} x_i x_j` (cada arista una vez). Usan el RNG de R.
#'
#' @param x Vector en \{-1, +1\} (orden por columnas).
#' @param Ap,Ai Punteros e índices (base 0) de `g$A` (`dgCMatrix`).
#' @param colores Entero 0/1 de [colorear_tablero()].
#' @param beta Parámetro de interacción.
#' @param h Campo externo por píxel.
#' @param n_barridos Número de barridos.
#' @return `barrido_ising`: copia actualizada de `x`. `estadistico_S`: escalar.
#' @name barrido_ising
NULL

# Contaminación ----------

#' Contaminación de la imagen binaria
#'
#' Cada píxel cambia de signo con probabilidad `rho0` (una realización, semilla fija).
#'
#' @param x0 Vector en \{-1, +1\}.
#' @param rho0 Probabilidad de cambio.
#' @param seed Semilla.
#' @return Vector contaminado.
#' @export
contaminar_ising <- function(x0, rho0, seed) {
     set.seed(seed)
     x0 * ifelse(runif(length(x0)) < rho0, -1, 1)
}

#' Beta truncada en (0, 1/2) por inversión en escala log
#'
#' `U ~ Unif(0, F(1/2))`, `rho = F^{-1}(U)`; en escala log evita problemas si `F(1/2)` es pequeño.
#'
#' @param a1,b1 Parámetros de forma.
#' @return Un valor en (0, 1/2).
#' @export
rbeta_trunc_media <- function(a1, b1) {
     lF <- pbeta(0.5, shape1 = a1, shape2 = b1, log.p = TRUE)
     qbeta(log(runif(1)) + lF, shape1 = a1, shape2 = b1, log.p = TRUE)
}

#' Comprobación del formato de A
#'
#' Los barridos en C++ recorren `A@p` / `A@i` como lista completa de vecinos: `A` debe
#' ser `dgCMatrix` (simétrica almacenada completa).
#'
#' @param A Matriz de adyacencia.
#' @return Invisible `TRUE` o error.
#' @export
chequear_A <- function(A) {
     if (!methods::is(A, "dgCMatrix"))
          stop("g$A debe ser 'dgCMatrix' (vecinos completos en formato CSC); se recibi\u00f3 '",
               class(A)[1], "'.", call. = FALSE)
     invisible(TRUE)
}

# MCMC ----------

#' MCMC del modelo de Ising (Gibbs + exchange aproximado)
#'
#' Por iteración: un barrido de Gibbs de `X` (tablero de ajedrez), `rho` de la Beta
#' truncada y `beta` por exchange aproximado (la imagen auxiliar arranca en el `x`
#' actual y recibe `K` barridos sin datos). `delta` se calibra cada `n_ajuste`
#' iteraciones solo durante el calentamiento (objetivo 20-40 %). Condicionales en
#' teoria.tex, sección Imagen binaria.
#'
#' @param y Vector contaminado en \{-1, +1\}.
#' @param g Grafo de [construir_grafo()].
#' @param n_iter,burn Iteraciones totales y de calentamiento.
#' @param a_b,b_b Previa Gamma(forma, tasa) de `beta`.
#' @param a_r,b_r Previa Beta de `rho`.
#' @param delta Paso inicial de la caminata aleatoria de `beta`.
#' @param K Barridos de la imagen auxiliar.
#' @param beta0,rho_ini Valores iniciales.
#' @param seed Semilla de la cadena (`set.seed(seed)` al inicio).
#' @param adaptar Calibrar `delta` en el calentamiento.
#' @param n_ajuste Tamaño del lote de calibración.
#' @param verbose Imprimir cada 1000 iteraciones.
#' @param progreso `NULL` o función `function(t)` llamada al final de cada iteración
#'   (la usa [restaurar()] para la barra; no debe consumir números aleatorios).
#' @return Lista con `BETA`, `RHO`, `S` (incluyen el calentamiento), `pi`, `x_hat`,
#'   `tasa_acept`, `delta_final`, `tiempo` y `config`.
#' @export
mcmc_ising <- function(y, g, n_iter, burn, a_b = 2, b_b = 2, a_r = 1, b_r = 1,
                       delta = 0.05, K, beta0, rho_ini, seed, adaptar = TRUE,
                       n_ajuste = 50, verbose = FALSE, progreso = NULL) {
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
          if (!is.null(progreso)) progreso(t)   # contador (no consume RNG)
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

#' Métricas del Ising
#'
#' Proporción de píxeles recuperados y la referencia de `y`. Recibe la imagen
#' original: solo para evaluar.
#'
#' @param x_hat Imagen restaurada en \{-1, +1\}.
#' @param x0 Imagen original en \{-1, +1\}.
#' @param y Imagen contaminada.
#' @return Vector `c(prop_recuperada, referencia_y)`.
#' @export
metricas_ising <- function(x_hat, x0, y) {
     c(prop_recuperada = mean(x_hat == x0), referencia_y = mean(y == x0))
}

#' Descomposición de E(rho | y)
#'
#' Evaluación posterior (recibe `x0`, no ajusta nada). `c = #{y != x0}/P`; `a` =
#' fracción de píxeles corruptos que X conserva iguales a y; `b` = fracción de píxeles
#' limpios que X cambia; `c - E[a] + E[b] = E[#{X != y} | y] / P`.
#'
#' @param pi Vector `Pr(X_i = +1 | y)`.
#' @param y Imagen contaminada.
#' @param x0 Imagen original.
#' @return Vector `c(c, E_a, E_b, suma)`.
#' @export
descomponer_rho <- function(pi, y, x0) {
     P      <- length(y)
     p_igual <- ifelse(y == 1, pi, 1 - pi)          # Pr(X_i = y_i | y)
     corr   <- y != x0
     c_obs  <- mean(corr)
     E_a    <- sum(p_igual[corr]) / P
     E_b    <- sum(1 - p_igual[!corr]) / P
     c(c = c_obs, E_a = E_a, E_b = E_b, suma = c_obs - E_a + E_b)
}

#' S medio de las cadenas frente a S(x_hat)
#'
#' Ambos por arista; si `x_hat` es mucho más suave que las muestras, `S(x_hat) > E[S]`.
#' No usa la imagen original.
#'
#' @param cadenas Lista de salidas de [mcmc_ising()].
#' @param x_hat Imagen restaurada.
#' @param g Grafo.
#' @return Vector `c(S_medio_arista, S_xhat_arista)`.
#' @export
comparar_S <- function(cadenas, x_hat, g) {
     chequear_A(g$A)
     burn <- cadenas[[1]]$config$burn
     post <- (burn + 1):cadenas[[1]]$config$n_iter
     n_ar <- nrow(g$aristas)
     c(S_medio_arista = mean(unlist(lapply(cadenas, function(f) f$S[post]))) / n_ar,
       S_xhat_arista  = estadistico_S(x = x_hat, Ap = g$A@p, Ai = g$A@i) / n_ar)
}

#' Diagnósticos del Ising
#'
#' Resumen posterior con las cadenas combinadas, ESS/EEMC/CVMC por cadena
#' ([metricas_mcmc()]), R-hat (`coda::gelman.diag`, >= 2 cadenas) y Geweke.
#'
#' @param cadenas Lista de salidas de [mcmc_ising()].
#' @return Lista con `resumen`, `por_cadena`, `rhat`, `geweke` y `ess_total`.
#' @export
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

#' Gibbs del Ising con beta y rho fijos
#'
#' Solo para visualizar la influencia de `beta` (punto 4 del caso).
#'
#' @param y Imagen contaminada.
#' @param g Grafo.
#' @param beta,rho Valores fijos.
#' @param n_iter,burn Iteraciones.
#' @param seed Semilla.
#' @return Lista con `pi`, `x_hat`, `beta`, `rho`.
#' @export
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
