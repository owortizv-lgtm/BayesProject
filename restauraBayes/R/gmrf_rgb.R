# GMRF multivariado RGB: Gibbs (X_i, Sigma, mu, Omega) + MH(lambda) ----------
# Código movido sin cambios de lógica ni de orden de consumo del RNG desde 04_gmrf_rgb.R.
# Condicionales en teoria.tex, \section{Imagen RGB (no se re-derivan aquí):
#   X_i | . ~ N_3(mu_i*, Sigma_i*);  Sigma | . ~ IW_3;  mu | . ~ N_3;  Omega | . ~ W_3;
#   lambda | . ∝ |I_P + lambda L|^(3/2) lambda^(a_l - 1) exp{-lambda [b_l + tr(Z L Z' Omega) / 2]}.
# Parametrización (teoria.tex): W_3(nu, S) con E = nu S (stats::rWishart);
# IW_3(nu, S) con densidad ∝ |Sigma|^{-(nu+4)/2} exp{-tr(S Sigma^{-1})/2}, E = S / (nu - 4).
# Representación: X, Y son matrices P x 3 (filas = píxeles en orden por columnas,
# columnas R, G, B). Nunca se construye la matriz 3P x 3P dentro del MCMC; se usan
# X' L X (3 x 3) y |Q| = |I_P + lambda L|^3 |Omega|^P.

#' Barrido de Gibbs en C++ (GMRF RGB)
#'
#' `barrido_gmrf_rgb`: `X_i | . ~ N_3(mu_i*, Sigma_i*)`,
#' `Sigma_i* = [Sigma^{-1} + (1 + lambda d_i) Omega]^{-1}`,
#' `mu_i* = Sigma_i* [Sigma^{-1} y_i + Omega (mu + lambda sum_{j in N_i} x_j)]`, por
#' tablero de ajedrez; en cada píxel se generan `z_1, z_2, z_3 ~ N(0, 1)` en ese orden.
#' `cruz_dif_rgb`: `X' L X = sum_{i~j} (x_i - x_j)(x_i - x_j)'` (3 x 3).
#'
#' @param X,Y Matrices `P x 3`.
#' @param Ap,Ai Punteros e índices (base 0) de `g$A`.
#' @param colores Entero 0/1 de [colorear_tablero()].
#' @param d Grados.
#' @param Sigma_inv,Omega Matrices 3 x 3.
#' @param mu Vector de longitud 3.
#' @param lambda Parámetro de suavidad.
#' @param n_barridos Número de barridos.
#' @return Copia actualizada de `X` o matriz 3 x 3.
#' @name barrido_gmrf_rgb
NULL

# Contaminación ----------

#' Contaminación gaussiana (RGB)
#'
#' `Y = X0 + N_3(0, sigma0^2 I_3)` por píxel, una realización con semilla declarada; sin recortar.
#'
#' @param X0 Matriz `P x 3`.
#' @param sigma0 Desviación estándar del ruido.
#' @param seed Semilla.
#' @return Matriz `P x 3`.
#' @export
contaminar_rgb <- function(X0, sigma0, seed) {
     set.seed(seed)
     X0 + matrix(rnorm(length(X0), mean = 0, sd = sigma0), nrow(X0), ncol(X0))
}

# Wishart y Wishart Inversa (parametrización de teoria.tex) ----------

#' Wishart, Wishart Inversa y utilidades 3 x 3
#'
#' `rwishart3(nu, S)`: `W_3(nu, S)` con `E = nu S`. `riwishart3(nu, S)`: `IW_3(nu, S)`
#' con densidad proporcional a `|Sigma|^{-(nu+4)/2} exp{-tr(S Sigma^{-1})/2}`.
#' `simetrizar` promedia con la transpuesta; `vech3` extrae el triángulo inferior y
#' `nom_vech3` da sus nombres.
#'
#' @param nu Grados de libertad.
#' @param S Matriz de escala 3 x 3.
#' @param p Prefijo de los nombres.
#' @return Matriz 3 x 3, vector o nombres.
#' @export
rwishart3  <- function(nu, S) stats::rWishart(n = 1, df = nu, Sigma = S)[, , 1]

#' @rdname rwishart3
#' @export
riwishart3 <- function(nu, S) solve(stats::rWishart(n = 1, df = nu, Sigma = solve(S))[, , 1])

#' @rdname rwishart3
#' @export
simetrizar <- function(S) (S + t(S)) / 2

#' log|I_P + lambda L| con Cholesky disperso (RGB)
#'
#' `log|I_P + lambda L| = P log(lambda) + log|L + I / lambda|`. Factorización simbólica
#' (supernodal) de `L` una vez; `update()` refactoriza. Si falla o no es finito: `NA`.
#'
#' @param L Laplaciano.
#' @param fac Salida de `preparar_logdet_rgb`.
#' @param lambda Parámetro.
#' @return Lista o escalar.
#' @export
preparar_logdet_rgb <- function(L) {
     Ls <- as(Matrix::forceSymmetric(L), "CsparseMatrix")
     list(Ls = Ls, ch = Matrix::Cholesky(Ls, perm = TRUE, LDL = FALSE, super = TRUE,
                                         Imult = 1))
}

#' @rdname preparar_logdet_rgb
#' @export
logdet_M <- function(fac, lambda) {
     ld <- tryCatch({
          ch <- Matrix::update(fac$ch, fac$Ls, mult = 1 / lambda)
          nrow(fac$Ls) * log(lambda) +
               as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = FALSE)$modulus)
     }, error = function(e) NA_real_, warning = function(w) NA_real_)
     if (is.finite(ld)) ld else NA_real_
}

#' @rdname rwishart3
#' @export
vech3     <- function(S) S[lower.tri(S, diag = TRUE)]

#' @rdname rwishart3
#' @export
nom_vech3 <- function(p) paste0(p, c("11", "21", "31", "22", "32", "33"))

#' Log-cociente del movimiento de escala lambda-Omega
#'
#' Movimiento de grupo (Liu y Sabatti, 2000): con X, mu, Sigma fijos,
#' `lambda' = lambda e^eps`, `Omega' = e^{-eps} Omega`. Exacto. Con
#' `A = S_om^{-1} + Z Z'`:
#' `log_r = 1.5 [ld_p - ld] + (a_l - 1.5 (P + nu_om)) eps - b_l lambda (e^eps - 1) - 0.5 (e^{-eps} - 1) tr(A Omega)`.
#'
#' @param eps Propuesta en escala log.
#' @param ld,ld_p `log|I + lambda L|` actual y propuesto.
#' @param lambda Valor actual.
#' @param trAO `tr(A Omega)`.
#' @param P Número de píxeles.
#' @param h Hiperparámetros.
#' @return Escalar.
#' @export
log_r_escala <- function(eps, ld, ld_p, lambda, trAO, P, h) {
     1.5 * (ld_p - ld) + (h$a_l - 1.5 * (P + h$nu_om)) * eps -
          h$b_l * lambda * (exp(eps) - 1) - 0.5 * (exp(-eps) - 1) * trAO
}

#' Criterio de convergencia declarado (RGB)
#'
#' ESS combinado (3 cadenas, post-burn) >= 400 y cota superior del R-hat < 1.05 para
#' los 6 elementos de `lambda Omega`, los 6 de `Sigma` y los 3 de `mu`.
#'
#' @format Vector de caracteres con los 15 nombres de parámetros.
#' @export
crit_rgb <- c(paste0("lw", c("11", "21", "31", "22", "32", "33")), nom_vech3("s"),
              "mu_R", "mu_G", "mu_B")

# MCMC ----------

#' MCMC del GMRF RGB (Gibbs + MH(lambda) + movimiento de escala)
#'
#' Orden por iteración: X (C++), Sigma (IW), mu (N_3), Omega (W_3), lambda (MH en log
#' lambda) y movimiento de escala (lambda, Omega) (MH). Pasos calibrados solo en el
#' calentamiento (objetivo 25-50 %). Condicionales en teoria.tex, sección Imagen RGB.
#'
#' Puntos de control: si `ckpt` (ruta .rds) no es `NULL`, cada `cada_ckpt` iteraciones
#' se guarda el estado completo (incluido el RNG) con escritura atómica. Con
#' `reanudar = TRUE` y un checkpoint compatible (misma firma) se continúa en `t + 1` y
#' la cadena es idéntica a la ininterrumpida. Al terminar, si `borrar_ckpt = TRUE` se
#' borra el checkpoint; si es `FALSE` se reemplaza por el resultado completo.
#' `parar_en` (solo pruebas) guarda el checkpoint en esa iteración y devuelve `NULL`.
#'
#' @param Y Matriz `P x 3` contaminada (sin recortar).
#' @param g Grafo.
#' @param n_iter,burn Iteraciones totales y de calentamiento.
#' @param hiper Lista `nu_e, S_e, m_mu, V_mu, nu_om, S_om, a_l, b_l`.
#' @param ini Lista `Sigma, Omega, mu, lambda` y opcionalmente `X` (por defecto `Y`) y `sd_x`.
#' @param paso_ini Pasos iniciales `c(lambda, escala)`.
#' @param seed Semilla de la cadena.
#' @param adaptar,n_ajuste Calibración de los pasos.
#' @param pix_monitor Índices de los píxeles monitoreados.
#' @param verbose Imprimir cada 500 iteraciones.
#' @param ckpt,cada_ckpt,reanudar,id_ckpt,borrar_ckpt,parar_en Puntos de control.
#' @param progreso `NULL` o función `function(t)` (no debe consumir RNG).
#' @return Lista con `SIGMA`, `OMEGA`, `MU`, `LAMBDA`, `X_MON` (incluyen el
#'   calentamiento), `media_x`, `var_x`, `tasa_acept`, `paso_final`, `fallos_chol`,
#'   `tiempo`, `reanudada_en` y `config`.
#' @export
mcmc_rgb <- function(Y, g, n_iter, burn, hiper, ini,
                     paso_ini = c(lambda = 0.5, escala = 0.5), seed, adaptar = TRUE,
                     n_ajuste = 50, pix_monitor, verbose = FALSE,
                     ckpt = NULL, cada_ckpt = 10000, reanudar = TRUE, id_ckpt = "",
                     borrar_ckpt = TRUE, parar_en = NULL, progreso = NULL) {
     set.seed(seed)
     t0  <- proc.time()[["elapsed"]]
     firma <- list(id = id_ckpt, seed = seed, n_iter = n_iter, burn = burn, hiper = hiper,
                   ini = ini[setdiff(names(ini), "X")],
                   X_ini = if (is.null(ini$X)) NULL else c(sum(ini$X), sum(ini$X^2)),
                   paso_ini = paso_ini, adaptar = adaptar, n_ajuste = n_ajuste,
                   pix_monitor = pix_monitor, P = g$P,
                   Y = c(sum(Y), sum(Y^2), Y[1, ], Y[nrow(Y), ]))
     est <- NULL
     if (!is.null(ckpt) && reanudar && file.exists(ckpt)) {
          est <- tryCatch(readRDS(ckpt), error = function(e) NULL)
          if (is.null(est) || !identical(est$firma, firma)) {
               if (verbose) cat("Checkpoint incompatible o ilegible; se empieza de cero.\n")
               est <- NULL
          } else if (isTRUE(est$completo)) {
               return(est$resultado)
          }
     }
     if (!methods::is(g$A, "dgCMatrix")) stop("g$A debe ser 'dgCMatrix'.", call. = FALSE)
     P   <- g$P
     Ap  <- g$A@p; Ai <- g$A@i
     col <- as.integer(colorear_tablero(g$M, g$N))
     fac <- preparar_logdet_rgb(g$L)
     h   <- hiper
     iV_mu <- solve(h$V_mu); iS_om <- solve(h$S_om)
     # valores iniciales declarados (nunca X0): X = ini$X (por defecto Y) más, si
     # ini$sd_x > 0, ruido N(0, sd_x^2) generado aquí con la semilla de la cadena
     X <- if (is.null(ini$X)) Y else ini$X
     if (!is.null(ini$sd_x) && ini$sd_x > 0) X <- X + rnorm(length(X), mean = 0, sd = ini$sd_x)
     Sigma <- ini$Sigma; Omega <- ini$Omega; mu <- ini$mu; lambda <- ini$lambda
     paso  <- paso_ini
     ld    <- logdet_M(fac = fac, lambda = lambda)
     if (is.na(ld)) stop("log|I + lambda L| no finito en el valor inicial.", call. = FALSE)
     fallos_chol <- 0
     SIGMA  <- matrix(NA_real_, n_iter, 6, dimnames = list(NULL, nom_vech3("s")))
     OMEGA  <- matrix(NA_real_, n_iter, 6, dimnames = list(NULL, nom_vech3("w")))
     MU     <- matrix(NA_real_, n_iter, 3, dimnames = list(NULL, c("R", "G", "B")))
     LAMBDA <- numeric(n_iter)
     X_MON  <- matrix(NA_real_, n_iter, 3 * length(pix_monitor),
                      dimnames = list(NULL, paste0(rep(c("R", "G", "B"), each = length(pix_monitor)),
                                                   "_", pix_monitor)))
     suma_x <- suma_x2 <- matrix(0, P, 3)
     acept <- c(lambda = 0, escala = 0); acept_lote <- c(lambda = 0, escala = 0)
     t_ini <- 1; tiempo_previo <- 0
     if (!is.null(est)) {
          # reanudación: estado en la iteración est$t y RNG tal como quedó en ese momento
          X <- est$X; Sigma <- est$Sigma; mu <- est$mu; Omega <- est$Omega
          lambda <- est$lambda; ld <- est$ld; paso <- est$paso
          acept <- est$acept; acept_lote <- est$acept_lote; fallos_chol <- est$fallos_chol
          suma_x <- est$suma_x; suma_x2 <- est$suma_x2
          filas <- seq_len(est$t)
          SIGMA[filas, ] <- est$SIGMA; OMEGA[filas, ] <- est$OMEGA; MU[filas, ] <- est$MU
          LAMBDA[filas] <- est$LAMBDA; X_MON[filas, ] <- est$X_MON
          t_ini <- est$t + 1; tiempo_previo <- est$tiempo
          do.call(RNGkind, as.list(est$rng_kind))
          assign(".Random.seed", est$rng_seed, envir = globalenv())
          if (verbose) cat(sprintf("Reanudando desde la iteraci\u00f3n %d.\n", est$t))
          rm(est)
     }
     guardar_ckpt <- function(t) {
          filas  <- seq_len(t)
          estado <- list(firma = firma, completo = FALSE, t = t, X = X, Sigma = Sigma, mu = mu,
                         Omega = Omega, lambda = lambda, ld = ld, paso = paso, acept = acept,
                         acept_lote = acept_lote, fallos_chol = fallos_chol,
                         suma_x = suma_x, suma_x2 = suma_x2,
                         SIGMA = SIGMA[filas, , drop = FALSE], OMEGA = OMEGA[filas, , drop = FALSE],
                         MU = MU[filas, , drop = FALSE], LAMBDA = LAMBDA[filas],
                         X_MON = X_MON[filas, , drop = FALSE],
                         rng_kind = RNGkind(), rng_seed = get(".Random.seed", envir = globalenv()),
                         tiempo = tiempo_previo + proc.time()[["elapsed"]] - t0)
          tmp <- paste0(ckpt, ".tmp")
          saveRDS(estado, tmp, compress = FALSE)
          file.rename(tmp, ckpt)
     }
     for (t in seq.int(t_ini, length.out = max(0, n_iter - t_ini + 1))) {
          # 1) X | resto: un barrido de Gibbs por tablero de ajedrez (C++)
          X <- barrido_gmrf_rgb(X = X, Ap = Ap, Ai = Ai, colores = col, Y = Y, d = g$d,
                                Sigma_inv = simetrizar(solve(Sigma)), Omega = Omega,
                                mu = mu, lambda = lambda)
          # 2) Sigma | resto ~ IW_3(nu_e + P, S_e + sum (y_i - x_i)(y_i - x_i)')
          Sigma <- simetrizar(riwishart3(nu = h$nu_e + P, S = h$S_e + crossprod(Y - X)))
          # 3) mu | resto ~ N_3(m*, V*)
          V_s <- simetrizar(solve(iV_mu + P * Omega))
          m_s <- V_s %*% (Omega %*% colSums(X) + iV_mu %*% h$m_mu)
          mu  <- as.vector(m_s + t(chol(V_s)) %*% rnorm(3))
          # 4) Omega | resto ~ W_3(P + nu_om, [S_om^{-1} + Z (I + lambda L) Z']^{-1})
          XLX   <- cruz_dif_rgb(X = X, Ap = Ap, Ai = Ai)            # X' L X = Z' L Z
          Zc    <- sweep(X, 2, mu)
          Omega <- simetrizar(rwishart3(nu = P + h$nu_om,
                                        S = simetrizar(solve(iS_om + crossprod(Zc) + lambda * XLX))))
          # 5) lambda | resto: MH con caminata aleatoria en log lambda
          sc_lam <- h$b_l + 0.5 * sum(XLX * Omega)                   # tr(X'LX Omega)
          lam_p  <- exp(log(lambda) + rnorm(1, mean = 0, sd = paso[["lambda"]]))
          ld_p   <- logdet_M(fac = fac, lambda = lam_p)
          if (is.na(ld_p)) {
               log_r <- -Inf; fallos_chol <- fallos_chol + 1
          } else {
               log_r <- 1.5 * (ld_p - ld) + h$a_l * (log(lam_p) - log(lambda)) -
                        (lam_p - lambda) * sc_lam
          }
          if (log(runif(1)) <= min(0, log_r)) {
               lambda <- lam_p; ld <- ld_p
               acept_lote[["lambda"]] <- acept_lote[["lambda"]] + 1
               if (t > burn) acept[["lambda"]] <- acept[["lambda"]] + 1
          }
          # 6) movimiento de escala (lambda, Omega) -> (lambda e^eps, e^{-eps} Omega)
          eps   <- rnorm(1, mean = 0, sd = paso[["escala"]])
          lam_p <- lambda * exp(eps)
          ld_p  <- logdet_M(fac = fac, lambda = lam_p)
          if (is.na(ld_p)) {
               log_r <- -Inf; fallos_chol <- fallos_chol + 1
          } else {
               trAO  <- sum((iS_om + crossprod(Zc)) * Omega)             # tr(A Omega)
               log_r <- log_r_escala(eps = eps, ld = ld, ld_p = ld_p, lambda = lambda,
                                     trAO = trAO, P = P, h = h)
          }
          if (log(runif(1)) <= min(0, log_r)) {
               lambda <- lam_p; Omega <- exp(-eps) * Omega; ld <- ld_p
               acept_lote[["escala"]] <- acept_lote[["escala"]] + 1
               if (t > burn) acept[["escala"]] <- acept[["escala"]] + 1
          }
          # calibración de los pasos solo en el calentamiento (objetivo 25-50 %)
          if (t %% n_ajuste == 0) {
               if (adaptar && t <= burn) {
                    tasa  <- acept_lote / n_ajuste
                    fuera <- tasa < 0.25 | tasa > 0.50
                    paso[fuera] <- paso[fuera] * exp(2 * (tasa[fuera] - 0.375))
               }
               acept_lote[] <- 0
          }
          # almacenamiento (sumas en línea tras el calentamiento)
          SIGMA[t, ] <- vech3(Sigma); OMEGA[t, ] <- vech3(Omega)
          MU[t, ] <- mu; LAMBDA[t] <- lambda
          X_MON[t, ] <- as.vector(X[pix_monitor, ])
          if (t > burn) { suma_x <- suma_x + X; suma_x2 <- suma_x2 + X^2 }
          if (verbose && t %% 500 == 0)
               cat(sprintf("iter %d | sd(Sigma) = %s | lam = %.1f | diag(Omega) = %s | pasos = %.3f, %.3f\n",
                           t, paste(sprintf("%.4f", sqrt(diag(Sigma))), collapse = ","), lambda,
                           paste(sprintf("%.2f", diag(Omega)), collapse = ","), paso[["lambda"]], paso[["escala"]]))
          if (!is.null(progreso)) progreso(t)   # contador (no consume RNG)
          # punto de control (no consume números aleatorios)
          if (!is.null(ckpt) && (t %% cada_ckpt == 0 || (!is.null(parar_en) && t == parar_en)) &&
              t < n_iter) {
               guardar_ckpt(t)
               if (!is.null(parar_en) && t == parar_en) return(invisible(NULL))
          }
     }
     n_post <- n_iter - burn
     media  <- suma_x / n_post
     res <- list(SIGMA = SIGMA, OMEGA = OMEGA, MU = MU, LAMBDA = LAMBDA, X_MON = X_MON,
                 media_x = media, var_x = pmax(suma_x2 / n_post - media^2, 0),
                 tasa_acept = acept / n_post, paso_final = paso, fallos_chol = fallos_chol,
                 tiempo = tiempo_previo + proc.time()[["elapsed"]] - t0,
                 reanudada_en = if (t_ini > 1) t_ini else NULL,
                 config = list(n_iter = n_iter, burn = burn, hiper = hiper,
                               ini = ini[setdiff(names(ini), "X")],   # sin la matriz X inicial
                               X_ini_es_y = is.null(ini$X),
                               paso_ini = paso_ini, seed = seed, adaptar = adaptar,
                               n_ajuste = n_ajuste, pix_monitor = pix_monitor))
     if (!is.null(ckpt)) {
          if (borrar_ckpt) {
               if (file.exists(ckpt)) file.remove(ckpt)
          } else {
               tmp <- paste0(ckpt, ".tmp")
               saveRDS(list(firma = firma, completo = TRUE, resultado = res), tmp, compress = FALSE)
               file.rename(tmp, ckpt)
          }
     }
     res
}

#' Combinación de cadenas del GMRF RGB
#'
#' Media y DE posterior por píxel y canal (ley de varianza total, pesos iguales).
#'
#' @param cadenas Lista de salidas de [mcmc_rgb()].
#' @return Lista `X_hat`, `sd_post` (matrices `P x 3`).
#' @export
combinar_cadenas_rgb <- function(cadenas) {
     Mm <- simplify2array(lapply(cadenas, `[[`, "media_x"))   # P x 3 x n_cadenas
     Vv <- simplify2array(lapply(cadenas, `[[`, "var_x"))
     X_hat <- apply(Mm, c(1, 2), mean)
     list(X_hat = X_hat,
          sd_post = sqrt(apply(Vv, c(1, 2), mean) + apply((Mm - c(X_hat))^2, c(1, 2), mean)))
}

#' Intervalos de los píxeles monitoreados (RGB)
#'
#' @param cadenas Lista de salidas de [mcmc_rgb()].
#' @param pix `data.frame` de [definir_pix_monitor()].
#' @param Y Imagen contaminada `P x 3`.
#' @return `data.frame` con media y cuantiles por píxel y canal.
#' @export
ic_pixeles_rgb <- function(cadenas, pix, Y) {
     post <- (cadenas[[1]]$config$burn + 1):cadenas[[1]]$config$n_iter
     Xm   <- do.call(rbind, lapply(cadenas, function(f) f$X_MON[post, , drop = FALSE]))
     data.frame(pix[rep(seq_len(nrow(pix)), 3), ],
                canal = rep(c("R", "G", "B"), each = nrow(pix)),
                y = as.vector(Y[pix$k, ]), media = colMeans(Xm),
                q2.5 = apply(Xm, 2, quantile, 0.025), q97.5 = apply(Xm, 2, quantile, 0.975),
                row.names = NULL)
}

#' Media condicional E(X | Y, theta) del GMRF RGB
#'
#' Apilamiento por canal: `Q_post = Omega %x% M + Sigma^{-1} %x% I_P`, `M = I + lambda L`,
#' `b = vec(Y Sigma^{-1}) + vec(1 mu' Omega)`. El proyecto la usa como inicio suavizado
#' de la cadena 3 (solo con `Y`).
#'
#' @param Y Imagen contaminada `P x 3`.
#' @param g Grafo.
#' @param Sigma,Omega Matrices 3 x 3.
#' @param mu Vector de longitud 3.
#' @param lambda Parámetro.
#' @return Matriz `P x 3`.
#' @export
media_condicional_rgb <- function(Y, g, Sigma, Omega, mu, lambda) {
     P  <- g$P; iS <- solve(Sigma)
     M  <- Matrix::Diagonal(P) + lambda * g$L
     Qp <- Matrix::forceSymmetric(Matrix::kronecker(Omega, M) +
                                  Matrix::kronecker(iS, Matrix::Diagonal(P)))
     b  <- as.vector(Y %*% iS) + rep(as.vector(Omega %*% mu), each = P)
     matrix(as.vector(Matrix::solve(Qp, b)), P, 3)
}

#' Plug-in theta_hat sobre la cresta lambda-Omega
#'
#' A partir de `diagnosticos_rgb()$resumen`: `Sigma = E[Sigma]`, `mu = E[mu]`,
#' `Lam = E[lambda Omega]`, `lambda = E[lambda]` y `Omega = Lam / lambda`.
#'
#' @param rs Resumen posterior.
#' @param col Columna del resumen.
#' @return Lista `Sigma`, `Lam`, `Omega`, `mu`, `lambda`.
#' @export
theta_plugin_rgb <- function(rs, col = "media") {
     S3 <- function(p) { S <- matrix(0, 3, 3); S[lower.tri(S, diag = TRUE)] <- rs[nom_vech3(p), col]
                         S + t(S) - diag(diag(S)) }
     Lam <- S3("lw"); lam <- unname(rs["lambda", col])
     list(Sigma = S3("s"), Lam = Lam, Omega = Lam / lam,
          mu = unname(rs[c("mu_R", "mu_G", "mu_B"), col]), lambda = lam)
}

#' Métricas del GMRF RGB
#'
#' MSE y SNR global (3 canales juntos) y por canal, sin recortar. Recibe la original:
#' solo para evaluar.
#'
#' @param X_hat,X0,Y Matrices `P x 3`.
#' @return Matriz 4 x 4 (filas global, R, G, B).
#' @export
metricas_rgb <- function(X_hat, X0, Y) {
     mse <- function(z, k) mean((z[, k] - X0[, k])^2)
     snr <- function(z, k) 10 * log10(sum(X0[, k]^2) / sum((z[, k] - X0[, k])^2))
     grupos <- list(global = 1:3, R = 1, G = 2, B = 3)
     t(sapply(grupos, function(k)
          c(mse_restaurada = mse(X_hat, k), mse_y = mse(Y, k),
            snr_restaurada = snr(X_hat, k), snr_y = snr(Y, k))))
}

#' Parámetros del GMRF RGB por iteración
#'
#' Matriz iter x 22 con `lambda`, `Sigma` (6), `mu` (3), `Omega` (6) y `lambda Omega` (6).
#'
#' @param f Salida de [mcmc_rgb()].
#' @param filas Iteraciones.
#' @return Matriz.
#' @export
param_rgb <- function(f, filas = seq_along(f$LAMBDA)) {
     MUf <- f$MU[filas, , drop = FALSE]
     colnames(MUf) <- paste0("mu_", colnames(f$MU))
     LW  <- f$LAMBDA[filas] * f$OMEGA[filas, , drop = FALSE]
     colnames(LW) <- paste0("lw", c("11", "21", "31", "22", "32", "33"))
     cbind(lambda = f$LAMBDA[filas], f$SIGMA[filas, , drop = FALSE], MUf,
           f$OMEGA[filas, , drop = FALSE], LW)
}

#' Diagnósticos del GMRF RGB
#'
#' @param cadenas Lista de salidas de [mcmc_rgb()].
#' @return Lista con `resumen`, `por_cadena`, `ess_total`, `rhat` y `geweke`.
#' @export
diagnosticos_rgb <- function(cadenas) {
     post <- (cadenas[[1]]$config$burn + 1):cadenas[[1]]$config$n_iter
     mats <- lapply(cadenas, param_rgb, filas = post)
     todo <- do.call(rbind, mats)
     resumen <- t(apply(todo, 2, function(v)
          c(media = mean(v), de = sd(v), q2.5 = unname(quantile(v, 0.025)),
            q97.5 = unname(quantile(v, 0.975)))))
     # ESS, EEMC, CVMC por cadena (lista por parámetro)
     por_cadena <- lapply(setNames(colnames(todo), colnames(todo)), function(p)
          t(sapply(mats, function(m) metricas_mcmc(m[, p]))))
     ess_total <- sapply(por_cadena, function(m) sum(m[, "neff"]))
     rhat <- NULL
     if (length(cadenas) >= 2) {
          lista <- coda::mcmc.list(lapply(mats, coda::mcmc))
          rhat  <- coda::gelman.diag(lista, autoburnin = FALSE, multivariate = FALSE)$psrf
     }
     geweke <- t(sapply(mats, function(m) coda::geweke.diag(coda::mcmc(m))$z))
     list(resumen = resumen, por_cadena = por_cadena, ess_total = ess_total,
          rhat = rhat, geweke = geweke)
}

#' Correlaciones de Sigma por iteración
#'
#' @param S6 Matriz iter x 6 (`SIGMA` de [mcmc_rgb()]).
#' @return Matriz con `rho_RG`, `rho_RB`, `rho_GB`.
#' @export
cor_sigma <- function(S6) {
     cbind(rho_RG = S6[, "s21"] / sqrt(S6[, "s11"] * S6[, "s22"]),
           rho_RB = S6[, "s31"] / sqrt(S6[, "s11"] * S6[, "s33"]),
           rho_GB = S6[, "s32"] / sqrt(S6[, "s22"] * S6[, "s33"]))
}
