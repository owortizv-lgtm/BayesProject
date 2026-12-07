# GMRF multivariado RGB: Gibbs (X_i, Sigma, mu, Omega) + MH(lambda) ----------
# Condicionales en teoria.tex, \section{Imagen RGB (no se re-derivan aquí):
#   X_i | . ~ N_3(mu_i*, Sigma_i*);  Sigma | . ~ IW_3;  mu | . ~ N_3;  Omega | . ~ W_3;
#   lambda | . ∝ |I_P + lambda L|^(3/2) lambda^(a_l - 1) exp{-lambda [b_l + tr(Z L Z' Omega) / 2]}.
# Parametrización (teoria.tex): W_3(nu, S) con E = nu S (stats::rWishart);
# IW_3(nu, S) con densidad ∝ |Sigma|^{-(nu+4)/2} exp{-tr(S Sigma^{-1})/2}, E = S / (nu - 4).
# Representación: X, Y son matrices P x 3 (filas = píxeles en orden por columnas,
# columnas R, G, B). Nunca se construye la matriz 3P x 3P dentro del MCMC; se usan
# X' L X (3 x 3) y |Q| = |I_P + lambda L|^3 |Omega|^P.
# Solo define funciones; requiere source("01_grafo.R") antes (usa preparar_vecinos).
# Nada se ejecuta con source. Implementación solo en R (sin Rcpp).

# Barrido de Gibbs por tablero de ajedrez ----------
# X_i | . ~ N_3(mu_i*, Sigma_i*),  Sigma_i* = [Sigma^{-1} + (1 + lambda d_i) Omega]^{-1},
#   mu_i* = Sigma_i* b_i,  b_i = Sigma^{-1} y_i + Omega mu + lambda Omega sum_{j in N_i} x_j.
# Sigma_i* depende del píxel solo por su grado d_i (2, 3 o 4), así que se calcula una vez
# por grado: con U = chol(Sigma_i*^{-1}) (triangular superior, U'U = Sigma_i*^{-1}),
#   Sigma_i* = U^{-1} U^{-T}   y   X_i = mu_i* + U^{-1} z,  z ~ N_3(0, I).
# En forma de filas (X es P x 3): X_c = B_c Sigma* + E_c U^{-T}, con una fila por píxel.
# Los z se generan en el mismo orden que en la antigua versión C++ (color 0 y luego 1,
# píxel creciente, 3 normales por píxel); el resultado coincide salvo redondeo (~1e-15).
barrido_gmrf_rgb <- function(X, vec, Y, Sigma_inv, Omega, mu, lambda, n_barridos = 1) {
     # Sigma_i* y raíz U^{-T} por grado
     grados <- sort(unique(unlist(lapply(vec$color, `[[`, "d"))))
     por_grado <- lapply(setNames(grados, grados), function(dd) {
          U  <- tryCatch(chol(Sigma_inv + (1 + lambda * dd) * Omega),
                         error = function(e) stop("Precision condicional no definida positiva.",
                                                  call. = FALSE))
          Ui <- backsolve(U, diag(3))                  # U^{-1}
          list(S = Ui %*% t(Ui), R = t(Ui))           # Sigma_i* y U^{-T}
     })
     # parte de b_i que no depende de los vecinos: Sigma^{-1} y_i + Omega mu
     B0 <- sweep(Y %*% Sigma_inv, 2, as.vector(Omega %*% mu), `+`)
     lOm <- lambda * Omega
     Z <- rbind(X, 0)                                 # fila P + 1 = píxel fantasma = 0
     for (b in seq_len(n_barridos)) {
          for (c in 1:2) {
               cc <- vec$color[[c]]
               S  <- Z[cc$v1, ] + Z[cc$v2, ] + Z[cc$v3, ] + Z[cc$v4, ]   # suma de vecinos
               B  <- B0[cc$idx, ] + S %*% lOm
               E  <- matrix(rnorm(3 * cc$n), ncol = 3, byrow = TRUE)     # z_1, z_2, z_3 por píxel
               Xn <- matrix(0, cc$n, 3)
               for (dd in names(cc$grados)) {
                    r <- cc$grados[[dd]]; pg <- por_grado[[dd]]
                    Xn[r, ] <- B[r, , drop = FALSE] %*% pg$S + E[r, , drop = FALSE] %*% pg$R
               }
               Z[cc$idx, ] <- Xn
          }
     }
     Z[-nrow(Z), , drop = FALSE]
}

# X' L X = sum_{i~j} (x_i - x_j)(x_i - x_j)' (3 x 3, cada arista una vez) ----------
cruz_dif_rgb <- function(X, vec) crossprod(X[vec$e1, , drop = FALSE] - X[vec$e2, , drop = FALSE])

# Contaminación ----------
# Y = X0 + N_3(0, sigma0^2 I_3) por píxel, una realización con semilla declarada; sin recortar.
contaminar_rgb <- function(X0, sigma0, seed) {
     set.seed(seed)
     X0 + matrix(rnorm(length(X0), mean = 0, sd = sigma0), nrow(X0), ncol(X0))
}

# Píxeles monitoreados ----------
# Fuente única: 04_gmrf_grises.R. Solo si no está cargada se define aquí la misma función
# (4 esquinas, centro y 7 al azar con semilla 4242; no depende de la imagen).
if (!exists("definir_pix_monitor", mode = "function")) {
     definir_pix_monitor <- function(M, N, n_extra = 7, seed = 4242) {
          set.seed(seed)
          fijos <- rbind(c(1, 1), c(M, 1), c(1, N), c(M, N), c(M %/% 2, N %/% 2))
          k_fij <- fijos[, 1] + (fijos[, 2] - 1) * M
          k_ext <- sample(setdiff(seq_len(M * N), k_fij), n_extra)
          k     <- c(k_fij, k_ext)
          data.frame(k = k, i = (k - 1) %% M + 1, j = (k - 1) %/% M + 1)
     }
}

# Wishart y Wishart Inversa (parametrización de teoria.tex) ----------
rwishart3  <- function(nu, S) stats::rWishart(n = 1, df = nu, Sigma = S)[, , 1]
riwishart3 <- function(nu, S) solve(stats::rWishart(n = 1, df = nu, Sigma = solve(S))[, , 1])
simetrizar <- function(S) (S + t(S)) / 2

# log|I_P + lambda L| con Cholesky disperso ----------
# log|I_P + lambda L| = P log(lambda) + log|L + I / lambda|. Factorización simbólica de L
# una vez (supernodal: ~25 % más rápido que simplicial en 128 x 128, mismo valor); update()
# refactoriza L + mult I. Si falla o no es finito: NA (el MH rechaza).
preparar_logdet_rgb <- function(L) {
     Ls <- as(Matrix::forceSymmetric(L), "CsparseMatrix")
     list(Ls = Ls, ch = Matrix::Cholesky(Ls, perm = TRUE, LDL = FALSE, super = TRUE,
                                         Imult = 1))
}
logdet_M <- function(fac, lambda) {
     ld <- tryCatch({
          ch <- Matrix::update(fac$ch, fac$Ls, mult = 1 / lambda)
          nrow(fac$Ls) * log(lambda) +
               as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = FALSE)$modulus)
     }, error = function(e) NA_real_, warning = function(w) NA_real_)
     if (is.finite(ld)) ld else NA_real_
}

# Nombres de los elementos únicos de una matriz 3 x 3 simétrica
vech3     <- function(S) S[lower.tri(S, diag = TRUE)]
nom_vech3 <- function(p) paste0(p, c("11", "21", "31", "22", "32", "33"))

# Movimiento de escala lambda-Omega (Liu y Sabatti, 2000: movimiento de grupo) ----------
# Con X, mu, Sigma fijos: eps ~ N(0, s^2), lambda' = lambda e^eps, Omega' = e^{-eps} Omega.
# Exacto (deja invariante la posterior). Con A = S_om^{-1} + Z Z' (Z = x_i - mu vigentes):
#   log_r = 1.5 [log|I + lambda' L| - log|I + lambda L|] + (a_l - 1.5 (P + nu_om)) eps
#           - b_l lambda (e^eps - 1) - 0.5 (e^{-eps} - 1) tr(A Omega)
# (incluye el jacobiano e^{-5 eps} y |Omega'| = e^{-3 eps} |Omega|; el término
# lambda tr(Z L Z' Omega) es invariante y se cancela). Razón verificada término a término.
log_r_escala <- function(eps, ld, ld_p, lambda, trAO, P, h) {
     1.5 * (ld_p - ld) + (h$a_l - 1.5 * (P + h$nu_om)) * eps -
          h$b_l * lambda * (exp(eps) - 1) - 0.5 * (exp(-eps) - 1) * trAO
}

# Criterio de convergencia DECLARADO (antes de correr los escenarios) ----------
# ESS combinado (3 cadenas, post-burn) >= 400 y cota superior del R-hat
# (coda::gelman.diag) < 1.05 para los 6 elementos de lambda*Omega, los 6 de Sigma y los 3
# de mu, en los 3 escenarios. lambda y Omega por separado están débilmente identificados
# (solo los fijan los modos de muy baja frecuencia; ver piloto): se REPORTAN ESS, R-hat y
# trazas sin exigir el umbral.
crit_rgb <- c(paste0("lw", c("11", "21", "31", "22", "32", "33")), nom_vech3("s"),
              "mu_R", "mu_G", "mu_B")

# MCMC ----------
# Orden por iteración: X (barrido vectorizado), Sigma (IW), mu (N_3), Omega (W_3), lambda (MH en log lambda),
# movimiento de escala (lambda, Omega) (MH).
# lambda: log condicional en escala log (jacobiano incluido: exponente a_l - 1 + 1 = a_l)
#   1.5 log|I + lambda L| + a_l log(lambda) - lambda (b_l + 0.5 tr(X' L X Omega)),
# con tr(Z L Z' Omega) = tr(X' L X Omega) porque L 1 = 0 (no depende de mu).
# Puntos de control (opcionales): si ckpt (ruta .rds) no es NULL, cada cada_ckpt iteraciones
# se guarda el estado completo (X, Sigma, mu, Omega, lambda, ld, pasos, contadores, sumas
# post-burn, cadenas hasta t y estado del RNG) con escritura atómica (archivo temporal +
# file.rename). Con reanudar = TRUE y un checkpoint compatible (misma firma: id, semilla,
# n_iter, burn, hiperparámetros, inicios, pasos, píxeles monitoreados y resumen de Y) se
# restauran el estado y .Random.seed y se continúa en t + 1, de modo que la cadena es
# idéntica a la ininterrumpida. Al terminar: si borrar_ckpt = TRUE se borra el checkpoint;
# si es FALSE se reemplaza por el resultado completo (completo = TRUE), que se devuelve
# sin recalcular al relanzar (el llamador lo borra tras guardar sus resultados).
# parar_en (solo pruebas): guarda el checkpoint en esa iteración y devuelve NULL (corte simulado).
mcmc_rgb <- function(Y, g, n_iter, burn, hiper, ini,
                     paso_ini = c(lambda = 0.5, escala = 0.5), seed, adaptar = TRUE,
                     n_ajuste = 50, pix_monitor, verbose = FALSE,
                     ckpt = NULL, cada_ckpt = 10000, reanudar = TRUE, id_ckpt = "",
                     borrar_ckpt = TRUE, parar_en = NULL) {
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
     P   <- g$P
     vec <- preparar_vecinos(g)                       # vecinos por color (una vez)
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
          if (verbose) cat(sprintf("Reanudando desde la iteración %d.\n", est$t))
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
          # 1) X | resto: un barrido de Gibbs por tablero de ajedrez (vectorizado)
          X <- barrido_gmrf_rgb(X = X, vec = vec, Y = Y,
                                Sigma_inv = simetrizar(solve(Sigma)), Omega = Omega,
                                mu = mu, lambda = lambda)
          # 2) Sigma | resto ~ IW_3(nu_e + P, S_e + sum (y_i - x_i)(y_i - x_i)')
          Sigma <- simetrizar(riwishart3(nu = h$nu_e + P, S = h$S_e + crossprod(Y - X)))
          # 3) mu | resto ~ N_3(m*, V*)
          V_s <- simetrizar(solve(iV_mu + P * Omega))
          m_s <- V_s %*% (Omega %*% colSums(X) + iV_mu %*% h$m_mu)
          mu  <- as.vector(m_s + t(chol(V_s)) %*% rnorm(3))
          # 4) Omega | resto ~ W_3(P + nu_om, [S_om^{-1} + Z (I + lambda L) Z']^{-1})
          XLX   <- cruz_dif_rgb(X = X, vec = vec)                   # X' L X = Z' L Z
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

# Combinación de cadenas (ley de varianza total, pesos iguales) ----------
combinar_cadenas_rgb <- function(cadenas) {
     Mm <- simplify2array(lapply(cadenas, `[[`, "media_x"))   # P x 3 x n_cadenas
     Vv <- simplify2array(lapply(cadenas, `[[`, "var_x"))
     X_hat <- apply(Mm, c(1, 2), mean)
     list(X_hat = X_hat,
          sd_post = sqrt(apply(Vv, c(1, 2), mean) + apply((Mm - c(X_hat))^2, c(1, 2), mean)))
}

# Intervalos de los píxeles monitoreados (cadenas combinadas, post-burn) ----------
ic_pixeles_rgb <- function(cadenas, pix, Y) {
     post <- (cadenas[[1]]$config$burn + 1):cadenas[[1]]$config$n_iter
     Xm   <- do.call(rbind, lapply(cadenas, function(f) f$X_MON[post, , drop = FALSE]))
     data.frame(pix[rep(seq_len(nrow(pix)), 3), ],
                canal = rep(c("R", "G", "B"), each = nrow(pix)),
                y = as.vector(Y[pix$k, ]), media = colMeans(Xm),
                q2.5 = apply(Xm, 2, quantile, 0.025), q97.5 = apply(Xm, 2, quantile, 0.975),
                row.names = NULL)
}

# Media condicional E(X | Y, theta) plug-in (punto 4 y validación) ----------
# Apilamiento por canal: vec(X) (P x 3) => precisión previa Omega %x% M, M = I + lambda L;
# Q_post = Omega %x% M + Sigma^{-1} %x% I_P,  b = vec(Y Sigma^{-1}) + vec(1 mu' Omega) (M 1 = 1).
media_condicional_rgb <- function(Y, g, Sigma, Omega, mu, lambda) {
     P  <- g$P; iS <- solve(Sigma)
     M  <- Matrix::Diagonal(P) + lambda * g$L
     Qp <- Matrix::forceSymmetric(Matrix::kronecker(Omega, M) +
                                  Matrix::kronecker(iS, Matrix::Diagonal(P)))
     b  <- as.vector(Y %*% iS) + rep(as.vector(Omega %*% mu), each = P)
     matrix(as.vector(Matrix::solve(Qp, b)), P, 3)
}

# Plug-in theta_hat sobre la cresta lambda-Omega ----------
# A partir del resumen posterior (diagnosticos_rgb()$resumen): Sigma = E[Sigma], mu = E[mu],
# Lam = E[lambda Omega] (3 x 3 completa), lambda = E[lambda] y Omega = Lam / lambda, de modo
# que lambda * Omega = E[lambda Omega]. El producto de medias E[lambda] E[Omega] se sale de
# la cresta y no se usa.
theta_plugin_rgb <- function(rs, col = "media") {
     S3 <- function(p) { S <- matrix(0, 3, 3); S[lower.tri(S, diag = TRUE)] <- rs[nom_vech3(p), col]
                         S + t(S) - diag(diag(S)) }
     Lam <- S3("lw"); lam <- unname(rs["lambda", col])
     list(Sigma = S3("s"), Lam = Lam, Omega = Lam / lam,
          mu = unname(rs[c("mu_R", "mu_G", "mu_B"), col]), lambda = lam)
}

# Métricas (única función, junto con contaminar, que recibe X0) ----------
# Sin recortar X_hat ni Y. Global (los 3 canales juntos) y por canal.
metricas_rgb <- function(X_hat, X0, Y) {
     mse <- function(z, k) mean((z[, k] - X0[, k])^2)
     snr <- function(z, k) 10 * log10(sum(X0[, k]^2) / sum((z[, k] - X0[, k])^2))
     grupos <- list(global = 1:3, R = 1, G = 2, B = 3)
     t(sapply(grupos, function(k)
          c(mse_restaurada = mse(X_hat, k), mse_y = mse(Y, k),
            snr_restaurada = snr(X_hat, k), snr_y = snr(Y, k))))
}

# Diagnósticos ----------
# metricas_mcmc (ESS, EEMC, CVMC): fuente única en 03_ising.R; solo si no está cargada se
# define aquí la misma función.
if (!exists("metricas_mcmc", mode = "function")) {
     metricas_mcmc <- function(x) {
          neff <- round(as.numeric(coda::effectiveSize(coda::mcmc(x))), 1)
          eemc <- stats::sd(x) / sqrt(neff)
          c(neff = neff, eemc = eemc, cvmc = eemc / abs(mean(x)))
     }
}

# Matriz iter x 22 con lambda, Sigma (6), mu (3), Omega (6) y lambda*Omega (6)
param_rgb <- function(f, filas = seq_along(f$LAMBDA)) {
     MUf <- f$MU[filas, , drop = FALSE]
     colnames(MUf) <- paste0("mu_", colnames(f$MU))
     LW  <- f$LAMBDA[filas] * f$OMEGA[filas, , drop = FALSE]
     colnames(LW) <- paste0("lw", c("11", "21", "31", "22", "32", "33"))
     cbind(lambda = f$LAMBDA[filas], f$SIGMA[filas, , drop = FALSE], MUf,
           f$OMEGA[filas, , drop = FALSE], LW)
}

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

# Correlaciones de Sigma por iteración (para el resumen: rho_RG, rho_RB, rho_GB) ----------
cor_sigma <- function(S6) {
     cbind(rho_RG = S6[, "s21"] / sqrt(S6[, "s11"] * S6[, "s22"]),
           rho_RB = S6[, "s31"] / sqrt(S6[, "s11"] * S6[, "s33"]),
           rho_GB = S6[, "s32"] / sqrt(S6[, "s22"] * S6[, "s33"]))
}
