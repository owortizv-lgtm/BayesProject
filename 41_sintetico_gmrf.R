# Prueba con datos sintéticos del GMRF en escala de grises ----------
# Uso: Rscript 41_sintetico_gmrf.R          -> corrida completa (128 x 128, 9 cadenas).
#      Rscript 41_sintetico_gmrf.R prueba   -> prueba rápida en 16 x 16 (salida en tempdir()).
# Objetivo: comprobar si la subestimación de sigma y la baja cobertura de los IC por
# píxel observadas con `camera` vienen de la previa (una imagen real no es una
# realización de un GMRF) o del código. Aquí x SÍ es una realización del GMRF.
# Las imágenes originales NO participan en esta prueba.
#
# Diseño DECLARADO antes de correr:
#  1) theta verdadero = medias posteriores de output/gmrf_sig10.rds (ajuste a la y
#     contaminada de camera con sigma0 = 0.10; no usa la imagen original):
#       tau0 = 0.00239014, lambda0 = 31.84992, mu0 = 0.5054073.
#  2) x ~ N(mu0 1, Q^{-1}), Q = tau0 I + lambda0 L (grafo de 01_grafo.R, 128 x 128),
#     por Cholesky disperso Q = P' L L' P: x = mu0 + P' L^{-T} z, z ~ N(0, I).
#     Semilla 5000. Verificación con réplicas independientes: semilla 5001 (400 réplicas).
#  3) y = x + N(0, sigma0^2), sigma0 = 0.05 / 0.10 / 0.20, semillas 5051 / 5101 / 5201.
#     Sin recortar.
#  4) MCMC: mcmc_gmrf de 04_gmrf_grises.R con la configuración de grises de
#     30_ejecutar.R copiada abajo (previas, inicios dispersos, semillas 1-3, pasos,
#     n_iter = 30 000, burn = 1000, píxeles monitoreados con semilla 4242).
#  5) Evaluación frente al x sintético: cobertura de theta y sigma0^2, ESS, R-hat,
#     MSE/SNR, cobertura por píxel (media +- z DE, aprox. normal) a 0.50/0.80/0.90/0.95,
#     global y por borde con las definiciones de 40_incertidumbre.R (copiadas, no
#     modificadas): (a) gradiente máximo de x_hat > su cuantil 0.9; (b) gradiente
#     máximo del x verdadero (aquí el sintético) > 0.10.
# Salidas: output/sintetico_gmrf.rds y figuras/sintetico_gmrf.png.

source("01_grafo.R")
source("04_gmrf_grises.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

prueba <- "prueba" %in% commandArgs(trailingOnly = TRUE)

# Configuración declarada ----------
theta0 <- c(tau = 0.00239014, lambda = 31.84992, mu = 0.5054073)
seed_x     <- 5000
seed_verif <- 5001
n_verif    <- 400
escenarios_sint <- data.frame(nivel = c("sig05", "sig10", "sig20"),
                              sigma0 = c(0.05, 0.10, 0.20),
                              seed_ruido = c(5051, 5101, 5201))
# copia de la configuración de grises de 30_ejecutar.R (sin modificarlo)
hiper_gmrf  <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1,
                    a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01)
inicios_gmrf <- data.frame(seed = 1:3, sigma2 = c(0.002, 0.02, 0.2),
                           tau = c(0.1, 1, 10), lambda = c(10, 100, 1000),
                           mu = c(0.2, 0.5, 0.8),
                           x = c("y", "y + N(0, 0.1^2)", "suavizado de y"),
                           sd_x = c(0, 0.1, 0))
suav_gmrf   <- list(tau = 1e-3, lambda = 100)
paso_gmrf   <- c(tau = 0.5, lambda = 0.5)
n_iter_gmrf <- 30000
burn_gmrf   <- 1000
seed_pix    <- 4242
niveles_ic  <- c(0.50, 0.80, 0.90, 0.95)
q_grad      <- 0.90    # borde (a), como en 40_incertidumbre.R
umbral_x0   <- 0.10    # borde (b), como en 40_incertidumbre.R

M <- N <- 128
dir_out <- "output"; dir_fig <- "figuras"
if (prueba) {
     M <- N <- 16; n_iter_gmrf <- 600; burn_gmrf <- 100; n_verif <- 200
     dir_out <- dir_fig <- tempdir()
}

# theta declarado frente a las medias posteriores de gmrf_sig10.rds (solo aviso) ----------
# theta0 se declaró con la corrida original (Linux). Al repetir 30_ejecutar.R en otro equipo
# las medias cambian en los últimos decimales (misma semilla, pero exp/log/qbeta difieren en
# el último bit entre sistemas). theta0 es solo el valor "verdadero" de la simulación: se
# conserva el declarado y se informa la diferencia relativa, sin detener el script.
rs10 <- readRDS("output/gmrf_sig10.rds")$diagnosticos$resumen
dif_rel <- abs(theta0 - rs10[c("tau", "lambda", "mu"), "media"]) / abs(theta0)
if (max(dif_rel) > 1e-6)
     message(sprintf("Aviso: theta0 declarado difiere de las medias de gmrf_sig10.rds (dif. relativa máx. = %.2e en %s); se usa el theta0 declarado.",
                     max(dif_rel), names(theta0)[which.max(dif_rel)]))

g  <- construir_grafo(M = M, N = N)
P  <- g$P
e  <- g$aristas
pm <- definir_pix_monitor(M = M, N = N, n_extra = 7, seed = seed_pix)

# Simulación de x ~ N(mu 1, Q^{-1}) ----------
# Q = P' L L' P (Matrix::Cholesky, perm = TRUE). x - mu = P' L^{-T} z tiene
# covarianza P' L^{-T} L^{-1} P = Q^{-1}.
Q  <- as(Matrix::forceSymmetric(theta0[["tau"]] * Matrix::Diagonal(P) + theta0[["lambda"]] * g$L),
         "CsparseMatrix")
ch <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
simular_gmrf <- function(z) {
     w <- Matrix::solve(ch, z, system = "Lt")
     theta0[["mu"]] + as.matrix(Matrix::solve(ch, w, system = "Pt"))
}
set.seed(seed_x)
x_sint <- as.vector(simular_gmrf(rnorm(P)))

# Verificación de la simulación ----------
# Autovalores analíticos de L: e_ab = (2 - 2cos(pi a/M)) + (2 - 2cos(pi b/N)).
ev  <- as.vector(outer(2 - 2 * cos(pi * (0:(M - 1)) / M), 2 - 2 * cos(pi * (0:(N - 1)) / N), "+"))
lam_Q <- theta0[["tau"]] + theta0[["lambda"]] * ev
n_ar  <- nrow(e)
verif <- list(
     media = c(obs = mean(x_sint), esperada = theta0[["mu"]],
               de_teorica = sqrt(1 / (P * theta0[["tau"]]))),     # Var(media) = 1/(P tau)
     dif_vecinos = c(obs = mean((x_sint[e[, 1]] - x_sint[e[, 2]])^2),
                     esperada = sum(ev / lam_Q) / n_ar),          # E(x'Lx)/#aristas
     var_global = c(obs = mean((x_sint - theta0[["mu"]])^2),
                    esperada = mean(1 / lam_Q)),                  # tr(Q^{-1})/P
     rango = range(x_sint))
# réplicas independientes (semilla 5001): varianza empírica en los píxeles monitoreados
# frente a diag(Q^{-1}) por solve dispersa
set.seed(seed_verif)
Xr   <- simular_gmrf(matrix(rnorm(P * n_verif), P, n_verif))
Ej   <- Matrix::sparseMatrix(i = pm$k, j = seq_along(pm$k), x = 1, dims = c(P, length(pm$k)))
diag_Qinv <- diag(as.matrix(Matrix::crossprod(Ej, Matrix::solve(Q, Ej))))
verif$pix <- data.frame(k = pm$k, var_teorica = diag_Qinv,
                        var_empirica = apply(Xr[pm$k, , drop = FALSE], 1, var),
                        media_empirica = rowMeans(Xr[pm$k, , drop = FALSE]))
verif$dif_vecinos_rep <- c(obs = mean(colMeans((Xr[e[, 1], ] - Xr[e[, 2], ])^2)),
                           esperada = verif$dif_vecinos[["esperada"]])
rm(Xr); invisible(gc())
cat("Verificación de x sintético:\n"); print(verif[c("media", "dif_vecinos", "var_global", "rango",
                                                     "dif_vecinos_rep")])
print(verif$pix, digits = 4)

# Ruido ----------
ys <- lapply(seq_len(nrow(escenarios_sint)), function(s)
     contaminar_gmrf(x0 = x_sint, sigma0 = escenarios_sint$sigma0[s],
                     seed = escenarios_sint$seed_ruido[s]))

# MCMC: 9 cadenas (3 escenarios x 3 cadenas) en paralelo ----------
tareas <- expand.grid(cad = seq_len(nrow(inicios_gmrf)), esc = seq_len(nrow(escenarios_sint)))
t0 <- proc.time()[["elapsed"]]
ajustes <- lapply_paralelo(seq_len(nrow(tareas)), function(r) {
     cad <- tareas$cad[r]; y_r <- ys[[tareas$esc[r]]]
     x_ini <- if (cad == 3)
          media_condicional_gmrf(y = y_r, g = g, sigma2 = var(y_r), mu = mean(y_r),
                                 tau = suav_gmrf$tau, lambda = suav_gmrf$lambda)
     mcmc_gmrf(y = y_r, g = g, n_iter = n_iter_gmrf, burn = burn_gmrf, hiper = hiper_gmrf,
               ini = list(sigma2 = inicios_gmrf$sigma2[cad], tau = inicios_gmrf$tau[cad],
                          lambda = inicios_gmrf$lambda[cad], mu = inicios_gmrf$mu[cad],
                          x = x_ini, sd_x = inicios_gmrf$sd_x[cad]),
               paso_ini = paso_gmrf, seed = inicios_gmrf$seed[cad], pix_monitor = pm$k)
}, mc.cores = nrow(tareas), mc.preschedule = FALSE)
tiempo_total <- proc.time()[["elapsed"]] - t0
fallos <- sapply(ajustes, inherits, what = "try-error")
if (any(fallos)) stop("Fallaron cadenas: ", paste(which(fallos), collapse = ", "))

# Utilidades de borde (copiadas de 40_incertidumbre.R) ----------
max_vecinos <- function(val_arista) {
     m <- numeric(P)
     idx <- c(e[, 1], e[, 2]); v <- c(val_arista, val_arista)
     o <- order(idx, -v); pri <- !duplicated(idx[o])
     m[idx[o][pri]] <- v[o][pri]
     m
}
grad_max <- function(z) max_vecinos(abs(z[e[, 1]] - z[e[, 2]]))

# cobertura media +- z DE por nivel, en una máscara
cobertura <- function(x_hat, sd, x0, mascara = rep(TRUE, length(x0))) {
     sapply(niveles_ic, function(l) {
          z <- qnorm((1 + l) / 2)
          mean((abs(x_hat - x0) <= z * sd)[mascara])
     })
}

# Resultados por escenario ----------
borde_b <- grad_max(x_sint) > umbral_x0
res <- lapply(seq_len(nrow(escenarios_sint)), function(s) {
     esc     <- escenarios_sint[s, ]
     cadenas <- ajustes[tareas$esc == s]
     comb    <- combinar_cadenas_gmrf(cadenas)
     diag_s  <- diagnosticos_gmrf(cadenas)
     rsm     <- diag_s$resumen
     verdad  <- c(sigma2 = esc$sigma0^2, theta0[c("mu", "tau", "lambda")])
     cubre_par <- data.frame(par = names(verdad), verdad = verdad,
                             media = rsm[names(verdad), "media"],
                             q2.5 = rsm[names(verdad), "q2.5"], q97.5 = rsm[names(verdad), "q97.5"],
                             cubre = rsm[names(verdad), "q2.5"] <= verdad &
                                     verdad <= rsm[names(verdad), "q97.5"],
                             ess = diag_s$ess_total[names(verdad)],
                             rhat_sup = diag_s$rhat[names(verdad), 2], row.names = NULL)
     ga      <- grad_max(comb$x_hat)
     borde_a <- ga > quantile(ga, q_grad)
     cob <- rbind(global   = cobertura(comb$x_hat, comb$sd_post, x_sint),
                  borde_a  = cobertura(comb$x_hat, comb$sd_post, x_sint, borde_a),
                  no_borde_a = cobertura(comb$x_hat, comb$sd_post, x_sint, !borde_a),
                  borde_b  = cobertura(comb$x_hat, comb$sd_post, x_sint, borde_b),
                  no_borde_b = cobertura(comb$x_hat, comb$sd_post, x_sint, !borde_b))
     colnames(cob) <- sprintf("%.2f", niveles_ic)
     ic_mon <- ic_pixeles_gmrf(cadenas = cadenas, pix = pm, y = ys[[s]])
     ic_mon$x_verdad <- x_sint[pm$k]
     ic_mon$cubre    <- ic_mon$q2.5 <= ic_mon$x_verdad & ic_mon$x_verdad <= ic_mon$q97.5
     list(nivel = esc$nivel, sigma0 = esc$sigma0, seed_ruido = esc$seed_ruido, y = ys[[s]],
          cadenas = cadenas, x_hat = comb$x_hat, sd_post = comb$sd_post,
          diagnosticos = diag_s, parametros = cubre_par,
          sigma_hat = sqrt(rsm["sigma2", "media"]),
          metricas = metricas_gmrf(x_hat = comb$x_hat, x0 = x_sint, y = ys[[s]]),
          cobertura = cob, prop_borde = c(a = mean(borde_a), b = mean(borde_b)),
          pix_monitor = ic_mon,
          tasa_acept = t(sapply(cadenas, `[[`, "tasa_acept")),
          paso_final = t(sapply(cadenas, `[[`, "paso_final")),
          fallos_chol = t(sapply(cadenas, `[[`, "fallos_chol")),
          tiempo = sapply(cadenas, `[[`, "tiempo"))
})
names(res) <- escenarios_sint$nivel

# Comparación con camera (solo lee resultados guardados; sin la imagen original) ----------
met_cam <- readRDS("output/gmrf_metricas.rds")
inc_cam <- readRDS("output/incertidumbre.rds")$gmrf
camera <- do.call(rbind, lapply(seq_len(nrow(escenarios_sint)), function(s) {
     n  <- escenarios_sint$nivel[s]; s0 <- escenarios_sint$sigma0[s]
     rs <- readRDS(sprintf("output/gmrf_%s.rds", n))$diagnosticos$resumen
     data.frame(nivel = n, sigma0 = s0, fuente = c("camera", "sintetico"),
                sigma_hat = c(met_cam$sigma_hat[met_cam$nivel == n], res[[n]]$sigma_hat),
                cubre_sigma2 = c(rs["sigma2", "q2.5"] <= s0^2 & s0^2 <= rs["sigma2", "q97.5"],
                                 res[[n]]$parametros$cubre[1]),
                cob95 = c(inc_cam[n, "cobertura"], res[[n]]$cobertura["global", "0.95"]),
                cob95_borde_a = c(inc_cam[n, "cobertura_borde_a"], res[[n]]$cobertura["borde_a", "0.95"]),
                cob95_no_borde_a = c(inc_cam[n, "cobertura_no_borde_a"],
                                     res[[n]]$cobertura["no_borde_a", "0.95"]),
                cob95_borde_b = c(inc_cam[n, "cobertura_borde_b"], res[[n]]$cobertura["borde_b", "0.95"]),
                mse_rest = c(met_cam$mse_restaurada[met_cam$nivel == n], res[[n]]$metricas[["mse_restaurada"]]),
                mse_y = c(met_cam$mse_y[met_cam$nivel == n], res[[n]]$metricas[["mse_y"]]))
}))

saveRDS(list(x_sint = x_sint, theta0 = theta0, verificacion = verif, resultados = res,
             comparacion_camera = camera,
             config = list(seed_x = seed_x, seed_verif = seed_verif, n_verif = n_verif,
                           escenarios = escenarios_sint, hiper = hiper_gmrf,
                           inicios = inicios_gmrf, suavizado_ini = suav_gmrf,
                           paso_ini = paso_gmrf, n_iter = n_iter_gmrf, burn = burn_gmrf,
                           seed_pix = seed_pix, niveles_ic = niveles_ic, q_grad = q_grad,
                           umbral_x0 = umbral_x0, M = M, N = N, prueba = prueba),
             tiempo_total_paralelo = tiempo_total),
        file.path(dir_out, "sintetico_gmrf.rds"))

# Figura ----------
# Escala de grises común fijada por el rango del x sintético (solo visualización).
zl  <- quantile(x_sint, c(0.005, 0.995), names = FALSE)
img <- function(z) as.raster(matrix((pmin(pmax(z, zl[1]), zl[2]) - zl[1]) / diff(zl), M, N))
png(file.path(dir_fig, "sintetico_gmrf.png"), width = 1200, height = 640)
layout(matrix(1:8, 2, 4, byrow = TRUE))
par(mar = c(0.5, 0.5, 3, 0.5))
plot(img(x_sint), interpolate = FALSE); title(main = "x sintético (GMRF)", cex.main = 1.4)
for (r in res) {
     plot(img(r$y), interpolate = FALSE)
     title(main = bquote("y," ~ sigma[0] == .(sprintf("%.2f", r$sigma0)) ~
                         .(sprintf("(MSE = %.4f)", r$metricas[["mse_y"]]))), cex.main = 1.4)
}
par(mar = c(4.5, 4.5, 3, 1))
cols <- c("#1b9e77", "#d95f02", "#7570b3")
plot(NA, xlim = c(0.45, 1), ylim = c(0.3, 1), xlab = "Nivel nominal", ylab = "Cobertura observada",
     main = "Calibración de los IC por píxel", cex.main = 1.4, cex.lab = 1.3)
abline(0, 1, lty = 2, col = "gray50")
for (s in seq_along(res)) {
     lines(niveles_ic, res[[s]]$cobertura["global", ], type = "b", pch = 19, col = cols[s], lwd = 2)
     points(0.95, inc_cam[names(res)[s], "cobertura"], pch = 4, cex = 2, lwd = 3, col = cols[s])
}
legend("bottomright", bty = "n", cex = 1.1, col = c(cols, "black", "black"),
       lwd = c(2, 2, 2, NA, NA), pch = c(19, 19, 19, 19, 4),
       legend = c(sprintf("sigma0 = %.2f", escenarios_sint$sigma0), "sintético", "camera (95 %)"))
par(mar = c(0.5, 0.5, 3, 0.5))
for (r in res) {
     plot(img(r$x_hat), interpolate = FALSE)
     title(main = bquote(hat(x) * "," ~ sigma[0] == .(sprintf("%.2f", r$sigma0)) ~
                         .(sprintf("(MSE = %.4f)", r$metricas[["mse_restaurada"]]))), cex.main = 1.4)
}
invisible(dev.off())

# Resumen en consola ----------
cat(sprintf("\nTiempo total (paralelo): %.1f s\n", tiempo_total))
for (r in res) {
     cat(sprintf("\n== %s: sigma_hat = %.4f (sigma0 = %.2f) ==\n", r$nivel, r$sigma_hat, r$sigma0))
     print(r$parametros, digits = 4, row.names = FALSE)
     print(round(c(r$metricas), 5))
     print(round(r$cobertura, 4))
     cat("Tasas de aceptación:\n"); print(round(r$tasa_acept, 3))
     cat("IC 95 % de píxeles monitoreados que cubren x:", sum(r$pix_monitor$cubre), "/",
         nrow(r$pix_monitor), "\n")
}
cat("\nComparación con camera:\n"); print(camera, digits = 4, row.names = FALSE)
