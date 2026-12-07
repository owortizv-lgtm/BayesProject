# Ejecución de escenarios ----------
# Uso: Rscript 30_ejecutar.R (desde la raíz del proyecto): corre todo.
#      Rscript 30_ejecutar.R figuras: solo regenera las figuras del Ising desde
#      output/ising_*.rds (sin MCMC).
#      Modos gmrf / gmrf_figuras y rgb / rgb_figuras: ver cada sección.
# Semillas de ruido DECLARADAS de antemano (una sola realización por escenario).
# Las imágenes originales solo se usan para contaminar y, después del MCMC,
# para calcular métricas y figuras de comparación.

source("01_grafo.R")
source("03_ising.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# Utilidades de figuras ----------
# +1 -> negro (0), -1 -> blanco (1)
img_bin <- function(x, M, N) matrix((1 - x) / 2, M, N)
panel <- function(img, titulo) {
     plot(as.raster(img), interpolate = FALSE)
     title(main = titulo, cex.main = 1)   # titulo: texto o expresión (bquote)
}
etiq <- list(BETA = quote(beta), RHO = quote(rho), S = quote(S))

# Ising: figuras (solo leen output/ising_*.rds) ----------
fmt_rho <- function(r) sprintf("%.2f", r)   # rho0 con dos decimales en los títulos

# Autocorrelación de las cadenas (figuras *_acf.png; las usan los tres modelos) ----------
# ACF muestral por FFT: con relleno de ceros da lo mismo que stats::acf, pero es rápida en
# cadenas largas (RGB: hasta 298 000 iteraciones post-burn).
acf_fft <- function(x, lag_max) {
     z <- x - mean(x)
     a <- Re(fft(Mod(fft(c(z, numeric(length(z))))) ^ 2, inverse = TRUE))[seq_len(lag_max + 1)]
     a[-1] / a[1]
}
# series: lista por escenario de listas por parámetro con la matriz (iter. post-burn x
# cadenas); etiq: expresiones de los parámetros; tit: expresión de cada escenario.
# Retardo máximo = 3 veces el tiempo de autocorrelación integrado (iteraciones / ESS por
# cadena, promedio de las cadenas), entre 50 y 5000: se ve la caída hasta cerca de 0.
figura_acf <- function(archivo, series, etiq, tit) {
     n_esc <- length(series); n_par <- length(etiq)
     png(archivo, width = 300 * n_par, height = 260 * n_esc)
     par(mfrow = c(n_esc, n_par), mar = c(4, 4.5, 2.5, 1))
     for (s in seq_len(n_esc)) for (p in names(etiq)) {
          m    <- series[[s]][[p]]
          ess  <- mean(apply(m, 2, function(v) coda::effectiveSize(coda::mcmc(v))))
          if (!is.finite(ess) || ess <= 0) ess <- 1
          lmax <- min(nrow(m) - 1, max(50, min(5000, ceiling(3 * nrow(m) / ess))))
          A    <- apply(m, 2, acf_fft, lag_max = lmax)
          matplot(seq_len(lmax), A, type = "l", lty = 1, col = seq_len(ncol(m)),
                  ylim = c(min(0, A), 1), xlab = "Retardo", ylab = "ACF",
                  main = bquote("ACF de" ~ .(etiq[[p]]) ~ "(" * .(tit[[s]]) * ")"))
          abline(h = 0, lty = 2, col = "gray50")
     }
     invisible(dev.off())
}
figuras_ising <- function(x0, M, N, niveles = c("rho05", "rho10", "rho20")) {
     res <- lapply(niveles, function(n) readRDS(sprintf("output/ising_%s.rds", n)))
     names(res) <- niveles
     # comparación original / contaminada / restaurada (3 x 3)
     png("figuras/ising_comparacion.png", width = 900, height = 930)
     par(mfrow = c(3, 3), mar = c(0.5, 0.5, 2, 0.5))
     for (r in res) {
          panel(img_bin(x0, M, N), "Original")
          panel(img_bin(r$y, M, N),
                bquote("Contaminada (" * rho[0] == .(fmt_rho(r$config$rho0)) * ")"))
          panel(img_bin(r$x_hat, M, N), quote("Restaurada (" * pi[i] > 0.5 * ")"))
     }
     invisible(dev.off())
     # mapas de pi_i (negro = pi cercano a 1)
     png("figuras/ising_pi.png", width = 900, height = 330)
     par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2, 0.5))
     for (r in res)
          panel(matrix(1 - r$pi, M, N),
                bquote(pi[i] ~ "(" * rho[0] == .(fmt_rho(r$config$rho0)) * ")"))
     invisible(dev.off())
     # trazas y densidades de beta, rho y S (3 cadenas) por escenario
     for (n in niveles) {
          r <- res[[n]]; post <- (r$config$burn + 1):r$config$n_iter
          png(sprintf("figuras/ising_trazas_%s.png", n), width = 1050, height = 620)
          par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
          for (p in c("BETA", "RHO", "S")) {
               matplot(sapply(r$cadenas, `[[`, p), type = "l", lty = 1, col = 1:3,
                       xlab = "Iteración", ylab = as.expression(etiq[[p]]),
                       main = bquote("Traza de" ~ .(etiq[[p]]) ~
                                          "(" * rho[0] == .(fmt_rho(r$config$rho0)) * ")"))
               abline(v = r$config$burn, lty = 2, col = "gray50")
          }
          for (p in c("BETA", "RHO", "S")) {
               dens <- lapply(r$cadenas, function(f) density(f[[p]][post]))
               plot(NA, xlim = range(sapply(dens, function(d) range(d$x))),
                    ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
                    xlab = as.expression(etiq[[p]]), ylab = "Densidad",
                    main = bquote("Densidad posterior de" ~ .(etiq[[p]])))
               for (cad in seq_along(dens)) lines(dens[[cad]], col = cad)
          }
          invisible(dev.off())
     }
     # autocorrelación de beta, rho y S (3 cadenas, post-burn; una fila por escenario)
     figura_acf("figuras/ising_acf.png",
                series = lapply(res, function(r) {
                     post <- (r$config$burn + 1):r$config$n_iter
                     lapply(setNames(names(etiq), names(etiq)), function(p)
                          sapply(r$cadenas, function(f) f[[p]][post])) }),
                etiq = etiq, tit = lapply(res, function(r) bquote(rho[0] == .(fmt_rho(r$config$rho0)))))
     # influencia de beta (desde output/ising_beta_fijo.rds)
     bf <- readRDS("output/ising_beta_fijo.rds")
     png("figuras/ising_beta_fijo.png", width = 900, height = 330)
     par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2, 0.5))
     for (k in seq_along(bf$beta))
          panel(img_bin(bf$x_hat[[k]], M, N),
                bquote(beta == .(sprintf("%.3f", bf$beta[k])) ~ "| recuperada =" ~
                            .(sprintf("%.4f", bf$prop_recuperada[k]))))
     invisible(dev.off())
}

# Ising: configuración ----------
# K = 300: menor K que cumple el criterio declarado del piloto (20_piloto_ising_K.R,
# rho0 = 0.10) frente al K siguiente (300 vs 1000). Con la grilla original
# K = 10/30/100 ningún par lo cumplió; se amplió con K = 300 y K = 1000 sin usar x0
# (resultados en output/ising_sensK*.rds). Las corridas con K = 100 se conservan
# como *_K100.rds (sensibilidad).
# n_iter / burn: burn = 2000 porque con burn = 1000 una cadena tuvo Geweke alto;
# 10 000 iteraciones post-burn por cadena. Iguales para los tres escenarios.
# rho_ini de la cadena 1 POR ESCENARIO (lo que realmente se usó): en rho0 = 0.05 el
# inicio original 0.05 coincidía con el valor verdadero (contradice la regla de no usar valores verdaderos como inicio); ese
# escenario se repitió con 0.06 (corrida anterior: output/ising_rho05_rhoini005.rds).
# rho0 = 0.10 y 0.20 no se repitieron: su cadena 1 arrancó en rho = 0.05 (no coincide
# con su rho0). Las cadenas 2 y 3 no cambian (inicios_isi).
escenarios_ising <- data.frame(nivel = c("rho05", "rho10", "rho20"),
                               rho0  = c(0.05, 0.10, 0.20),
                               seed_ruido = c(2051, 2101, 2201),
                               rho_ini_cad1 = c(0.06, 0.05, 0.05))
K_ising    <- 300
n_iter_isi <- 12000
burn_isi   <- 2000
hiper_isi  <- list(a_b = 2, b_b = 2, a_r = 1, b_r = 1, delta_ini = 0.05)
inicios_isi <- data.frame(seed = 1:3, beta0 = c(0.3, 0.8, 1.2),
                          rho_ini = c(NA, 0.25, 0.45))   # cadena 1: rho_ini_cad1

horse <- png::readPNG("imagenes/horse_binaria.png")
M <- nrow(horse); N <- ncol(horse)
g <- construir_grafo(M, N)
x0_bin <- ifelse(as.vector(horse) == 0, 1, -1)   # 0 (negro) -> +1, 1 (blanco) -> -1

# Modo "figuras": regenera las figuras del Ising sin MCMC y termina ----------
if ("figuras" %in% commandArgs(trailingOnly = TRUE)) {
     figuras_ising(x0 = x0_bin, M = M, N = N, niveles = escenarios_ising$nivel)
     quit(save = "no")
}

# GMRF grises: configuración ----------
# Uso: Rscript 30_ejecutar.R gmrf          -> solo GMRF grises (MCMC + figuras).
#      Rscript 30_ejecutar.R gmrf_figuras  -> solo figuras GMRF desde output/gmrf_*.rds.
#      Sin argumentos se corre todo (Ising y luego GMRF grises).
# Semillas de ruido, previas, inicios y semillas MCMC DECLARADOS de antemano.
# Criterio de convergencia DECLARADO antes de correr: para sigma2, mu, tau y lambda en
# los 3 escenarios, ESS combinado (3 cadenas, post-burn) >= 400 y cota superior del
# R-hat (coda::gelman.diag) < 1.05. Si no se cumple, se reporta (no se alarga la corrida).
# n_iter / burn: en la corrida previa (10 000 iter., output/gmrf_*_n10k.rds) el peor
# ESS/iter por cadena fue el de sigma2 en sigma0 = 0.05 (~0.005) => ~27 000 iteraciones
# post-burn por cadena para ESS combinado >= 400; se usan 30 000 con burn = 1000
# (trazas estables antes de la iteración 500 en el piloto). No usa x0.
# Inicios dispersos (no dependen de x0 ni de sigma0): sigma2, tau, lambda y mu en
# órdenes de magnitud distintos; x: cadena 1 x = y; cadena 2 x = y + N(0, 0.1^2)
# (ruido generado dentro de mcmc_gmrf con la semilla de la cadena); cadena 3 x =
# suavizado de y, media_condicional_gmrf(y, sigma2 = var(y), mu = mean(y), tau = 1e-3,
# lambda = 100), calculado solo con y.
source("04_gmrf_grises.R")
escenarios_gmrf <- data.frame(nivel = c("sig05", "sig10", "sig20"),
                              sigma0 = c(0.05, 0.10, 0.20),
                              seed_ruido = c(3051, 3101, 3201))
hiper_gmrf  <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1,
                    a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01)
inicios_gmrf <- data.frame(seed = 1:3, sigma2 = c(0.002, 0.02, 0.2),
                           tau = c(0.1, 1, 10), lambda = c(10, 100, 1000),
                           mu = c(0.2, 0.5, 0.8),
                           x = c("y", "y + N(0, 0.1^2)", "suavizado de y"),
                           sd_x = c(0, 0.1, 0))
suav_gmrf   <- list(tau = 1e-3, lambda = 100)   # suavizado inicial de la cadena 3
paso_gmrf   <- c(tau = 0.5, lambda = 0.5)
n_iter_gmrf <- 30000
burn_gmrf   <- 1000
seed_pix    <- 4242

# GMRF grises: figuras (solo leen output/gmrf_*.rds) ----------
fmt_sig  <- function(s) sprintf("%.2f", s)
recortar <- function(z) pmin(pmax(z, 0), 1)          # solo para visualizar
img_gris <- function(z, M, N) matrix(recortar(z), M, N)
etiq_gmrf <- list(SIGMA2 = quote(sigma^2), MU = quote(mu), TAU = quote(tau),
                  LAMBDA = quote(lambda))
mapa <- function(m, zlim, titulo, cols = gray.colors(100, start = 0, end = 1)) {
     image(t(m[nrow(m):1, ]), zlim = zlim, col = cols, axes = FALSE, asp = 1, useRaster = TRUE)
     title(main = titulo, cex.main = 1)
}
figuras_gmrf <- function(x0, M, N, niveles = escenarios_gmrf$nivel) {
     res <- lapply(niveles, function(n) readRDS(sprintf("output/gmrf_%s.rds", n)))
     names(res) <- niveles
     # comparación original / contaminada / restaurada (3 x 3), recortadas a [0, 1]
     png("figuras/gmrf_comparacion.png", width = 900, height = 930)
     par(mfrow = c(3, 3), mar = c(0.5, 0.5, 2, 0.5))
     for (r in res) {
          panel(img_gris(x0, M, N), "Original")
          panel(img_gris(r$y, M, N),
                bquote("Contaminada (" * sigma[0] == .(fmt_sig(r$config$sigma0)) * ")"))
          panel(img_gris(r$x_hat, M, N),
                bquote("Restaurada E(X | y) (" * sigma[0] == .(fmt_sig(r$config$sigma0)) * ")"))
     }
     invisible(dev.off())
     # desviación estándar posterior por píxel (escala común)
     zl <- c(0, max(sapply(res, function(r) max(r$sd_post))))
     cols <- hcl.colors(100, "viridis")
     png("figuras/gmrf_sd.png", width = 1000, height = 360)
     layout(matrix(1:4, 1), widths = c(1, 1, 1, 0.25))
     par(mar = c(0.5, 0.5, 2, 0.5))
     for (r in res)
          mapa(matrix(r$sd_post, M, N), zlim = zl, cols = cols,
               titulo = bquote("DE posterior (" * sigma[0] == .(fmt_sig(r$config$sigma0)) * ")"))
     par(mar = c(3, 1, 3, 4))
     image(1, seq(zl[1], zl[2], length.out = 100), matrix(seq(zl[1], zl[2], length.out = 100), 1),
           col = cols, axes = FALSE, xlab = "", ylab = "")
     axis(4, las = 1); box()
     invisible(dev.off())
     # IC 95 % de los píxeles monitoreados y valor observado y
     png("figuras/gmrf_ic_pixeles.png", width = 1100, height = 380)
     par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.5, 1))
     for (r in res) {
          ic <- r$pix_monitor; k <- seq_len(nrow(ic))
          plot(k, ic$media, ylim = range(ic$q2.5, ic$q97.5, ic$y), pch = 19, xaxt = "n",
               xlab = "Píxel (i, j)", ylab = "Intensidad",
               main = bquote("IC 95 % por píxel (" * sigma[0] == .(fmt_sig(r$config$sigma0)) * ")"))
          axis(1, at = k, labels = sprintf("(%d,%d)", ic$i, ic$j), las = 2, cex.axis = 0.7)
          segments(k, ic$q2.5, k, ic$q97.5, lwd = 2)
          points(k, ic$y, pch = 4, col = "red")
          legend("topright", legend = c("Media posterior", "y observado"), pch = c(19, 4),
                 col = c("black", "red"), bty = "n", cex = 0.8)
     }
     invisible(dev.off())
     # trazas y densidades de sigma2, mu, tau, lambda (3 cadenas)
     for (n in niveles) {
          r <- res[[n]]; post <- (r$config$burn + 1):r$config$n_iter
          png(sprintf("figuras/gmrf_trazas_%s.png", n), width = 1300, height = 620)
          par(mfrow = c(2, 4), mar = c(4, 4.5, 2.5, 1))
          for (p in names(etiq_gmrf)) {
               matplot(sapply(r$cadenas, `[[`, p), type = "l", lty = 1, col = 1:3,
                       log = if (p == "MU") "" else "y",
                       xlab = "Iteración", ylab = as.expression(etiq_gmrf[[p]]),
                       main = bquote("Traza de" ~ .(etiq_gmrf[[p]]) ~
                                          "(" * sigma[0] == .(fmt_sig(r$config$sigma0)) * ")"))
               abline(v = r$config$burn, lty = 2, col = "gray50")
          }
          for (p in names(etiq_gmrf)) {
               dens <- lapply(r$cadenas, function(f) density(f[[p]][post]))
               plot(NA, xlim = range(sapply(dens, function(d) range(d$x))),
                    ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
                    xlab = as.expression(etiq_gmrf[[p]]), ylab = "Densidad",
                    main = bquote("Densidad posterior de" ~ .(etiq_gmrf[[p]])))
               for (cad in seq_along(dens)) lines(dens[[cad]], col = cad)
          }
          invisible(dev.off())
     }
     # autocorrelación de sigma2, mu, tau y lambda (3 cadenas, post-burn)
     figura_acf("figuras/gmrf_acf.png",
                series = lapply(res, function(r) {
                     post <- (r$config$burn + 1):r$config$n_iter
                     lapply(setNames(names(etiq_gmrf), names(etiq_gmrf)), function(p)
                          sapply(r$cadenas, function(f) f[[p]][post])) }),
                etiq = etiq_gmrf, tit = lapply(res, function(r) bquote(sigma[0] == .(fmt_sig(r$config$sigma0)))))
     # influencia de lambda (punto 4; solo ilustración): media condicional plug-in
     # E(X | y, theta_hat) con lambda fijo, NO la media posterior E(X | y);
     # el MSE es solo ilustrativo (no se usa para elegir nada).
     if (file.exists("output/gmrf_lambda_fijo.rds")) {
          lf <- readRDS("output/gmrf_lambda_fijo.rds")
          png("figuras/gmrf_lambda_fijo.png", width = 900, height = 360)
          par(mfrow = c(1, 3), mar = c(0.5, 0.5, 3.5, 0.5))
          for (k in seq_along(lf$lambda))
               panel(img_gris(lf$x_cond[[k]], M, N),
                     bquote(atop("Media cond. plug-in E(X | y, " * hat(theta) * "), " ~
                                      lambda == .(sprintf("%.1f", lf$lambda[k])),
                                 "MSE (ilustrativo) =" ~ .(sprintf("%.5f", lf$mse[k])))))
          invisible(dev.off())
     }
}

# GMRF grises: MCMC, resultados y métricas ----------
ejecutar_gmrf <- function(solo_figuras = FALSE) {
     camera <- png::readPNG("imagenes/camera_grises.png")
     Mg <- nrow(camera); Ng <- ncol(camera)
     x0_gr <- as.vector(camera)
     if (!solo_figuras) {
          g_gr <- construir_grafo(Mg, Ng)
          pm   <- definir_pix_monitor(M = Mg, N = Ng, n_extra = 7, seed = seed_pix)
          ys   <- lapply(seq_len(nrow(escenarios_gmrf)), function(s)
               contaminar_gmrf(x0 = x0_gr, sigma0 = escenarios_gmrf$sigma0[s],
                               seed = escenarios_gmrf$seed_ruido[s]))
          # 9 cadenas (3 escenarios x 3 cadenas) a la vez
          tareas <- expand.grid(cad = seq_len(nrow(inicios_gmrf)),
                                esc = seq_len(nrow(escenarios_gmrf)))
          t0 <- proc.time()[["elapsed"]]
          ajustes <- lapply_paralelo(seq_len(nrow(tareas)), function(r) {
               cad <- tareas$cad[r]; y_r <- ys[[tareas$esc[r]]]
               # x inicial (solo con y): cadena 3 = suavizado de y; demás = y
               x_ini <- if (cad == 3)
                    media_condicional_gmrf(y = y_r, g = g_gr, sigma2 = var(y_r), mu = mean(y_r),
                                           tau = suav_gmrf$tau, lambda = suav_gmrf$lambda)
               mcmc_gmrf(y = y_r, g = g_gr, n_iter = n_iter_gmrf,
                         burn = burn_gmrf, hiper = hiper_gmrf,
                         ini = list(sigma2 = inicios_gmrf$sigma2[cad],
                                    tau = inicios_gmrf$tau[cad],
                                    lambda = inicios_gmrf$lambda[cad],
                                    mu = inicios_gmrf$mu[cad], x = x_ini,
                                    sd_x = inicios_gmrf$sd_x[cad]),
                         paso_ini = paso_gmrf, seed = inicios_gmrf$seed[cad],
                         pix_monitor = pm$k)
          }, mc.cores = nrow(tareas), mc.preschedule = FALSE)
          tiempo_total <- proc.time()[["elapsed"]] - t0
          fallos <- sapply(ajustes, inherits, what = "try-error")
          if (any(fallos)) stop("Fallaron cadenas GMRF: ", paste(which(fallos), collapse = ", "))
          for (s in seq_len(nrow(escenarios_gmrf))) {
               esc     <- escenarios_gmrf[s, ]
               cadenas <- ajustes[tareas$esc == s]
               comb    <- combinar_cadenas_gmrf(cadenas)
               saveRDS(list(y = ys[[s]], cadenas = cadenas,
                            x_hat = comb$x_hat, sd_post = comb$sd_post,
                            pix_monitor = ic_pixeles_gmrf(cadenas = cadenas, pix = pm, y = ys[[s]]),
                            diagnosticos = diagnosticos_gmrf(cadenas),
                            tasa_acept = t(sapply(cadenas, `[[`, "tasa_acept")),
                            paso_final = t(sapply(cadenas, `[[`, "paso_final")),
                            fallos_chol = t(sapply(cadenas, `[[`, "fallos_chol")),
                            config = list(sigma0 = esc$sigma0, seed_ruido = esc$seed_ruido,
                                          seeds_mcmc = inicios_gmrf$seed, inicios = inicios_gmrf,
                                          suavizado_ini = suav_gmrf,
                                          hiper = hiper_gmrf, paso_ini = paso_gmrf,
                                          n_iter = n_iter_gmrf, burn = burn_gmrf,
                                          seed_pix = seed_pix, M = Mg, N = Ng),
                            tiempo = sapply(cadenas, `[[`, "tiempo"),
                            tiempo_total_paralelo = tiempo_total),
                       sprintf("output/gmrf_%s.rds", esc$nivel))
          }
          # métricas (después del MCMC; sin recortar). sigma_hat = sqrt(E[Sigma_kk | y])
          # (raíz de la media posterior de la varianza del canal k; NA en la fila global)
          met <- do.call(rbind, lapply(seq_len(nrow(escenarios_gmrf)), function(s) {
               r  <- readRDS(sprintf("output/gmrf_%s.rds", escenarios_gmrf$nivel[s]))
               rs <- r$diagnosticos$resumen
               data.frame(nivel = escenarios_gmrf$nivel[s], sigma0 = r$config$sigma0,
                          sigma_hat = sqrt(rs["sigma2", "media"]),
                          t(metricas_gmrf(x_hat = r$x_hat, x0 = x0_gr, y = r$y)))
          }))
          saveRDS(met, "output/gmrf_metricas.rds")
          print(format(met, digits = 4), row.names = FALSE)
          # punto 4: media condicional con lambda fijo (sigma0 = 0.10; solo ilustración)
          r10 <- readRDS("output/gmrf_sig10.rds"); rs <- r10$diagnosticos$resumen
          lam_hat <- rs["lambda", "media"]
          lam_fij <- c(lam_hat / 10, lam_hat, 10 * lam_hat)
          x_cond  <- lapply(lam_fij, function(l)
               media_condicional_gmrf(y = r10$y, g = g_gr, sigma2 = rs["sigma2", "media"],
                                      mu = rs["mu", "media"], tau = rs["tau", "media"],
                                      lambda = l))
          saveRDS(list(lambda = lam_fij, sigma2 = rs["sigma2", "media"], mu = rs["mu", "media"],
                       tau = rs["tau", "media"], x_cond = x_cond,
                       mse = sapply(x_cond, function(z)
                            metricas_gmrf(x_hat = z, x0 = x0_gr, y = r10$y)[["mse_restaurada"]])),
                  "output/gmrf_lambda_fijo.rds")
     }
     figuras_gmrf(x0 = x0_gr, M = Mg, N = Ng)
}

# Información de sesión (se escribe una sola vez, al final de cada modo) ----------
escribir_sesion <- function() {
     suppressPackageStartupMessages(library(coda))   # coda aparece entre los adjuntos
     writeLines(c(capture.output(sessionInfo()), "",
                  paste("coda", as.character(utils::packageVersion("coda")))),
                "output/sessionInfo.txt")
}

# GMRF grises: modo independiente (no ejecuta el Ising) ----------
args_gmrf <- commandArgs(trailingOnly = TRUE)
if (any(c("gmrf", "gmrf_figuras") %in% args_gmrf)) {
     ejecutar_gmrf(solo_figuras = "gmrf_figuras" %in% args_gmrf)
     escribir_sesion()
     quit(save = "no")
}

# GMRF RGB: configuración ----------
# Uso: Rscript 30_ejecutar.R rgb          -> solo GMRF RGB (MCMC + métricas + figuras).
#      Rscript 30_ejecutar.R rgb_figuras  -> solo figuras RGB desde output/rgb_*.rds.
# Semillas de ruido, previas, inicios y semillas MCMC DECLARADOS de antemano (no usan X0
# ni sigma0). Previas: escala [0, 1]; lambda es suavidad relativa a Omega (sin tau
# separado), por eso se esperan valores >> 1 y la previa G(1, 1e-4) (tasa) es difusa.
# Esquema (enunciado): Gibbs para X_i, Sigma, mu, Omega; MH para lambda; más el movimiento
# de escala exacto (lambda, Omega) -> (lambda e^eps, e^{-eps} Omega) (Liu y Sabatti, 2000),
# aprobado por los autores porque lambda y Omega solo se identifican vía lambda*Omega.
# Criterio de convergencia DECLARADO (crit_rgb en 05_gmrf_rgb.R): ESS combinado >= 400 y
# R-hat sup < 1.05 para los 6 elementos de lambda*Omega, los 6 de Sigma y los 3 de mu, en
# los 3 escenarios; lambda y Omega por separado solo se reportan.
# n_iter / burn (22_piloto_rgb.R, sigma0 = 0.05, una cadena, sin X0): peor ESS/iter de los
# parámetros del criterio = s31 (~0.005) => ~26 000 iteraciones post-burn para ESS
# combinado >= 400 con 3 cadenas; se usaron 33 000 post-burn, burn = 2000 (corrida
# guardada como output/rgb_*_n35k.rds). En esa corrida (3 cadenas x 33 000 post-burn) el
# ESS por iteración observado exige ~2x más iteraciones para Sigma (sigma0 = 0.05, 0.10) y
# ~2.5x para lambda*Omega (sigma0 = 0.20); con margen se usan 98 000 post-burn por cadena
# (n_iter = 100 000, burn = 2000). Iguales para los 3 escenarios; no usa X0. El criterio
# declarado no cambia.
# Inicios: cadena 1 X = Y; cadena 2 X = Y + N(0, 0.1^2) (dentro de mcmc_rgb con la semilla
# de la cadena); cadena 3 X = media_condicional_rgb(Y, Sigma = cov(Y), Omega = 0.01 I,
# mu = colMeans(Y), lambda = 1000) (solo Y).
source("05_gmrf_rgb.R")
# n_iter por escenario: sigma0 = 0.20 se prolongó a 300 000 iteraciones. El criterio
# declarado falló para Sigma en sigma0 = 0.20 con 100 000 iteraciones por mezcla lenta
# (auditoría del 2026-11-28); los autores aprobaron prolongar SIN cambiar el criterio ni
# nada más (burn, semillas, previas, inicios, pasos y ruido iguales; la adaptación termina
# en el burn, así que las primeras 100 000 iteraciones coinciden con la corrida anterior).
# La corrida de 100 000 se conserva en output/rgb_sig20_n100k.rds.
# Uso: Rscript 30_ejecutar.R rgb sig20 -> MCMC solo de los niveles dados (los demás se
# leen de output/rgb_<nivel>.rds para métricas y figuras).
escenarios_rgb <- data.frame(nivel = c("sig05", "sig10", "sig20"),
                             sigma0 = c(0.05, 0.10, 0.20),
                             seed_ruido = c(4051, 4101, 4201),
                             n_iter = c(100000, 100000, 300000))
hiper_rgb   <- list(nu_e = 5, S_e = 0.005 * diag(3), m_mu = rep(0.5, 3), V_mu = diag(3),
                    nu_om = 4, S_om = diag(3), a_l = 1, b_l = 1e-4)
inicios_rgb <- data.frame(seed = 1:3, sigma = c(0.002, 0.02, 0.2), omega = c(0.01, 0.1, 1),
                          lambda = c(100, 1e3, 1e4), mu = c(0.2, 0.5, 0.8),
                          X = c("Y", "Y + N(0, 0.1^2)", "media condicional de Y"),
                          sd_x = c(0, 0.1, 0))
suav_rgb    <- list(omega = 0.01, lambda = 1000)   # media condicional inicial de la cadena 3
paso_rgb    <- c(lambda = 0.5, escala = 0.5)
n_iter_rgb  <- escenarios_rgb$n_iter   # por escenario
burn_rgb    <- 2000
# Puntos de control: cada cadena guarda su estado completo (incluido el RNG) cada
# cada_ckpt_rgb iteraciones en output/ckpt/rgb_<nivel>_cad<k>.rds. Si la corrida se corta
# (reinicio, apagado), basta relanzar  Rscript 30_ejecutar.R rgb : cada cadena continúa desde
# su último checkpoint compatible y el resultado es idéntico al de una corrida sin cortes
# (validado en 16 x 16). Las cadenas ya terminadas dejan su resultado en el checkpoint
# (completo = TRUE) y no se recalculan; los checkpoints de un escenario se borran después
# de guardar output/rgb_<nivel>.rds.
cada_ckpt_rgb <- 10000
dir_ckpt_rgb  <- "output/ckpt"

# GMRF RGB: figuras (solo leen output/rgb_*.rds) ----------
img_rgb <- function(X, M, N) mat_a_rgb(pmin(pmax(X, 0), 1), M, N)   # recorte solo visual
S6 <- function(v) { S <- matrix(0, 3, 3); S[lower.tri(S, diag = TRUE)] <- v
                    S + t(S) - diag(diag(S)) }
figuras_rgb <- function(X0, M, N, niveles = escenarios_rgb$nivel) {
     res <- lapply(niveles, function(n) readRDS(sprintf("output/rgb_%s.rds", n)))
     names(res) <- niveles
     tit_s <- function(r) bquote(sigma[0] == .(fmt_sig(r$config$sigma0)))
     # comparación original / contaminada / restaurada (3 x 3)
     png("figuras/rgb_comparacion.png", width = 900, height = 930)
     par(mfrow = c(3, 3), mar = c(0.5, 0.5, 2, 0.5))
     for (r in res) {
          panel(img_rgb(X0, M, N), "Original")
          panel(img_rgb(r$Y, M, N), bquote("Contaminada (" * .(tit_s(r)) * ")"))
          panel(img_rgb(r$X_hat, M, N), bquote("Restaurada E(X | Y) (" * .(tit_s(r)) * ")"))
     }
     invisible(dev.off())
     # DE posterior por píxel, promedio de los 3 canales (escala común)
     sdm  <- lapply(res, function(r) matrix(rowMeans(r$sd_post), M, N))
     zl   <- c(0, max(sapply(sdm, max)))
     cols <- hcl.colors(100, "viridis")
     png("figuras/rgb_sd.png", width = 1000, height = 360)
     layout(matrix(1:4, 1), widths = c(1, 1, 1, 0.25))
     par(mar = c(0.5, 0.5, 2, 0.5))
     for (n in niveles)
          mapa(sdm[[n]], zlim = zl, cols = cols,
               titulo = bquote("DE posterior media RGB (" * .(tit_s(res[[n]])) * ")"))
     par(mar = c(3, 1, 3, 4))
     image(1, seq(zl[1], zl[2], length.out = 100), matrix(seq(zl[1], zl[2], length.out = 100), 1),
           col = cols, axes = FALSE, xlab = "", ylab = "")
     axis(4, las = 1); box()
     invisible(dev.off())
     # IC 95 % de los píxeles monitoreados (3 canales) y valor observado
     png("figuras/rgb_ic_pixeles.png", width = 1300, height = 440)
     par(mfrow = c(1, 3), mar = c(6.5, 4.5, 2.5, 1))
     cc <- c(R = "red3", G = "green4", B = "blue3")
     for (r in res) {
          ic <- r$pix_monitor; np <- nrow(ic) / 3
          xk <- rep(seq_len(np), 3) + rep(c(-0.2, 0, 0.2), each = np)
          plot(xk, ic$media, ylim = range(ic$q2.5, ic$q97.5, ic$y), pch = 19, col = cc[ic$canal],
               xaxt = "n", xlab = "", ylab = "Intensidad",
               main = bquote("IC 95 % por píxel y canal (" * .(tit_s(r)) * ")"))
          axis(1, at = seq_len(np), labels = sprintf("(%d,%d)", ic$i[1:np], ic$j[1:np]),
               las = 2, cex.axis = 0.7)
          title(xlab = "Píxel (i, j)", line = 5)
          segments(xk, ic$q2.5, xk, ic$q97.5, lwd = 2, col = cc[ic$canal])
          points(xk, ic$y, pch = 4)
          legend("topright", legend = c("R", "G", "B", "Y observado"), pch = c(19, 19, 19, 4),
                 col = c(cc, "black"), bty = "n", cex = 0.8)
     }
     invisible(dev.off())
     # trazas: lambda, sqrt(diag Sigma), diag Omega, mu, diag(lambda Omega) (3 cadenas)
     for (n in niveles) {
          r <- res[[n]]; th <- lapply(r$cadenas, param_rgb)
          png(sprintf("figuras/rgb_trazas_%s.png", n), width = 1500, height = 900)
          par(mfrow = c(3, 5), mar = c(4, 4.5, 2.5, 1))
          traza <- function(p, et, lg = "", f = identity) {
               matplot(sapply(th, function(m) f(m[, p])), type = "l", lty = 1, col = 1:3, log = lg,
                       xlab = "Iteración", ylab = as.expression(et),
                       main = bquote(.(et) ~ "(" * .(tit_s(r)) * ")"))
               abline(v = r$config$burn, lty = 2, col = "gray50")
          }
          post <- (r$config$burn + 1):r$config$n_iter
          # fila 1: lambda y diag(Omega) (débilmente identificados), mu_R
          traza("lambda", quote(lambda), "y")
          for (k in 1:3) traza(paste0("w", k, k), bquote(Omega[.(k * 11)]), "y")
          traza("mu_R", quote(mu[R]))
          # fila 2: densidad de log lambda, diag(lambda Omega), mu_G
          dens <- lapply(th, function(m) density(log(m[post, "lambda"])))
          plot(NA, xlim = range(sapply(dens, function(d) range(d$x))),
               ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
               xlab = quote(log ~ lambda), ylab = "Densidad", main = "Densidad posterior (post-burn)")
          for (cad in seq_along(dens)) lines(dens[[cad]], col = cad)
          for (k in 1:3) traza(paste0("lw", k, k), bquote(lambda * Omega[.(k * 11)]), "y")
          traza("mu_G", quote(mu[G]))
          # fila 3: tasas en el título, sqrt(diag Sigma), mu_B
          plot.new(); title(main = sprintf("Aceptación post-burn\nlambda: %s\nescala: %s",
                                           paste(sprintf("%.2f", r$tasa_acept[, "lambda"]), collapse = ", "),
                                           paste(sprintf("%.2f", r$tasa_acept[, "escala"]), collapse = ", ")),
                            line = -6)
          for (k in 1:3) traza(paste0("s", k, k), bquote(sqrt(Sigma[.(k * 11)])), "y", sqrt)
          traza("mu_B", quote(mu[B]))
          invisible(dev.off())
     }
     # autocorrelación de diag(Sigma) y diag(lambda Omega) (3 cadenas, post-burn)
     etiq_acf <- list(s11 = quote(Sigma[11]), s22 = quote(Sigma[22]), s33 = quote(Sigma[33]),
                      lw11 = quote(lambda * Omega[11]), lw22 = quote(lambda * Omega[22]),
                      lw33 = quote(lambda * Omega[33]))
     figura_acf("figuras/rgb_acf.png",
                series = lapply(res, function(r) {
                     th <- lapply(r$cadenas, param_rgb, filas = (r$config$burn + 1):r$config$n_iter)
                     lapply(setNames(names(etiq_acf), names(etiq_acf)), function(p)
                          sapply(th, function(m) m[, p])) }),
                etiq = etiq_acf, tit = lapply(res, tit_s))
     # cresta: log lambda frente a log omega_11 (3 cadenas, post-burn)
     png("figuras/rgb_cresta.png", width = 1100, height = 380)
     par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.5, 1))
     for (r in res) {
          post <- (r$config$burn + 1):r$config$n_iter
          plot(NA, xlim = range(sapply(r$cadenas, function(f) range(log(f$LAMBDA[post])))),
               ylim = range(sapply(r$cadenas, function(f) range(log(f$OMEGA[post, "w11"])))),
               xlab = quote(log ~ lambda), ylab = quote(log ~ Omega[11]),
               main = bquote("Cresta" ~ lambda * Omega ~ "(" * .(tit_s(r)) * ")"))
          for (cad in seq_along(r$cadenas))
               points(log(r$cadenas[[cad]]$LAMBDA[post]), log(r$cadenas[[cad]]$OMEGA[post, "w11"]),
                      pch = ".", col = adjustcolor(cad, 0.4))
     }
     invisible(dev.off())
     # influencia de lambda (punto 4; solo ilustración): media condicional plug-in
     if (file.exists("output/rgb_lambda_fijo.rds")) {
          lf <- readRDS("output/rgb_lambda_fijo.rds")
          png("figuras/rgb_lambda_fijo.png", width = 900, height = 390)
          par(mfrow = c(1, 3), mar = c(0.5, 0.5, 3.5, 0.5), oma = c(0, 0, 2.2, 0))
          for (k in seq_along(lf$lambda))
               panel(img_rgb(lf$X_cond[[k]], M, N),
                     bquote(atop(lambda == .(sprintf("%.0f", lf$lambda[k])) ~ "," ~
                                      Omega == hat(Lambda) / hat(lambda),
                                 "MSE (ilustrativo) =" ~ .(sprintf("%.5f", lf$mse[k])))))
          mtext(bquote("Media cond. plug-in E(X | y, " * hat(theta) * ") con " ~
                            hat(Lambda) == E * "[" * lambda * Omega ~ "| y]" * "," ~
                            hat(lambda) == E * "[" * lambda ~ "| y]" ~ "(" * sigma[0] == "0.10" * ")"),
                outer = TRUE, line = 0.4, cex = 1.05, font = 2)
          invisible(dev.off())
     }
}

# GMRF RGB: criterio declarado ----------
criterio_rgb <- function(dg) {
     data.frame(parametro = crit_rgb, ess = dg$ess_total[crit_rgb],
                rhat_sup = dg$rhat[crit_rgb, "Upper C.I."],
                cumple = dg$ess_total[crit_rgb] >= 400 & dg$rhat[crit_rgb, "Upper C.I."] < 1.05,
                row.names = NULL)
}

# GMRF RGB: MCMC, resultados y métricas ----------
ejecutar_rgb <- function(solo_figuras = FALSE, niveles_mcmc = escenarios_rgb$nivel) {
     astro <- png::readPNG("imagenes/astronaut_rgb.png")
     Mr <- dim(astro)[1]; Nr <- dim(astro)[2]
     X0 <- rgb_a_mat(astro); rm(astro)
     if (!solo_figuras) {
          g_rgb <- construir_grafo(Mr, Nr)
          pm    <- definir_pix_monitor(M = Mr, N = Nr, n_extra = 7, seed = seed_pix)
          Ys    <- lapply(seq_len(nrow(escenarios_rgb)), function(s)
               contaminar_rgb(X0 = X0, sigma0 = escenarios_rgb$sigma0[s],
                              seed = escenarios_rgb$seed_ruido[s]))
          # 9 cadenas (3 escenarios x 3 cadenas) a la vez
          tareas <- expand.grid(cad = seq_len(nrow(inicios_rgb)),
                                esc = which(escenarios_rgb$nivel %in% niveles_mcmc))
          dir.create(dir_ckpt_rgb, showWarnings = FALSE, recursive = TRUE)
          ruta_ckpt <- function(esc, cad)
               file.path(dir_ckpt_rgb, sprintf("rgb_%s_cad%d.rds", escenarios_rgb$nivel[esc], cad))
          t0 <- proc.time()[["elapsed"]]
          ajustes <- lapply_paralelo(seq_len(nrow(tareas)), function(r) {
               cad <- tareas$cad[r]; Y_r <- Ys[[tareas$esc[r]]]
               X_ini <- if (cad == 3)
                    media_condicional_rgb(Y = Y_r, g = g_rgb, Sigma = cov(Y_r),
                                          Omega = suav_rgb$omega * diag(3), mu = colMeans(Y_r),
                                          lambda = suav_rgb$lambda)
               mcmc_rgb(Y = Y_r, g = g_rgb, n_iter = escenarios_rgb$n_iter[tareas$esc[r]],
                        burn = burn_rgb,
                        hiper = hiper_rgb,
                        ini = list(Sigma = inicios_rgb$sigma[cad] * diag(3),
                                   Omega = inicios_rgb$omega[cad] * diag(3),
                                   mu = rep(inicios_rgb$mu[cad], 3),
                                   lambda = inicios_rgb$lambda[cad], X = X_ini,
                                   sd_x = inicios_rgb$sd_x[cad]),
                        paso_ini = paso_rgb, seed = inicios_rgb$seed[cad], pix_monitor = pm$k,
                        ckpt = ruta_ckpt(tareas$esc[r], cad), cada_ckpt = cada_ckpt_rgb,
                        reanudar = TRUE, borrar_ckpt = FALSE,
                        id_ckpt = sprintf("rgb_%s_cad%d", escenarios_rgb$nivel[tareas$esc[r]], cad))
          }, mc.cores = nrow(tareas), mc.preschedule = FALSE)
          tiempo_total <- proc.time()[["elapsed"]] - t0
          fallos <- sapply(ajustes, inherits, what = "try-error")
          if (any(fallos)) stop("Fallaron cadenas RGB: ", paste(which(fallos), collapse = ", "))
          for (s in unique(tareas$esc)) {
               esc     <- escenarios_rgb[s, ]
               cadenas <- ajustes[tareas$esc == s]
               comb    <- combinar_cadenas_rgb(cadenas)
               dg      <- diagnosticos_rgb(cadenas)
               post    <- (burn_rgb + 1):esc$n_iter
               cs      <- do.call(rbind, lapply(cadenas, function(f) cor_sigma(f$SIGMA[post, ])))
               saveRDS(list(Y = Ys[[s]], cadenas = cadenas,
                            X_hat = comb$X_hat, sd_post = comb$sd_post,
                            pix_monitor = ic_pixeles_rgb(cadenas = cadenas, pix = pm, Y = Ys[[s]]),
                            diagnosticos = dg, criterio = criterio_rgb(dg),
                            cor_sigma = t(apply(cs, 2, function(v)
                                 c(media = mean(v), q2.5 = unname(quantile(v, 0.025)),
                                   q97.5 = unname(quantile(v, 0.975))))),
                            tasa_acept = t(sapply(cadenas, `[[`, "tasa_acept")),
                            paso_final = t(sapply(cadenas, `[[`, "paso_final")),
                            fallos_chol = sapply(cadenas, `[[`, "fallos_chol"),
                            config = list(sigma0 = esc$sigma0, seed_ruido = esc$seed_ruido,
                                          seeds_mcmc = inicios_rgb$seed, inicios = inicios_rgb,
                                          suavizado_ini = suav_rgb, hiper = hiper_rgb,
                                          paso_ini = paso_rgb, n_iter = esc$n_iter,
                                          burn = burn_rgb, seed_pix = seed_pix, M = Mr, N = Nr),
                            tiempo = sapply(cadenas, `[[`, "tiempo"),
                            tiempo_total_paralelo = tiempo_total),
                       sprintf("output/rgb_%s.rds", esc$nivel))
               # resultados guardados: se borran los checkpoints del escenario
               ck <- sapply(seq_len(nrow(inicios_rgb)), function(cad) ruta_ckpt(s, cad))
               file.remove(ck[file.exists(ck)])
          }
          rm(ajustes)
          if (length(list.files(dir_ckpt_rgb)) == 0) unlink(dir_ckpt_rgb, recursive = TRUE)
          # métricas (después del MCMC; sin recortar). sigma_hat = sqrt(E[Sigma_kk | y])
          # (raíz de la media posterior de la varianza del canal k; NA en la fila global)
          met <- do.call(rbind, lapply(seq_len(nrow(escenarios_rgb)), function(s) {
               r  <- readRDS(sprintf("output/rgb_%s.rds", escenarios_rgb$nivel[s]))
               rs <- r$diagnosticos$resumen
               m  <- metricas_rgb(X_hat = r$X_hat, X0 = X0, Y = r$Y)
               data.frame(nivel = escenarios_rgb$nivel[s], sigma0 = r$config$sigma0,
                          ambito = rownames(m),
                          sigma_hat = c(NA, sqrt(rs[c("s11", "s22", "s33"), "media"])),
                          m, row.names = NULL)
          }))
          attr(met, "sigma_hat") <- "sqrt(E[Sigma_kk | y]) por canal k"
          saveRDS(met, "output/rgb_metricas.rds")
          print(format(met, digits = 4), row.names = FALSE)
          # punto 4: media condicional plug-in con lambda fijo (sigma0 = 0.10; solo ilustración)
          # theta_hat sobre la cresta (05_gmrf_rgb.R): Lam = E[lambda Omega], lambda_hat =
          # E[lambda], Omega = Lam / lambda_hat fijo; lambda in {lambda_hat/10, lambda_hat,
          # 10 lambda_hat}, así el panel central reproduce lambda Omega = E[lambda Omega]
          r10 <- readRDS("output/rgb_sig10.rds")
          th  <- theta_plugin_rgb(r10$diagnosticos$resumen)
          lam_fij <- c(th$lambda / 10, th$lambda, 10 * th$lambda)
          X_cond  <- lapply(lam_fij, function(l)
               media_condicional_rgb(Y = r10$Y, g = g_rgb, Sigma = th$Sigma, Omega = th$Omega,
                                     mu = th$mu, lambda = l))
          saveRDS(c(list(lambda = lam_fij), th[c("Sigma", "Omega", "mu", "Lam")],
                    list(X_cond = X_cond,
                    mse = sapply(X_cond, function(z)
                         metricas_rgb(X_hat = z, X0 = X0, Y = r10$Y)["global", "mse_restaurada"]))),
                  "output/rgb_lambda_fijo.rds")
     }
     figuras_rgb(X0 = X0, M = Mr, N = Nr)
}

# GMRF RGB: modo independiente (no ejecuta el Ising ni el GMRF grises) ----------
args_rgb <- commandArgs(trailingOnly = TRUE)
if (any(c("rgb", "rgb_figuras") %in% args_rgb)) {
     niv_rgb <- intersect(args_rgb, escenarios_rgb$nivel)
     if (length(niv_rgb) == 0) niv_rgb <- escenarios_rgb$nivel
     ejecutar_rgb(solo_figuras = "rgb_figuras" %in% args_rgb, niveles_mcmc = niv_rgb)
     escribir_sesion()
     quit(save = "no")
}

# Ising: MCMC por escenario ----------
# Uso: Rscript 30_ejecutar.R ising [rho05 rho10 rho20] -> solo Ising (MCMC de los niveles
# dados, o de todos si no se dan; luego tabla de métricas, beta fijo y figuras).
args_isi  <- commandArgs(trailingOnly = TRUE)
niv_isi   <- intersect(args_isi, escenarios_ising$nivel)
if (length(niv_isi) == 0) niv_isi <- escenarios_ising$nivel
for (s in which(escenarios_ising$nivel %in% niv_isi)) {
     esc <- escenarios_ising[s, ]
     ini <- inicios_isi; ini$rho_ini[1] <- esc$rho_ini_cad1   # inicios de este escenario
     y   <- contaminar_ising(x0 = x0_bin, rho0 = esc$rho0, seed = esc$seed_ruido)
     t0  <- proc.time()[["elapsed"]]
     cadenas <- lapply_paralelo(seq_len(nrow(ini)), function(cad)
          mcmc_ising(y = y, g = g, n_iter = n_iter_isi, burn = burn_isi,
                     a_b = hiper_isi$a_b, b_b = hiper_isi$b_b,
                     a_r = hiper_isi$a_r, b_r = hiper_isi$b_r,
                     delta = hiper_isi$delta_ini, K = K_ising,
                     beta0 = ini$beta0[cad], rho_ini = ini$rho_ini[cad],
                     seed = ini$seed[cad]),
          mc.cores = nrow(ini))
     tiempo <- proc.time()[["elapsed"]] - t0
     diag_s <- diagnosticos_ising(cadenas)
     pi_c   <- rowMeans(sapply(cadenas, function(f) f$pi))   # pi combinado
     x_hat  <- ifelse(pi_c > 0.5, 1, -1)
     # métricas (después del MCMC)
     met <- metricas_ising(x_hat = x_hat, x0 = x0_bin, y = y)
     dec_rho <- descomponer_rho(pi = pi_c, y = y, x0 = x0_bin)
     comp_S  <- comparar_S(cadenas = cadenas, x_hat = x_hat, g = g)   # no usa x0
     saveRDS(list(y = y,
                  cadenas = lapply(cadenas, function(f) f[c("BETA", "RHO", "S", "pi",
                                                           "tasa_acept", "delta_final",
                                                           "tiempo", "config")]),
                  pi = pi_c, de_pi = sqrt(pi_c * (1 - pi_c)), x_hat = x_hat,
                  diagnosticos = diag_s, metricas = met,
                  descomposicion_rho = dec_rho, comparacion_S = comp_S,
                  tasa_acept = sapply(cadenas, `[[`, "tasa_acept"),
                  delta_final = sapply(cadenas, `[[`, "delta_final"),
                  config = list(rho0 = esc$rho0, seed_ruido = esc$seed_ruido,
                                seeds_mcmc = ini$seed, inicios = ini,
                                hiper = hiper_isi, K = K_ising, n_iter = n_iter_isi,
                                burn = burn_isi, M = M, N = N),
                  tiempo = tiempo),
             sprintf("output/ising_%s.rds", esc$nivel))
     cat(sprintf("Ising %s listo: %.1f s | recuperada = %.4f (ref. %.4f)\n",
                 esc$nivel, tiempo, met[["prop_recuperada"]], met[["referencia_y"]]))
}

# Ising: tabla de métricas ----------
res_isi <- lapply(escenarios_ising$nivel, function(n) readRDS(sprintf("output/ising_%s.rds", n)))
names(res_isi) <- escenarios_ising$nivel
metricas_isi <- do.call(rbind, lapply(names(res_isi), function(n) {
     r <- res_isi[[n]]; rs <- r$diagnosticos$resumen
     data.frame(nivel = n, rho0 = r$config$rho0,
                beta_media = rs["beta", "media"], beta_q2.5 = rs["beta", "q2.5"],
                beta_q97.5 = rs["beta", "q97.5"],
                rho_media = rs["rho", "media"], rho_q2.5 = rs["rho", "q2.5"],
                rho_q97.5 = rs["rho", "q97.5"],
                acept_media = mean(r$tasa_acept),
                rhat_beta = r$diagnosticos$rhat["beta", 1],
                rhat_rho = r$diagnosticos$rhat["rho", 1],
                rhat_S = r$diagnosticos$rhat["S", 1],
                ess_beta = r$diagnosticos$ess_total[["beta"]],
                ess_rho = r$diagnosticos$ess_total[["rho"]],
                ess_S = r$diagnosticos$ess_total[["S"]],
                c_obs = r$descomposicion_rho[["c"]], E_a = r$descomposicion_rho[["E_a"]],
                E_b = r$descomposicion_rho[["E_b"]],
                c_menos_a_mas_b = r$descomposicion_rho[["suma"]],
                S_medio_arista = r$comparacion_S[["S_medio_arista"]],
                S_xhat_arista = r$comparacion_S[["S_xhat_arista"]],
                prop_recuperada = r$metricas[["prop_recuperada"]],
                referencia_y = r$metricas[["referencia_y"]],
                tiempo_s = r$tiempo)
}))
saveRDS(metricas_isi, "output/ising_metricas.rds")
print(format(metricas_isi, digits = 4), row.names = FALSE)

# Ising: influencia de beta (punto 4; solo visualización, no elige nada) ----------
r10 <- res_isi[["rho10"]]
beta_fijos <- c(0.2, r10$diagnosticos$resumen["beta", "media"], 1.0)
rho_fijo   <- r10$diagnosticos$resumen["rho", "media"]
fijos <- lapply(beta_fijos, function(b)
     gibbs_ising_fijo(y = r10$y, g = g, beta = b, rho = rho_fijo,
                      n_iter = 1000, burn = 200, seed = 1))
saveRDS(list(beta = beta_fijos, rho = rho_fijo,
             prop_recuperada = sapply(fijos, function(f)
                  metricas_ising(x_hat = f$x_hat, x0 = x0_bin, y = r10$y)[["prop_recuperada"]]),
             x_hat = lapply(fijos, `[[`, "x_hat")),
        "output/ising_beta_fijo.rds")

# Ising: figuras (comparación, pi, trazas y beta fijo) ----------
figuras_ising(x0 = x0_bin, M = M, N = N, niveles = escenarios_ising$nivel)
if ("ising" %in% args_isi) {
     escribir_sesion()
     quit(save = "no")
}

# GMRF grises: corrida completa (sin argumentos) ----------
ejecutar_gmrf()

# GMRF RGB: corrida completa (sin argumentos) ----------
ejecutar_rgb()

# Información de sesión ----------
escribir_sesion()
