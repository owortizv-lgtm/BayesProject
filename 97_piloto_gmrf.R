# Piloto de iteraciones del GMRF en escala de grises ----------
# Uso: Rscript 97_piloto_gmrf.R (desde la raíz del proyecto).
# Solo sigma0 = 0.10 (semilla de ruido declarada 3101), una cadena (seed 1).
# Objetivo: elegir n_iter y burn (iguales para los 3 escenarios) por la
# estabilización de las trazas y el ESS de tau y lambda (ESS total >= 400 con 3 cadenas).
# La imagen original solo se usa para contaminar; aquí NO se calcula ninguna métrica.

source("01_grafo.R")
source("03_gmrf_grises.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# Configuración declarada ----------
sigma0     <- 0.10
seed_ruido <- 3101
n_iter_pil <- 3000
burn_pil   <- 1000          # calentamiento con calibración de pasos
hiper_gmrf <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1,
                   a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01)
ini_pil    <- list(sigma2 = 0.001, tau = 0.1, lambda = 10)   # inicios de la cadena 1

camera <- png::readPNG("imagenes/camera_grises.png")
M <- nrow(camera); N <- ncol(camera)
g  <- construir_grafo(M, N)
y  <- contaminar_gmrf(x0 = as.vector(camera), sigma0 = sigma0, seed = seed_ruido)
pm <- definir_pix_monitor(M = M, N = N, n_extra = 7, seed = 4242)

# MCMC piloto ----------
fit <- mcmc_gmrf(y = y, g = g, n_iter = n_iter_pil, burn = burn_pil, hiper = hiper_gmrf,
                 ini = ini_pil, seed = 1, pix_monitor = pm$k, verbose = TRUE)

# ESS por iteración tras el calentamiento e iteraciones necesarias ----------
post <- (burn_pil + 1):n_iter_pil
tabla <- t(sapply(c(sigma2 = "SIGMA2", mu = "MU", tau = "TAU", lambda = "LAMBDA"),
                  function(p) {
                       v   <- fit[[p]][post]
                       ess <- as.numeric(coda::effectiveSize(coda::mcmc(v)))
                       c(media = mean(v), ess = ess, ess_por_iter = ess / length(post),
                         n_post_para_400_con_3 = ceiling((400 / 3) / (ess / length(post))))
                  }))
# estabilización: medias por tercios de la parte post-calentamiento
tercios <- t(sapply(c("SIGMA2", "MU", "TAU", "LAMBDA"), function(p)
     tapply(fit[[p]][post], cut(seq_along(post), 3, labels = FALSE), mean)))
seg_iter <- fit$tiempo / n_iter_pil

saveRDS(list(y = y, ajuste = fit, tabla = tabla, tercios = tercios, seg_iter = seg_iter,
             config = list(sigma0 = sigma0, seed_ruido = seed_ruido, n_iter = n_iter_pil,
                           burn = burn_pil, hiper = hiper_gmrf, ini = ini_pil, seed = 1,
                           pix_monitor = pm)),
        "output/gmrf_piloto.rds")

# Trazas del piloto ----------
png("figuras/gmrf_piloto_trazas.png", width = 1000, height = 600)
par(mfrow = c(2, 2), mar = c(4, 4.5, 2.5, 1))
etq <- list(SIGMA2 = quote(sigma^2), MU = quote(mu), TAU = quote(tau), LAMBDA = quote(lambda))
for (p in names(etq)) {
     plot(fit[[p]], type = "l", xlab = "Iteración", ylab = as.expression(etq[[p]]),
          main = bquote("Piloto: traza de" ~ .(etq[[p]]) ~ "(" * sigma[0] == "0.10" * ")"),
          log = if (p %in% c("TAU", "LAMBDA", "SIGMA2")) "y" else "")
     abline(v = burn_pil, lty = 2, col = "gray50")
}
invisible(dev.off())

print(round(tabla, 4))
print(signif(tercios, 4))
cat(sprintf("Aceptación post-burn: tau = %.3f, lambda = %.3f | pasos finales: %.3f, %.3f | %.3f s/iter\n",
            fit$tasa_acept[["tau"]], fit$tasa_acept[["lambda"]],
            fit$paso_final[["tau"]], fit$paso_final[["lambda"]], seg_iter))
