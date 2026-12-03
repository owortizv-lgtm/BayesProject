# Piloto de iteraciones del GMRF RGB ----------
# Uso: Rscript 22_piloto_rgb.R (desde la raíz del proyecto).
# Solo sigma0 = 0.05 (semilla de ruido declarada 4051; en grises fue el peor caso),
# una cadena (seed 1, inicios de la cadena 1). Objetivo: elegir n_iter y burn (iguales
# para los 3 escenarios) por la estabilización de las trazas y el ESS de lambda y de los
# elementos de Sigma, mu y Omega (ESS combinado >= 400 con 3 cadenas).
# La imagen original solo se usa para contaminar; aquí NO se calcula ninguna métrica.

source("01_grafo.R")
source("04_gmrf_rgb.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# Configuración declarada ----------
sigma0     <- 0.05
seed_ruido <- 4051
n_iter_pil <- 3000
burn_pil   <- 1000          # calentamiento con calibración del paso de lambda
hiper_rgb  <- list(nu_e = 5, S_e = 0.005 * diag(3), m_mu = rep(0.5, 3), V_mu = diag(3),
                   nu_om = 4, S_om = diag(3), a_l = 1, b_l = 1e-4)
ini_pil    <- list(Sigma = 0.002 * diag(3), Omega = 0.01 * diag(3), mu = rep(0.2, 3),
                   lambda = 100)                                   # inicios de la cadena 1

astro <- png::readPNG("imagenes/astronaut_rgb.png")
M <- dim(astro)[1]; N <- dim(astro)[2]
g  <- construir_grafo(M, N)
Y  <- contaminar_rgb(X0 = rgb_a_mat(astro), sigma0 = sigma0, seed = seed_ruido)
rm(astro)                                                          # no se usa más
pm <- definir_pix_monitor(M = M, N = N, n_extra = 7, seed = 4242)

# MCMC piloto ----------
fit <- mcmc_rgb(Y = Y, g = g, n_iter = n_iter_pil, burn = burn_pil, hiper = hiper_rgb,
                ini = ini_pil, seed = 1, pix_monitor = pm$k, verbose = TRUE)

# ESS por iteración tras el calentamiento e iteraciones necesarias ----------
post  <- (burn_pil + 1):n_iter_pil
th    <- param_rgb(fit, filas = post)
tabla <- t(apply(th, 2, function(v) {
     ess <- as.numeric(coda::effectiveSize(coda::mcmc(v)))
     c(media = mean(v), ess = ess, ess_por_iter = ess / length(post),
       n_post_para_400_con_3 = ceiling((400 / 3) / (ess / length(post))))
}))
# estabilización: medias por tercios de la parte post-calentamiento
tercios  <- t(apply(th, 2, function(v) tapply(v, cut(seq_along(v), 3, labels = FALSE), mean)))
seg_iter <- fit$tiempo / n_iter_pil

saveRDS(list(Y = Y, ajuste = fit, tabla = tabla, tercios = tercios, seg_iter = seg_iter,
             config = list(sigma0 = sigma0, seed_ruido = seed_ruido, n_iter = n_iter_pil,
                           burn = burn_pil, hiper = hiper_rgb, ini = ini_pil, seed = 1,
                           pix_monitor = pm)),
        "output/rgb_piloto.rds")

# Trazas del piloto ----------
png("figuras/rgb_piloto_trazas.png", width = 1100, height = 700)
par(mfrow = c(2, 2), mar = c(4, 4.5, 2.5, 1))
tit <- function(e) bquote("Piloto:" ~ .(e) ~ "(" * sigma[0] == "0.05" * ")")
plot(fit$LAMBDA, type = "l", log = "y", xlab = "Iteración", ylab = quote(lambda),
     main = tit(quote(lambda)))
abline(v = burn_pil, lty = 2, col = "gray50")
matplot(sqrt(fit$SIGMA[, c("s11", "s22", "s33")]), type = "l", lty = 1, col = 2:4, log = "y",
        xlab = "Iteración", ylab = quote(sqrt(Sigma[kk])), main = tit(quote(sqrt(Sigma[kk]))))
abline(v = burn_pil, lty = 2, col = "gray50")
matplot(fit$OMEGA[, c("w11", "w22", "w33")], type = "l", lty = 1, col = 2:4, log = "y",
        xlab = "Iteración", ylab = quote(Omega[kk]), main = tit(quote(Omega[kk])))
abline(v = burn_pil, lty = 2, col = "gray50")
matplot(fit$MU, type = "l", lty = 1, col = 2:4, xlab = "Iteración", ylab = quote(mu[k]),
        main = tit(quote(mu[k])))
abline(v = burn_pil, lty = 2, col = "gray50")
invisible(dev.off())

print(signif(tabla, 4))
print(signif(tercios, 4))
cat(sprintf("Aceptación post-burn: lambda = %.3f, escala = %.3f | pasos finales: %.3f, %.3f | fallos Cholesky: %d | %.3f s/iter\n",
            fit$tasa_acept[["lambda"]], fit$tasa_acept[["escala"]], fit$paso_final[["lambda"]],
            fit$paso_final[["escala"]], fit$fallos_chol, seg_iter))
