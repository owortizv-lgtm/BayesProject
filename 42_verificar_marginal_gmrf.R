# Verificación independiente del MCMC del GMRF en grises (x integrado) ----------
# Uso: Rscript 42_verificar_marginal_gmrf.R  (después de Rscript 30_ejecutar.R gmrf).
# Solo usa y y las cadenas guardadas en output/gmrf_sig*.rds; NO lee la imagen original.
# Marginal (teoria.tex, \section{Escala de grises: X ~ N(mu 1, Q^-1), y | x ~ N(x, sigma2 I)):
#   y | theta ~ N(mu 1, Q^-1 + sigma2 I). Con Qp = Q + I / sigma2 y r = y - mu 1:
#   log p(y | theta) = 0.5 log|Q| - 0.5 log|Qp| - (P/2) log sigma2 - (P/2) log(2 pi)
#                      - 0.5 [r'r / sigma2 - (r / sigma2)' Qp^-1 (r / sigma2)].
# Se suma el log de las previas (IG, N, Gamma, Gamma) y el jacobiano de la escala log
# (log sigma2 + log tau + log lambda), es decir, densidad en (log s2, log lam, log tau, mu).

source("01_grafo.R")
source("04_gmrf_grises.R")   # preparar_logdet (misma factorización simbólica que el MCMC)
dir.create("figuras", showWarnings = FALSE)

# Log posterior marginal ----------
# fac: salida de preparar_logdet(L). Q = lambda (L + (tau / lambda) I).
log_post_marginal <- function(par, y, fac, h) {
     s2 <- exp(par[["log_s2"]]); lam <- exp(par[["log_lam"]])
     tau <- exp(par[["log_tau"]]); mu <- par[["mu"]]
     P  <- length(y)
     ch_q  <- tryCatch(Matrix::update(fac$ch, fac$Ls, mult = tau / lam), error = function(e) NULL)
     ch_qp <- tryCatch(Matrix::update(fac$ch, fac$Ls, mult = (tau + 1 / s2) / lam),
                       error = function(e) NULL)
     if (is.null(ch_q) || is.null(ch_qp)) return(-Inf)
     ld  <- function(ch) P * log(lam) +
          as.numeric(Matrix::determinant(ch, logarithm = TRUE, sqrt = FALSE)$modulus)
     r   <- y - mu; b <- r / s2
     sol <- as.vector(Matrix::solve(ch_qp, b, system = "A")) / lam     # Qp^-1 b
     loglik <- 0.5 * ld(ch_q) - 0.5 * ld(ch_qp) - P / 2 * log(s2) - P / 2 * log(2 * pi) -
               0.5 * (sum(r^2) / s2 - sum(b * sol))
     logprev <- -(h$a_s + 1) * log(s2) - h$b_s / s2 - (mu - h$m_mu)^2 / (2 * h$s2_mu) +
                (h$a_t - 1) * log(tau) - h$b_t * tau + (h$a_l - 1) * log(lam) - h$b_l * lam
     loglik + logprev + log(s2) + log(tau) + log(lam)                # + jacobiano
}

# Verificación de la fórmula contra la normal densa (malla 5 x 4) ----------
verificar_formula <- function(seed = 1) {
     set.seed(seed)
     gp <- construir_grafo(5, 4); y <- runif(gp$P)
     h0 <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1, a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01)
     par <- c(log_s2 = log(0.03), log_lam = log(7), log_tau = log(0.2), mu = 0.4)
     lp  <- log_post_marginal(par = par, y = y, fac = preparar_logdet(gp$L), h = h0)
     # densa: y ~ N(mu 1, Q^-1 + s2 I)
     Q  <- as.matrix(0.2 * diag(gp$P) + 7 * gp$L)
     S  <- solve(Q) + 0.03 * diag(gp$P)
     R  <- chol(S); z <- backsolve(R, y - 0.4, transpose = TRUE)
     ll <- -sum(log(diag(R))) - gp$P / 2 * log(2 * pi) - 0.5 * sum(z^2)
     lpr <- -(h0$a_s + 1) * log(0.03) - h0$b_s / 0.03 - (0.4 - h0$m_mu)^2 / (2 * h0$s2_mu) +
            (h0$a_t - 1) * log(0.2) - h0$b_t * 0.2 + (h0$a_l - 1) * log(7) - h0$b_l * 7 +
            log(0.03) + log(0.2) + log(7)
     c(disperso = lp, denso = ll + lpr, dif = lp - (ll + lpr))
}
ver <- verificar_formula()
cat(sprintf("Verificación (malla 5x4): diferencia disperso - denso = %.2e\n", ver[["dif"]]))
stopifnot(abs(ver[["dif"]]) < 1e-8)

# Análisis por escenario ----------
# Moda conjunta: inicio declarado (no usa x0 ni el MCMC): s2 = 0.01, lambda = 10,
# tau = 0.01, mu = mean(y); Nelder-Mead y luego BFGS. Marginales de sigma2 y lambda:
# grilla 41 x 41 en (log s2, log lam), centrada en la moda (+- 6 DE de Laplace), con
# tau y mu fijos en la moda conjunta; masa en el borde reportada.
analizar_escenario <- function(r, g, fac, n_grilla = 41, ancho = 6) {
     y <- r$y; h <- r$config$hiper
     f <- function(p) -log_post_marginal(par = c(log_s2 = p[1], log_lam = p[2],
                                                  log_tau = p[3], mu = p[4]),
                                         y = y, fac = fac, h = h)
     op <- optim(c(log(0.01), log(10), log(0.01), mean(y)), f, method = "Nelder-Mead",
                 control = list(maxit = 3000, reltol = 1e-12))
     op <- optim(op$par, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 500))
     H  <- optimHess(op$par, f)
     se <- sqrt(diag(solve(H)))
     moda <- c(sigma2 = exp(op$par[1]), lambda = exp(op$par[2]), tau = exp(op$par[3]),
               mu = op$par[4])
     # grilla en (log s2, log lam)
     u <- op$par[1] + seq(-ancho, ancho, length.out = n_grilla) * se[1]
     v <- op$par[2] + seq(-ancho, ancho, length.out = n_grilla) * se[2]
     G <- matrix(NA_real_, n_grilla, n_grilla)
     for (i in seq_along(u)) for (j in seq_along(v))
          G[i, j] <- -f(c(u[i], v[j], op$par[3], op$par[4]))
     W <- exp(G - max(G)); W <- W / sum(W)
     p_s2 <- rowSums(W); p_lam <- colSums(W)
     resumir <- function(z, p) {
          cp <- cumsum(p)
          c(media = sum(p * z), q2.5 = approx(cp, z, 0.025, ties = "ordered", rule = 2)$y,
            q97.5 = approx(cp, z, 0.975, ties = "ordered", rule = 2)$y)
     }
     marginal <- rbind(sigma2 = resumir(exp(u), p_s2), lambda = resumir(exp(v), p_lam))
     rs <- r$diagnosticos$resumen
     tabla <- data.frame(parametro = c("sigma2", "lambda", "tau", "mu"),
                         mcmc_media = rs[c("sigma2", "lambda", "tau", "mu"), "media"],
                         mcmc_q2.5 = rs[c("sigma2", "lambda", "tau", "mu"), "q2.5"],
                         mcmc_q97.5 = rs[c("sigma2", "lambda", "tau", "mu"), "q97.5"],
                         moda_conjunta = moda[c("sigma2", "lambda", "tau", "mu")],
                         marg_media = c(marginal[, "media"], NA, NA),
                         marg_q2.5 = c(marginal[, "q2.5"], NA, NA),
                         marg_q97.5 = c(marginal[, "q97.5"], NA, NA), row.names = NULL)
     list(moda = moda, se_log = se, corr = cov2cor(solve(H)), convergencia = op$convergence,
          log_post_moda = -op$value, grilla = list(log_s2 = u, log_lam = v, log_post = G),
          masa_borde = sum(W[c(1, n_grilla), ]) + sum(W[, c(1, n_grilla)]),
          marginal = marginal, tabla = tabla)
}

niveles <- c("sig05", "sig10", "sig20")
t0  <- proc.time()[["elapsed"]]
res <- lapply(niveles, function(n) {
     r   <- readRDS(sprintf("output/gmrf_%s.rds", n))
     g   <- construir_grafo(r$config$M, r$config$N)
     out <- analizar_escenario(r = r, g = g, fac = preparar_logdet(g$L))
     out$sigma0 <- r$config$sigma0
     cat(sprintf("== %s (sigma0 = %.2f) | masa en borde = %.1e\n", n, r$config$sigma0,
                 out$masa_borde))
     print(format(out$tabla, digits = 4), row.names = FALSE)
     out
})
names(res) <- niveles
saveRDS(list(resultados = res, verificacion_formula = ver,
             tiempo = proc.time()[["elapsed"]] - t0), "output/gmrf_marginal.rds")

# Figura: contornos de la marginal (sigma2, lambda) con la nube MCMC ----------
png("figuras/gmrf_marginal.png", width = 1200, height = 420)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
for (n in niveles) {
     m  <- res[[n]]; r <- readRDS(sprintf("output/gmrf_%s.rds", n))
     post <- seq(r$config$burn + 1, r$config$n_iter, by = 10)   # nube adelgazada
     s2_mc  <- unlist(lapply(r$cadenas, function(f) f$SIGMA2[post]))
     lam_mc <- unlist(lapply(r$cadenas, function(f) f$LAMBDA[post]))
     cad    <- rep(seq_along(r$cadenas), each = length(post))
     Z <- exp(m$grilla$log_post - max(m$grilla$log_post))
     plot(log(s2_mc), log(lam_mc), pch = ".", col = adjustcolor(cad, 0.4),
          xlim = range(m$grilla$log_s2), ylim = range(m$grilla$log_lam),
          xlab = expression(log ~ sigma^2), ylab = expression(log ~ lambda),
          main = bquote("Marginal (x integrado) vs MCMC (" * sigma[0] ==
                             .(sprintf("%.2f", m$sigma0)) * ")"))
     contour(m$grilla$log_s2, m$grilla$log_lam, Z, levels = exp(-qchisq(c(0.5, 0.9, 0.99), 2) / 2),
             labels = c("50 %", "90 %", "99 %"), add = TRUE, lwd = 1.5)
     points(log(m$moda[["sigma2"]]), log(m$moda[["lambda"]]), pch = 4, cex = 2, lwd = 2)
}
invisible(dev.off())
cat(sprintf("Tiempo total: %.1f s\n", proc.time()[["elapsed"]] - t0))
