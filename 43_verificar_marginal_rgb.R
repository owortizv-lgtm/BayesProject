# Verificación del MCMC RGB con la verosimilitud marginal p(y | theta) ----------
# Uso: Rscript 43_verificar_marginal_rgb.R          (prueba + comparación con el MCMC)
#      Rscript 43_verificar_marginal_rgb.R prueba   (solo la prueba en malla pequeña)
#      Opcional: sufijo=_n35k (lee output/rgb_<nivel>_n35k.rds) y salida=<ruta .rds>
#      (por defecto output/rgb_marginal.rds); niveles=sig20 (o sig05,sig20) limita los
#      escenarios (p. ej. niveles=sig20 salida=output/rgb_marginal_sig20_n300k.rds).
# Integrando X: y | theta ~ N(mu %x% 1_P, Q^{-1} + Sigma %x% I_P), apilando por canal
# (vec de la matriz P x 3), de modo que Q = Omega %x% (I_P + lambda L) (permutación de la
# Q del informe (sección 7.1), que apila por píxel; el determinante y la forma cuadrática no cambian).
# Solo usa Y (guardada en output/rgb_*.rds); nunca la imagen original.
# Con N = Sigma^{-1} %x% I_P y Qp = Q + N (Woodbury):
#   Cov^{-1} = N - N Qp^{-1} N,  log|Cov| = log|Qp| - log|Q| - log|N|,
#   log|Q| = 3 log|I + lambda L| + P log|Omega|,  log|N| = -P log|Sigma|.

source("01_grafo.R")
source("05_gmrf_rgb.R")

# log p(y | theta) con Cholesky disperso de Qp (3P x 3P) ----------
log_marginal_rgb <- function(Y, g, Sigma, Omega, mu, lambda) {
     P  <- g$P; iS <- solve(Sigma)
     M  <- Matrix::Diagonal(P) + lambda * g$L
     Qp <- Matrix::forceSymmetric(Matrix::kronecker(Omega, M) +
                                  Matrix::kronecker(iS, Matrix::Diagonal(P)))
     ch  <- Matrix::Cholesky(Qp, perm = TRUE, LDL = FALSE, super = TRUE)
     ldQ <- function(A) as.numeric(Matrix::determinant(A, logarithm = TRUE, sqrt = FALSE)$modulus)
     ld_Qp <- ldQ(ch)
     ld_M  <- ldQ(Matrix::Cholesky(Matrix::forceSymmetric(M), perm = TRUE, LDL = FALSE))
     ld_Q  <- 3 * ld_M + P * as.numeric(determinant(Omega)$modulus)
     ld_N  <- -P * as.numeric(determinant(Sigma)$modulus)
     R  <- sweep(Y, 2, mu)
     nr <- as.vector(R %*% iS)                                    # N r
     quad <- sum(R * (R %*% iS)) - sum(nr * as.vector(Matrix::solve(ch, nr, system = "A")))
     -1.5 * P * log(2 * pi) - 0.5 * (ld_Qp - ld_Q - ld_N) - 0.5 * quad
}

# log previa (hasta constantes; parametrización del informe, sección 7.1) ----------
log_previa_rgb <- function(Sigma, Omega, mu, lambda, h) {
     ldS <- as.numeric(determinant(Sigma)$modulus); ldO <- as.numeric(determinant(Omega)$modulus)
     -0.5 * (h$nu_e + 4) * ldS - 0.5 * sum(diag(h$S_e %*% solve(Sigma))) +
          0.5 * (h$nu_om - 4) * ldO - 0.5 * sum(diag(solve(h$S_om) %*% Omega)) -
          0.5 * as.numeric(t(mu - h$m_mu) %*% solve(h$V_mu) %*% (mu - h$m_mu)) +
          (h$a_l - 1) * log(lambda) - h$b_l * lambda
}

# Parametrización sin restricciones sobre la cresta ----------
# (log lambda, log-Cholesky de Sigma, log-Cholesky de Lambda = lambda Omega, mu), con
# Omega = Lambda / lambda. Así BFGS se mueve a lo largo de la cresta lambda-Omega con
# log lambda y en la dirección identificada con Lambda. Se evalúa la misma densidad
# p(theta | y) (sin jacobiano), de modo que la moda es la de (lambda, Omega).
a_vec <- function(Sigma, Lam, mu, lambda) {
     lc <- function(S) { C <- t(chol(S)); diag(C) <- log(diag(C)); C[lower.tri(C, diag = TRUE)] }
     c(log(lambda), lc(Sigma), lc(Lam), mu)
}
de_vec <- function(v) {
     cl <- function(u) { C <- matrix(0, 3, 3); C[lower.tri(C, diag = TRUE)] <- u
                         diag(C) <- exp(diag(C)); C %*% t(C) }
     Lam <- cl(v[8:13])
     list(lambda = exp(v[1]), Sigma = cl(v[2:7]), Lam = Lam, Omega = Lam / exp(v[1]),
          mu = v[14:16])
}

# Prueba en malla pequeña: Woodbury + Cholesky disperso vs normal densa ----------
prueba_marginal_rgb <- function(M = 4, N = 5, seed = 7) {
     set.seed(seed)
     g <- construir_grafo(M, N); P <- g$P
     Y <- matrix(runif(3 * P), P, 3)
     Sigma <- crossprod(matrix(rnorm(9, sd = 0.1), 3)) + 0.01 * diag(3)
     Omega <- crossprod(matrix(rnorm(9), 3)) + diag(3)
     mu <- runif(3); lambda <- 2.5
     Cov <- kronecker(solve(Omega), solve(diag(P) + lambda * as.matrix(g$L))) +
            kronecker(Sigma, diag(P))
     r   <- as.vector(Y) - rep(mu, each = P)
     ref <- -0.5 * (3 * P * log(2 * pi) + as.numeric(determinant(Cov)$modulus) +
                    sum(r * solve(Cov, r)))
     val <- log_marginal_rgb(Y, g, Sigma, Omega, mu, lambda)
     cat(sprintf("Prueba marginal %d x %d: disperso = %.10f | denso = %.10f | dif = %.2e\n",
                 M, N, val, ref, val - ref))
     stopifnot(abs(val - ref) < 1e-8 * abs(ref))
     invisible(c(disperso = val, denso = ref))
}

# Ejecución ----------
# Plug-in theta_hat sobre la cresta: Lambda_hat = E[lambda Omega | y] (media posterior de la
# cadena lambda*Omega, 3 x 3 completa), lambda_hat = E[lambda | y], Omega = Lambda_hat /
# lambda_hat (el producto de medias E[lambda] E[Omega] se sale de la cresta).
if (sys.nframe() == 0) {
     prueba_marginal_rgb()
     args <- commandArgs(trailingOnly = TRUE)
     if (!("prueba" %in% args)) {
          niveles <- c("sig05", "sig10", "sig20")
          opc    <- function(clave, defecto) {
               v <- sub(paste0("^", clave, "="), "", grep(paste0("^", clave, "="), args, value = TRUE))
               if (length(v)) v[1] else defecto
          }
          sufijo <- opc("sufijo", ""); salida <- opc("salida", "output/rgb_marginal.rds")
          niveles <- intersect(niveles, strsplit(opc("niveles", paste(niveles, collapse = ",")), ",")[[1]])
          # un escenario por núcleo (cada evaluación de log p(y | theta) tarda ~2 s)
          res <- lapply_paralelo(setNames(niveles, niveles), function(n) {
               archivo <- sprintf("output/rgb_%s%s.rds", n, sufijo)
               r  <- readRDS(archivo)
               Y  <- r$Y; g <- construir_grafo(r$config$M, r$config$N); h <- r$config$hiper
               rs <- r$diagnosticos$resumen
               th_mcmc <- theta_plugin_rgb(rs)                  # sobre la cresta (05_gmrf_rgb.R)
               lam_hat <- th_mcmc$lambda
               S6 <- function(p, col) theta_plugin_rgb(rs, col)[[p]]
               obj <- function(v) {
                    th <- de_vec(v)
                    val <- tryCatch(log_marginal_rgb(Y, g, th$Sigma, th$Omega, th$mu, th$lambda) +
                                         log_previa_rgb(th$Sigma, th$Omega, th$mu, th$lambda, h),
                                    error = function(e) -Inf)
                    if (is.finite(val)) -val else 1e300
               }
               t0 <- proc.time()[["elapsed"]]
               # perfil en lambda con Lambda = lambda Omega fijo en E[lambda Omega] (resto en
               # medias MCMC): recorre la cresta
               perfil <- optimize(function(ll) obj(a_vec(th_mcmc$Sigma, th_mcmc$Lam, th_mcmc$mu,
                                                         exp(ll))),
                                  interval = log(lam_hat) + c(-3, 3))
               # moda posterior conjunta (BFGS desde el plug-in sobre la cresta; cada iteración
               # BFGS cuesta ~2 min, se limita a 25 y se reporta el código de convergencia)
               v0  <- a_vec(th_mcmc$Sigma, th_mcmc$Lam, th_mcmc$mu, lam_hat)
               opt <- optim(v0, obj, method = "BFGS", control = list(maxit = 25, reltol = 1e-10))
               moda <- de_vec(opt$par)
               list(archivo = archivo, n_iter = r$config$n_iter, burn = r$config$burn,
                    th_mcmc = th_mcmc, moda = moda,
                    ic = list(Sigma = list(q2.5 = S6("Sigma", "q2.5"), q97.5 = S6("Sigma", "q97.5")),
                              Lam = list(q2.5 = S6("Lam", "q2.5"), q97.5 = S6("Lam", "q97.5")),
                              mu = rs[c("mu_R", "mu_G", "mu_B"), c("q2.5", "q97.5")],
                              lambda = rs["lambda", c("q2.5", "q97.5")]),
                    lambda_perfil = exp(perfil$minimum),
                    logpost_mcmc = -obj(v0), logpost_moda = -opt$value,
                    convergencia = opt$convergence, n_eval = opt$counts,
                    tiempo = proc.time()[["elapsed"]] - t0)
          }, mc.cores = length(niveles))
          fm <- function(S, f = "%.5f") paste(sprintf(f, vech3(S)), collapse = " ")
          for (n in niveles) {
               o <- res[[n]]
               cat(sprintf("%s (%s, n_iter = %d): log post plug-in = %.2f | moda = %.2f | conv = %d | evals = %s | %.0f s\n",
                           n, o$archivo, o$n_iter, o$logpost_mcmc, o$logpost_moda, o$convergencia,
                           paste(o$n_eval, collapse = "/"), o$tiempo))
               cat("   vech Sigma (11 21 31 22 32 33) MCMC:", fm(o$th_mcmc$Sigma, "%.6f"),
                   "| moda:", fm(o$moda$Sigma, "%.6f"), "\n")
               cat("   vech Lambda = lambda Omega MCMC E[lambda Omega]:", fm(o$th_mcmc$Lam, "%.2f"),
                   "| moda:", fm(o$moda$Lam, "%.2f"), "\n")
               cat("   mu MCMC:", sprintf("%.4f", o$th_mcmc$mu), "| moda:", sprintf("%.4f", o$moda$mu), "\n")
               # elementos (diagonal y fuera de ella) de la moda dentro del IC 95 % MCMC
               dentro <- function(S, ic) vech3(S >= ic$q2.5 & S <= ic$q97.5)
               cat("   moda dentro del IC 95 % (vech 11 21 31 22 32 33): Sigma",
                   paste(as.integer(dentro(o$moda$Sigma, o$ic$Sigma)), collapse = ""),
                   "| lambda Omega", paste(as.integer(dentro(o$moda$Lam, o$ic$Lam)), collapse = ""),
                   "| mu", paste(as.integer(o$moda$mu >= o$ic$mu[, 1] & o$moda$mu <= o$ic$mu[, 2]),
                                 collapse = ""), "\n")
               if (o$convergencia == 0) {
                    cat(sprintf("   lambda MCMC = %.1f [%.1f, %.1f] | perfil = %.1f | moda = %.1f\n",
                                o$th_mcmc$lambda, o$ic$lambda[1], o$ic$lambda[2],
                                o$lambda_perfil, o$moda$lambda))
               } else {
                    cat("   BFGS NO convergió (código", o$convergencia, "): la validación se limita a",
                        "Sigma, mu y lambda*Omega; no se reporta una moda de lambda por separado.\n")
               }
          }
          saveRDS(res, salida)
     }
}
