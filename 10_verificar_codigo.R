# Verificación de la implementación sin Rcpp ----------
# Comprueba que los barridos vectorizados en R (02, 03, 04) hacen exactamente lo mismo
# que el antiguo código C++ (src/*.cpp). Para eso compara cada barrido con una traducción
# literal, píxel por píxel, de ese C++ a R (funciones *_ref), usando la misma semilla.
# También verifica vecinos, estadísticos, que los tres MCMC corren de punta a punta y la
# paralelización en Windows, y estima tiempos en 128 x 128.
# No usa las imágenes originales ni los datos de los escenarios: solo datos simulados.
# Uso (desde la raíz del proyecto): Rscript 10_verificar_codigo.R

source("01_grafo.R")
source("02_ising.R")
source("03_gmrf_grises.R")
source("04_gmrf_rgb.R")

ok <- function(cond, txt) {
     if (!isTRUE(cond)) stop("FALLA: ", txt, call. = FALSE)
     cat("  OK:", txt, "\n")
}

# Referencias: traducción literal del C++ antiguo (lento, solo para comparar) ----------
# Recorren los vecinos con A@p / A@i (formato CSC, base 0), como hacía el C++.
vecinos_A <- function(A, i) A@i[(A@p[i] + 1):A@p[i + 1]] + 1   # i en base 1

barrido_ising_ref <- function(x, g, beta, h, n_barridos = 1) {
     col <- colorear_tablero(g$M, g$N)
     for (b in seq_len(n_barridos)) for (c in 0:1) for (i in seq_len(g$P)) {
          if (col[i] != c) next
          s <- sum(x[vecinos_A(g$A, i)])
          p <- 1 / (1 + exp(-(2 * beta * s + 2 * h[i])))
          x[i] <- if (runif(1) < p) 1 else -1
     }
     x
}

barrido_gmrf_ref <- function(x, g, y, sigma2, mu, tau, lambda) {
     col <- colorear_tablero(g$M, g$N)
     for (c in 0:1) for (i in seq_len(g$P)) {
          if (col[i] != c) next
          s <- Reduce(`+`, x[vecinos_A(g$A, i)], 0)      # suma en el mismo orden que C++
          ps <- 1 / sigma2
          v <- 1 / (ps + tau + lambda * g$d[i])
          m <- v * (y[i] * ps + tau * mu + lambda * s)
          x[i] <- rnorm(1, mean = m, sd = sqrt(v))
     }
     x
}

barrido_rgb_ref <- function(X, g, Y, Sigma_inv, Omega, mu, lambda) {
     col <- colorear_tablero(g$M, g$N)
     for (c in 0:1) for (i in seq_len(g$P)) {
          if (col[i] != c) next
          s  <- colSums(X[vecinos_A(g$A, i), , drop = FALSE])
          b  <- Sigma_inv %*% Y[i, ] + Omega %*% mu + lambda * Omega %*% s
          C  <- t(chol(Sigma_inv + (1 + lambda * g$d[i]) * Omega))   # C C' = precisión
          w  <- forwardsolve(C, b) + rnorm(3)                          # C^{-1} b + z
          X[i, ] <- backsolve(t(C), w)                                 # C^{-T} (.)
     }
     X
}

# 1. Vecinos y estadísticos (grillas pequeñas, incluida una no cuadrada) ----------
cat("1. Vecinos y estadísticos\n")
for (dims in list(c(16, 16), c(7, 11), c(2, 3))) {
     g   <- construir_grafo(dims[1], dims[2]); vec <- preparar_vecinos(g)
     # A reconstruida desde preparar_vecinos (sin el píxel fantasma) debe ser igual a A
     filas <- unlist(lapply(vec$color, function(cc) rep(cc$idx, 4)))
     cols  <- unlist(lapply(vec$color, function(cc) c(cc$v1, cc$v2, cc$v3, cc$v4)))
     dentro <- cols <= g$P
     A2 <- Matrix::sparseMatrix(i = filas[dentro], j = cols[dentro], x = 1, dims = dim(g$A))
     ok(max(abs(A2 - g$A)) == 0, sprintf("vecinos == A en %d x %d", dims[1], dims[2]))
     # cada color aparece en orden creciente y los vecinos v1 < v2 < v3 < v4 (como en A)
     ok(all(sapply(vec$color, function(cc) !is.unsorted(cc$idx))), "idx en orden creciente")
     set.seed(10)
     x <- sample(c(-1, 1), g$P, replace = TRUE); z <- rnorm(g$P)
     X <- matrix(rnorm(3 * g$P), g$P, 3)
     ok(all.equal(estadistico_S(x, vec), as.numeric(t(x) %*% g$A %*% x) / 2), "S(x) = x'Ax / 2")
     ok(all.equal(suma_dif2(z, vec), as.numeric(t(z) %*% g$L %*% z)), "suma_dif2 = x'Lx")
     ok(all.equal(cruz_dif_rgb(X, vec), as.matrix(t(X) %*% g$L %*% X),
                  check.attributes = FALSE), "cruz_dif_rgb = X'LX")
}

# 2. Barridos: vectorizado == traducción literal del C++ (misma semilla) ----------
cat("2. Barridos vectorizados frente a la referencia píxel a píxel\n")
g <- construir_grafo(16, 13); vec <- preparar_vecinos(g); P <- g$P
set.seed(20)
y <- sample(c(-1, 1), P, replace = TRUE); rho <- 0.15; beta <- 0.7
# Ising con datos (1 barrido) y sin datos (K = 5 barridos, como en el exchange)
set.seed(1); a <- barrido_ising(x = y, vec = vec, beta = beta, rho = rho, y = y)
set.seed(1); b <- barrido_ising_ref(x = y, g = g, beta = beta, h = 0.5 * log((1 - rho) / rho) * y)
ok(identical(a, b), "Ising con datos: idéntico")
set.seed(2); a <- barrido_ising(x = y, vec = vec, beta = beta, n_barridos = 5)
set.seed(2); b <- barrido_ising_ref(x = y, g = g, beta = beta, h = numeric(P), n_barridos = 5)
ok(identical(a, b), "Ising sin datos, 5 barridos: idéntico")
# GMRF grises
yg <- runif(P); xg <- yg + rnorm(P, sd = 0.1)
set.seed(3); a <- barrido_gmrf(x = xg, vec = vec, y = yg, sigma2 = 0.01, mu = 0.5,
                              tau = 0.2, lambda = 30)
set.seed(3); b <- barrido_gmrf_ref(x = xg, g = g, y = yg, sigma2 = 0.01, mu = 0.5,
                                  tau = 0.2, lambda = 30)
ok(identical(a, b), "GMRF grises: idéntico")
# GMRF RGB (Sigma y Omega no diagonales)
Y  <- matrix(runif(3 * P), P, 3); X0r <- Y + rnorm(3 * P, sd = 0.05)
Sg <- matrix(c(4, 1, 0.5, 1, 3, 0.8, 0.5, 0.8, 5), 3) / 1000
Om <- matrix(c(40, 10, 5, 10, 30, 8, 5, 8, 50), 3)
set.seed(4); a <- barrido_gmrf_rgb(X = X0r, vec = vec, Y = Y, Sigma_inv = solve(Sg),
                                  Omega = Om, mu = c(0.4, 0.5, 0.6), lambda = 15)
set.seed(4); b <- barrido_rgb_ref(X = X0r, g = g, Y = Y, Sigma_inv = solve(Sg),
                                 Omega = Om, mu = c(0.4, 0.5, 0.6), lambda = 15)
ok(max(abs(a - b)) < 1e-10, sprintf("GMRF RGB: dif. máx. = %.1e", max(abs(a - b))))

# 3. Chequeo distribucional de la condicional de X_i (grises) ----------
# Un píxel interior de color 0 se actualiza antes que sus vecinos (color 1), así que en
# un barrido desde el mismo x su valor nuevo debe seguir N(m_i, v_i) de teoria.tex
# (\section{Escala de grises), con los vecinos de x.
cat("3. Condicional de X_i en el GMRF de grises\n")
k  <- 6 + (6 - 1) * g$M                              # píxel (6, 6): interior, color 0
stopifnot(colorear_tablero(g$M, g$N)[k] == 0, g$d[k] == 4)
pars <- list(sigma2 = 0.02, mu = 0.3, tau = 0.5, lambda = 10)
v_k <- 1 / (1 / pars$sigma2 + pars$tau + pars$lambda * g$d[k])
m_k <- v_k * (yg[k] / pars$sigma2 + pars$tau * pars$mu + pars$lambda * sum(xg[vecinos_A(g$A, k)]))
set.seed(5)
muestras <- replicate(20000, barrido_gmrf(x = xg, vec = vec, y = yg, sigma2 = pars$sigma2,
                                         mu = pars$mu, tau = pars$tau, lambda = pars$lambda)[k])
ok(abs(mean(muestras) - m_k) < 4 * sqrt(v_k / 20000), "media de X_i = m_i")
ok(abs(var(muestras) / v_k - 1) < 0.05, "varianza de X_i = v_i")

# 4. Los tres MCMC corren de punta a punta (16 x 16, pocas iteraciones) ----------
cat("4. MCMC completos en 16 x 16\n")
g <- construir_grafo(16, 16); P <- g$P
set.seed(30); y <- sample(c(-1, 1), P, replace = TRUE)
fi <- mcmc_ising(y = y, g = g, n_iter = 200, burn = 100, K = 10, beta0 = 0.3,
                 rho_ini = 0.25, seed = 1)
ok(all(is.finite(fi$BETA)) && all(fi$RHO > 0 & fi$RHO < 0.5), "mcmc_ising")
yg <- runif(P)
hiper_g <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1, a_t = 1, b_t = 1, a_l = 1, b_l = 0.01)
fg <- mcmc_gmrf(y = yg, g = g, n_iter = 200, burn = 100, hiper = hiper_g,
                ini = list(sigma2 = 0.05, tau = 1, lambda = 10), seed = 1,
                pix_monitor = c(1, 50, 200))
ok(all(is.finite(fg$SIGMA2)) && all(fg$LAMBDA > 0), "mcmc_gmrf")
Y <- matrix(runif(3 * P), P, 3)
hiper_r <- list(nu_e = 5, S_e = diag(3) * 0.01, m_mu = rep(0.5, 3), V_mu = diag(3),
                nu_om = 4, S_om = diag(3), a_l = 1, b_l = 0.01)
fr <- mcmc_rgb(Y = Y, g = g, n_iter = 200, burn = 100, hiper = hiper_r,
               ini = list(Sigma = diag(3) * 0.05, Omega = diag(3), mu = rep(0.5, 3),
                          lambda = 10), seed = 1, pix_monitor = c(1, 50, 200))
ok(all(is.finite(fr$LAMBDA)) && all(is.finite(fr$SIGMA)), "mcmc_rgb")

# 5. Paralelización portátil: mismo resultado que en secuencial ----------
cat("5. lapply_paralelo\n")
f_cad <- function(s) mcmc_ising(y = y, g = g, n_iter = 60, burn = 30, K = 5, beta0 = 0.3,
                                rho_ini = 0.25, seed = s)$BETA
par <- lapply_paralelo(1:3, f_cad, mc.cores = 3)
sec <- lapply(1:3, f_cad)
ok(identical(par, sec), sprintf("3 cadenas en paralelo == secuencial (%s)", .Platform$OS.type))

# 6. Tiempos en 128 x 128 (datos simulados) ----------
cat("6. Tiempo por iteración en 128 x 128 (datos simulados)\n")
g <- construir_grafo(128, 128); P <- g$P
set.seed(40); y <- sample(c(-1, 1), P, replace = TRUE)
t_isi <- mcmc_ising(y = y, g = g, n_iter = 20, burn = 10, K = 300, beta0 = 0.3,
                    rho_ini = 0.25, seed = 1)$tiempo / 20
t_gr  <- mcmc_gmrf(y = runif(P), g = g, n_iter = 100, burn = 50, hiper = hiper_g,
                   ini = list(sigma2 = 0.05, tau = 1, lambda = 10), seed = 1,
                   pix_monitor = 1)$tiempo / 100
t_rgb <- mcmc_rgb(Y = matrix(runif(3 * P), P, 3), g = g, n_iter = 100, burn = 50,
                  hiper = hiper_r, ini = list(Sigma = diag(3) * 0.05, Omega = diag(3),
                                              mu = rep(0.5, 3), lambda = 10),
                  seed = 1, pix_monitor = 1)$tiempo / 100
cat(sprintf("  Ising (K = 300): %.3f s/iter -> 12 000 iter = %.0f min por cadena\n",
            t_isi, t_isi * 12000 / 60))
cat(sprintf("  GMRF grises:     %.4f s/iter -> 30 000 iter = %.0f min por cadena\n",
            t_gr, t_gr * 30000 / 60))
cat(sprintf("  GMRF RGB:        %.4f s/iter -> 100 000 iter = %.0f min; 300 000 = %.0f min\n",
            t_rgb, t_rgb * 1e5 / 60, t_rgb * 3e5 / 60))
cat("\nTodo OK: la versión en R reproduce los barridos del C++.\n")
