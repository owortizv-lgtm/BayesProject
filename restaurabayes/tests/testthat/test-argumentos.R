# Qué recibe cada muestreador: se interceptan mcmc_ising(), mcmc_gmrf() y mcmc_rgb() y se
# comparan todos sus argumentos con valores distintos de los de por defecto ----------
P <- function(nombre) getFromNamespace(nombre, "restaurabayes")

# Corre expr y devuelve la lista de argumentos de cada cadena, ordenados por nombre.
interceptar <- function(expr) {
     recibidos <- list()
     espia <- function(nombre) {
          real <- P(nombre)
          function(...) {
               a <- list(...)
               recibidos[[length(recibidos) + 1]] <<- c(list(muestreador = nombre), a[order(names(a))])
               real(...)
          }
     }
     testthat::local_mocked_bindings(mcmc_ising = espia("mcmc_ising"), mcmc_gmrf = espia("mcmc_gmrf"),
                                     mcmc_rgb = espia("mcmc_rgb"), .package = "restaurabayes")
     force(expr)
     recibidos
}
esperar_args <- function(recibido, muestreador, esperado) {
     esperado <- c(list(muestreador = muestreador), esperado[order(names(esperado))])
     expect_identical(names(recibido), names(esperado))       # ni de más ni de menos
     for (p in names(esperado)) expect_equal(recibido[[p]], esperado[[p]], tolerance = 0, label = p)
}
comunes <- function(y, seed) list(g = P("construir_grafo")(y$M, y$N), n_iter = 140, burn = 60,
                                  seed = seed, progreso = NULL)

test_that("Ising: el muestreador recibe exactamente lo que pide el usuario", {
     y <- observada16("ising")
     ini <- data.frame(beta0 = c(0.41, 0.72), rho_ini = c(0.17, 0.33))
     r <- interceptar(restaurar(
          y, hiper = hiper_ising(a_beta = 3, b_beta = 5, a_rho = 2, b_rho = 7), iniciales = ini,
          control = control_mcmc(n_iter = 140, n_burn = 60, n_cadenas = 2, K = 13, paso_ini = 0.11,
                                 rango_acept = c(0.30, 0.60)),
          semilla = 500, progreso = FALSE))
     expect_length(r, 2)
     for (c in 1:2)
          esperar_args(r[[c]], "mcmc_ising", c(comunes(y, 500 + c), list(
               y = y$datos, a_b = 3, b_b = 5, a_r = 2, b_r = 7, K = 13, delta = 0.11,
               beta0 = ini$beta0[c], rho_ini = ini$rho_ini[c], rango = c(0.30, 0.60), centro = 0.45)))
})

test_that("grises: el muestreador recibe exactamente lo que pide el usuario", {
     y <- observada16("gmrf"); g <- P("construir_grafo")(16, 16)
     ini <- data.frame(sigma2 = c(0.03, 0.07), tau = c(0.4, 3), lambda = c(20, 70), mu = c(0.35, 0.6),
                       x_ini = c("suavizado", "y"), sd_x = c(0.02, 0.05))
     r <- interceptar(restaurar(
          y, hiper = hiper_gmrf(a_sigma = 2, b_sigma = 0.03, m_mu = 0.4, s2_mu = 3, a_tau = 4,
                                b_tau = 0.6, a_lambda = 5, b_lambda = 0.07), iniciales = ini,
          control = control_mcmc(n_iter = 140, n_burn = 60, n_cadenas = 2,
                                 paso_ini = c(lambda = 0.9, tau = 0.2), rango_acept = c(0.10, 0.30)),
          semilla = 500, progreso = FALSE))
     expect_length(r, 2)
     # inicio suavizado: calculado solo con y
     suave <- P("media_condicional_gmrf")(y = y$datos, g = g, sigma2 = var(y$datos),
                                          mu = mean(y$datos), tau = 1e-3, lambda = 100)
     for (c in 1:2)
          esperar_args(r[[c]], "mcmc_gmrf", c(comunes(y, 500 + c), list(
               y = y$datos, hiper = list(a_s = 2, b_s = 0.03, m_mu = 0.4, s2_mu = 3, a_t = 4, b_t = 0.6,
                                         a_l = 5, b_l = 0.07),
               ini = list(sigma2 = ini$sigma2[c], tau = ini$tau[c], lambda = ini$lambda[c],
                          mu = ini$mu[c], x = if (c == 1) suave, sd_x = ini$sd_x[c]),
               paso_ini = c(tau = 0.2, lambda = 0.9), rango = c(0.10, 0.30), centro = 0.20,
               pix_monitor = P("definir_pix_monitor")(16, 16)$k)))
})

test_that("RGB: el muestreador recibe exactamente lo que pide el usuario", {
     y <- observada16("rgb"); g <- P("construir_grafo")(16, 16)
     ini <- data.frame(sigma = c(0.03, 0.07), omega = c(0.04, 0.3), lambda = c(200, 700),
                       mu = c(0.35, 0.6), x_ini = c("y", "suavizado"), sd_x = c(0.02, 0))
     Se <- matrix(c(2, 1, 0, 1, 3, 0, 0, 0, 1), 3) / 100
     r <- interceptar(restaurar(
          y, hiper = hiper_rgb(nu_sigma = 7, S_sigma = Se, m_mu = c(0.2, 0.3, 0.4), V_mu = 2,
                               nu_omega = 6, S_omega = 0.5, a_lambda = 2, b_lambda = 0.003),
          iniciales = ini,
          control = control_mcmc(n_iter = 140, n_burn = 60, n_cadenas = 2,
                                 paso_ini = c(escala = 0.15, lambda = 0.8), rango_acept = c(0.20, 0.70)),
          semilla = 500, progreso = FALSE))
     expect_length(r, 2)
     suave <- P("media_condicional_rgb")(Y = y$datos, g = g, Sigma = cov(y$datos), Omega = 0.01 * diag(3),
                                         mu = colMeans(y$datos), lambda = 1000)
     for (c in 1:2)
          esperar_args(r[[c]], "mcmc_rgb", c(comunes(y, 500 + c), list(
               Y = y$datos, hiper = list(nu_e = 7, S_e = Se, m_mu = c(0.2, 0.3, 0.4), V_mu = 2 * diag(3),
                                         nu_om = 6, S_om = 0.5 * diag(3), a_l = 2, b_l = 0.003),
               ini = list(Sigma = ini$sigma[c] * diag(3), Omega = ini$omega[c] * diag(3),
                          mu = rep(ini$mu[c], 3), lambda = ini$lambda[c], X = if (c == 2) suave,
                          sd_x = ini$sd_x[c]),
               paso_ini = c(lambda = 0.8, escala = 0.15), rango = c(0.20, 0.70), centro = 0.45,
               pix_monitor = P("definir_pix_monitor")(16, 16)$k)))
})

test_that("el nivel y la semilla del ruido no llegan al muestreador", {
     for (m in names(tipos)) {
          y <- observada16(m)
          ct <- control_mcmc(n_iter = 60, n_burn = 20, K = 2)
          sin <- otro <- y
          sin["nivel"] <- sin["semilla"] <- list(NULL)
          otro$nivel <- 0.37; otro$semilla <- 98765
          # las corridas tan cortas avisan de los diagnósticos: aquí no importan
          a <- suppressWarnings(interceptar(restaurar(y, control = ct, progreso = FALSE)))
          b <- suppressWarnings(interceptar(restaurar(otro, control = ct, progreso = FALSE)))
          d <- suppressWarnings(interceptar(restaurar(sin, control = ct, progreso = FALSE)))
          expect_length(a, 3)
          expect_identical(b, a)
          expect_identical(d, a)
     }
})

test_that("se avisa si la semilla del ruido es la de una cadena, sin cambiar nada", {
     img <- recorte16("gmrf")
     y2 <- contaminar(img, 0.10, semilla = 2)
     expect_warning(a <- restaurar(y2, control = control_corto(), progreso = FALSE), "semilla del ruido")
     sin <- y2; sin["semilla"] <- list(NULL)
     expect_no_warning(b <- restaurar(sin, control = control_corto(), progreso = FALSE))
     expect_identical(a$config$seeds_mcmc, 1:3)
     expect_identical(a$x_hat, b$x_hat)
     expect_identical(a$cadenas, b$cadenas)
     # las semillas declaradas del proyecto no coinciden con las de las cadenas
     for (m in names(tipos)) for (s in semillas[[m]] + c(-50, 0, 100))
          expect_no_warning(restaurar(contaminar(recorte16(m), 0.10, s), control = control_corto(),
                                      progreso = FALSE))
})

test_that("se valida el tope de las semillas", {
     y <- observada16("ising"); tope <- .Machine$integer.max
     expect_error(restaurar(y, semilla = tope - 2, control = control_corto()), "demasiado grande")
     expect_error(contaminar(recorte16("ising"), 0.1, semilla = tope + 1), "demasiado grande")
     fit <- restaurar(y, semilla = tope - 3, control = control_corto(), progreso = FALSE)
     expect_identical(fit$config$seeds_mcmc[3], tope)
})

test_that("como_imagen() rechaza arreglos con 0 o con 5 canales", {
     for (tipo in c("binaria", "grises", "rgb")) for (k in c(0, 5))
          expect_error(como_imagen(array(rep(0:1, 32 * k), c(8, 8, k)), tipo), "entre 1 y 4 canales")
})

test_that("`x_ini` como factor da la misma corrida que como texto", {
     for (m in c("gmrf", "rgb")) {
          y <- observada16(m); ini <- valores_iniciales(m)
          fac <- ini; fac$x_ini <- factor(fac$x_ini)
          a <- restaurar(y, iniciales = ini, control = control_corto(), progreso = FALSE)
          b <- restaurar(y, iniciales = fac, control = control_corto(), progreso = FALSE)
          expect_identical(b$x_hat, a$x_hat)
          expect_identical(b$cadenas, a$cadenas)
     }
})

test_that("RGB con canales casi colineales: el mensaje lo dice", {
     set.seed(1)
     v <- matrix(runif(256), 16, 16)
     x <- array(c(v, v, v + 1e-8 * runif(256)), c(16, 16, 3))
     expect_error(restaurar(como_imagen(x, "rgb"), control = control_corto()), "casi exacta")
})
