# Valores de referencia calculados con el código ORIGINAL del proyecto (01-04 y src/,
# antes de crear el paquete) sobre las imágenes 16 x 16 de inst/extdata. Se comparan en
# representación hexadecimal exacta: cualquier cambio en la lógica o en el orden de
# consumo del RNG los altera.
# Los valores hexadecimales exactos dependen de la BLAS/LAPACK y de la arquitectura
# (operaciones de punto flotante en Cholesky, crossprod, etc.); se generaron en x86_64
# Linux, por lo que estas pruebas solo corren en esa plataforma.
es_x86_64_linux <- Sys.info()[["sysname"]] == "Linux" && R.version$arch == "x86_64"

g  <- construir_grafo(16, 16)
pm <- definir_pix_monitor(16, 16, 7, 4242)$k

test_that("mcmc_ising reproduce el código original bit a bit", {
     skip_on_cran()
     skip_if_not(es_x86_64_linux, "valores de referencia generados en x86_64 Linux")
     x0 <- leer_imagen(ruta_ext("figura_binaria.png"))$datos
     y  <- contaminar_ising(x0, 0.1, 2101)
     a  <- mcmc_ising(y = y, g = g, n_iter = 60, burn = 20, a_b = 2, b_b = 2, a_r = 1, b_r = 1,
                      delta = 0.05, K = 5, beta0 = 0.8, rho_ini = 0.25, seed = 2)
     expect_identical(hx(c(sum(y), sum(a$BETA), sum(a$RHO), sum(a$S), sum(a$pi * seq_along(a$pi)))),
                      c("-0x1.58p+6", "0x1.6041bfe1e66cap+5", "0x1.a32c28c37428bp+2",
                        "0x1.5a6p+14", "0x1.2f0099999999ap+13"))
})

test_that("mcmc_gmrf reproduce el código original bit a bit", {
     skip_on_cran()
     skip_if_not(es_x86_64_linux, "valores de referencia generados en x86_64 Linux")
     y <- contaminar_gmrf(leer_imagen(ruta_ext("figura_grises.png"))$datos, 0.1, 3101)
     b <- mcmc_gmrf(y = y, g = g, n_iter = 60, burn = 20, hiper = hiper_por_defecto("gmrf"),
                    ini = list(sigma2 = 0.02, tau = 1, lambda = 100, mu = 0.5, x = NULL, sd_x = 0.1),
                    seed = 2, pix_monitor = pm)
     expect_identical(hx(c(sum(y), sum(b$SIGMA2), sum(b$TAU), sum(b$LAMBDA), sum(b$X_MON),
                           sum(b$media_x), sum(b$var_x))),
                      c("0x1.bfeee34e0ad3ep+6", "0x1.7ed09435aaf78p-1", "0x1.0f37a1bbbba61p+3",
                        "0x1.a3da9daccc29cp+10", "0x1.2c9e80ae18e5bp+8", "0x1.bebe49bf526abp+6",
                        "0x1.492133f90540dp+0"))
})

test_that("mcmc_rgb reproduce el código original bit a bit", {
     skip_on_cran()
     skip_if_not(es_x86_64_linux, "valores de referencia generados en x86_64 Linux")
     Y  <- contaminar_rgb(leer_imagen(ruta_ext("figura_rgb.png"))$datos, 0.2, 4201)
     X3 <- media_condicional_rgb(Y = Y, g = g, Sigma = cov(Y), Omega = 0.01 * diag(3),
                                 mu = colMeans(Y), lambda = 1000)
     d  <- mcmc_rgb(Y = Y, g = g, n_iter = 60, burn = 20, hiper = hiper_por_defecto("rgb"),
                    ini = list(Sigma = 0.2 * diag(3), Omega = diag(3), mu = rep(0.8, 3),
                               lambda = 1e4, X = X3, sd_x = 0), seed = 3, pix_monitor = pm)
     expect_identical(hx(c(sum(Y), sum(d$SIGMA), sum(d$OMEGA), sum(d$MU), sum(d$LAMBDA),
                           sum(d$X_MON), sum(d$media_x))),
                      c("0x1.e8c27df72e40dp+8", "0x1.b55b00fcfba2fp+2", "0x1.13b271d99b208p+8",
                        "0x1.d638e81ab07d9p+6", "0x1.48eb155c88e59p+15", "0x1.61506e47aa02cp+10",
                        "0x1.e9524106f01bcp+8"))
})

test_that("mcmc_rgb con checkpoint a mitad de la corrida da la misma cadena", {
     Y   <- contaminar_rgb(leer_imagen(ruta_ext("figura_rgb.png"))$datos, 0.1, 4101)
     ini <- list(Sigma = 0.02 * diag(3), Omega = 0.1 * diag(3), mu = rep(0.5, 3), lambda = 1e3, sd_x = 0.1)
     ref <- mcmc_rgb(Y = Y, g = g, n_iter = 40, burn = 10, hiper = hiper_por_defecto("rgb"),
                     ini = ini, seed = 2, pix_monitor = pm)
     ck  <- tempfile(fileext = ".rds")
     expect_null(mcmc_rgb(Y = Y, g = g, n_iter = 40, burn = 10, hiper = hiper_por_defecto("rgb"),
                          ini = ini, seed = 2, pix_monitor = pm, ckpt = ck, parar_en = 17))
     expect_true(file.exists(ck))
     set.seed(999)   # el estado global del RNG no debe importar al reanudar
     rea <- mcmc_rgb(Y = Y, g = g, n_iter = 40, burn = 10, hiper = hiper_por_defecto("rgb"),
                     ini = ini, seed = 2, pix_monitor = pm, ckpt = ck)
     expect_identical(rea$reanudada_en, 18)
     for (o in c("SIGMA", "OMEGA", "MU", "LAMBDA", "X_MON", "media_x", "var_x", "tasa_acept"))
          expect_identical(rea[[o]], ref[[o]])
     expect_false(file.exists(ck))
})
