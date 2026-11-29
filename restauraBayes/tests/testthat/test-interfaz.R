test_that("leer_imagen detecta el tipo y aplica la codificación binaria", {
     b <- leer_imagen(ruta_ext("figura_binaria.png"))
     expect_s3_class(b, "imagen")
     expect_identical(b$tipo, "binaria")
     expect_identical(c(b$M, b$N), c(16L, 16L))
     crudo <- png::readPNG(ruta_ext("figura_binaria.png"))
     expect_identical(b$datos, ifelse(as.vector(crudo) == 0, 1, -1))   # 0 (negro) -> +1
     expect_identical(leer_imagen(ruta_ext("figura_grises.png"))$tipo, "grises")
     r <- leer_imagen(ruta_ext("figura_rgb.png"))
     expect_identical(r$tipo, "rgb")
     expect_identical(dim(r$datos), c(256L, 3L))
     # canal alfa
     f <- tempfile(fileext = ".png")
     png::writePNG(array(c(png::readPNG(ruta_ext("figura_rgb.png")), rep(1, 256)), c(16, 16, 4)), f)
     expect_identical(leer_imagen(f)$datos, r$datos)
})

test_that("contaminar() coincide con contaminar_* y exige semilla", {
     b <- leer_imagen(ruta_ext("figura_binaria.png"))
     gr <- leer_imagen(ruta_ext("figura_grises.png"))
     r <- leer_imagen(ruta_ext("figura_rgb.png"))
     expect_identical(contaminar(b, 0.1, 2101)$datos, contaminar_ising(b$datos, 0.1, 2101))
     expect_identical(contaminar(gr, 0.1, 3101)$datos, contaminar_gmrf(gr$datos, 0.1, 3101))
     expect_identical(contaminar(r, 0.2, 4201)$datos, contaminar_rgb(r$datos, 0.2, 4201))
     expect_error(contaminar(b, 0.1), "semilla")
})

test_that("hiperparámetros e inicios por defecto son los del proyecto", {
     expect_identical(hiper_por_defecto("ising"), list(a_b = 2, b_b = 2, a_r = 1, b_r = 1, delta_ini = 0.05))
     expect_identical(hiper_por_defecto("grises"), hiper_por_defecto("gmrf"))
     expect_identical(inicios_por_defecto("gmrf")$lambda, c(10, 100, 1000))
     expect_identical(inicios_por_defecto("rgb")$sigma, c(0.002, 0.02, 0.2))
     expect_equal(nrow(inicios_por_defecto("ising", 5)), 5)
     expect_identical(inicios_por_defecto("ising")$rho_ini, c(0.06, 0.25, 0.45))
})

test_that("ningún inicio por defecto coincide con los valores verdaderos de la simulación", {
     # Valores verdaderos: rho0 (Ising) y sigma0^2 (varianza del ruido en los GMRF).
     # tau, lambda, Omega y mu no tienen valor verdadero en la simulación (solo se simula
     # el ruido), pero se revisa igualmente que rho no sea un nivel de ruido y que las
     # varianzas (sigma2, Sigma) no sean sigma0^2 ni sigma0.
     rho0  <- c(0.05, 0.10, 0.20)
     s0_2  <- rho0^2                       # 0.0025, 0.01, 0.04
     choca <- function(v, ref) any(abs(outer(v, ref, "-")) < 1e-12)
     for (n in 1:12) {
          i <- inicios_por_defecto("ising", n)
          expect_false(choca(i$rho_ini, rho0), label = sprintf("rho_ini (%d cadenas)", n))
          gm <- inicios_por_defecto("gmrf", n)
          expect_false(choca(gm$sigma2, s0_2), label = sprintf("sigma2 (%d cadenas)", n))
          rg <- inicios_por_defecto("rgb", n)
          expect_false(choca(rg$sigma, s0_2), label = sprintf("Sigma (%d cadenas)", n))
          expect_equal(nrow(i), n); expect_equal(nrow(gm), n); expect_equal(nrow(rg), n)
     }
})

test_that("restaurar() valida n_iter y burn", {
     y <- contaminar(leer_imagen(ruta_ext("figura_binaria.png")), 0.1, 2101)
     expect_error(restaurar(y, n_iter = 10, burn = 10, progreso = FALSE), "menor que")
     expect_error(restaurar(y, n_iter = 10, burn = 20, progreso = FALSE), "menor que")
     expect_error(restaurar(y, n_iter = 10.5, burn = 2, progreso = FALSE), "entero positivo")
     expect_error(restaurar(y, n_iter = 10, burn = 0, progreso = FALSE), "entero positivo")
     expect_error(restaurar(y, n_iter = 10, progreso = FALSE), "entero positivo")
})

test_that("restaurar(): progreso TRUE / FALSE y paralelo dan las mismas cadenas", {
     withr_op <- options(cli.progress_show_after = 0); on.exit(options(withr_op))
     casos <- list(binaria = list(f = "figura_binaria.png", nivel = 0.1, s = 2101,
                                  campos = c("BETA", "RHO", "S", "pi")),
                   grises = list(f = "figura_grises.png", nivel = 0.1, s = 3101,
                                 campos = c("SIGMA2", "MU", "TAU", "LAMBDA", "X_MON", "media_x")),
                   rgb = list(f = "figura_rgb.png", nivel = 0.2, s = 4201,
                              campos = c("SIGMA", "OMEGA", "MU", "LAMBDA", "X_MON", "media_x")))
     for (ca in casos) {
          y <- contaminar(leer_imagen(ruta_ext(ca$f)), ca$nivel, ca$s)
          set.seed(123); antes <- .Random.seed
          a <- suppressMessages(restaurar(y, n_iter = 40, burn = 10, K = 5, progreso = TRUE,
                                          paralelo = FALSE, n_calibracion = 3))
          b <- restaurar(y, n_iter = 40, burn = 10, K = 5, progreso = FALSE, paralelo = FALSE)
          c2 <- restaurar(y, n_iter = 40, burn = 10, K = 5, progreso = FALSE, paralelo = TRUE)
          expect_s3_class(a, "restauracion")
          for (k in 1:3) for (o in ca$campos) {
               expect_identical(a$cadenas[[k]][[o]], b$cadenas[[k]][[o]])
               expect_identical(c2$cadenas[[k]][[o]], b$cadenas[[k]][[o]])
          }
          expect_identical(a$estimacion, b$estimacion)
     }
})

test_that("restaurar() equivale a llamar directamente a los muestreadores", {
     g  <- construir_grafo(16, 16)
     y  <- contaminar(leer_imagen(ruta_ext("figura_grises.png")), 0.1, 3101)
     f  <- restaurar(y, n_iter = 30, burn = 10, progreso = FALSE, paralelo = FALSE)
     pm <- definir_pix_monitor(16, 16)$k
     x3 <- media_condicional_gmrf(y = y$datos, g = g, sigma2 = var(y$datos), mu = mean(y$datos),
                                  tau = 1e-3, lambda = 100)
     d3 <- mcmc_gmrf(y = y$datos, g = g, n_iter = 30, burn = 10, hiper = hiper_por_defecto("gmrf"),
                     ini = list(sigma2 = 0.2, tau = 10, lambda = 1000, mu = 0.8, x = x3, sd_x = 0),
                     seed = 3, pix_monitor = pm)
     for (o in c("SIGMA2", "MU", "TAU", "LAMBDA", "X_MON", "media_x", "var_x"))
          expect_identical(f$cadenas[[3]][[o]], d3[[o]])
     yb <- contaminar(leer_imagen(ruta_ext("figura_binaria.png")), 0.1, 2101)
     fb <- restaurar(yb, n_iter = 30, burn = 10, K = 5, progreso = FALSE, paralelo = FALSE)
     d1 <- mcmc_ising(y = yb$datos, g = g, n_iter = 30, burn = 10, K = 5, beta0 = 0.3,
                      rho_ini = 0.06, seed = 1)
     expect_identical(fb$cadenas[[1]]$BETA, d1$BETA)
     expect_identical(fb$cadenas[[1]]$pi, d1$pi)
})

test_that("métodos y evaluar() funcionan", {
     img <- leer_imagen(ruta_ext("figura_binaria.png"))
     y   <- contaminar(img, 0.1, 2101)
     fit <- restaurar(y, n_iter = 40, burn = 10, K = 5, progreso = FALSE, paralelo = FALSE)
     expect_output(print(fit), "Ising")
     s <- summary(fit)
     expect_s3_class(s, "summary.restauracion")
     expect_true(all(c("media", "q2.5", "q97.5", "ess", "rhat", "rhat_sup") %in% names(s$tabla)))
     expect_output(print(s), "aceptaci")
     ev <- evaluar(fit, img)
     expect_named(ev, c("prop_recuperada", "referencia_y"))
     expect_identical(ev[["referencia_y"]], mean(y$datos == img$datos))
     f <- tempfile(fileext = ".png"); grDevices::png(f); plot(fit); grDevices::dev.off()
     expect_true(file.exists(f))
     r   <- leer_imagen(ruta_ext("figura_rgb.png"))
     fr  <- restaurar(contaminar(r, 0.1, 4101), n_iter = 30, burn = 10, progreso = FALSE, paralelo = FALSE)
     er  <- evaluar(fr, r)
     expect_identical(rownames(er), c("global", "R", "G", "B"))
     expect_error(evaluar(fr, img), "coincide")
})
