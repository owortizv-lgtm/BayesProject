test_that("codificación binaria: 0 (negro) es +1 y 1 (blanco) es -1, por columnas", {
     m <- matrix(1, 4, 5); m[2, 1] <- 0; m[1, 3] <- 0
     img <- como_imagen(m, "binaria")
     expect_identical(which(img$datos == 1), c(2L, 9L))
     expect_true(all(img$datos[-c(2, 9)] == -1))
     expect_identical(as.array(img), m)
})

test_that("grises y RGB conservan valores fuera de [0, 1]; as.array() los recorta", {
     x <- matrix(seq(-0.5, 1.5, length.out = 20), 4, 5)
     img <- como_imagen(x, "grises")
     expect_identical(img$datos, as.vector(x))
     expect_identical(as.array(img, recortar = FALSE), x)
     expect_identical(range(as.array(img)), c(0, 1))
     a <- array(runif(60), c(4, 5, 3))
     expect_identical(as.array(como_imagen(a, "rgb")), a)
})

test_that("leer_imagen() trata canales y archivos inválidos", {
     f <- tempfile(fileext = ".png"); on.exit(unlink(f))
     g <- matrix(round(runif(64) * 255) / 255, 8, 8)
     png::writePNG(array(c(g, g, g, rep(1, 64)), c(8, 8, 4)), f)      # gris como RGBA opaco
     expect_identical(leer_imagen(f, "grises")$datos, as.vector(g))
     expect_identical(dim(leer_imagen(f, "rgb")$datos), c(64L, 3L))
     expect_error(leer_imagen(f, "binaria"), "no es binaria")
     png::writePNG(array(c(g, g, g, rep(0.5, 64)), c(8, 8, 4)), f)
     expect_error(leer_imagen(f, "rgb"), "transparencia")
     writeLines("no es un png", f)
     expect_error(leer_imagen(f), "No se pudo leer como PNG")
     expect_error(leer_imagen(file.path(tempdir(), "no-existe.png")), "No existe")
     expect_error(leer_imagen(system.file("extdata", "astronaut_rgb.png", package = "restaurabayes"),
                              "grises"), "tipo = \"rgb\"")
     expect_error(como_imagen(matrix(0, 2, 2)), "4 x 4")
})

test_that("se rechazan argumentos inválidos", {
     y <- observada16("ising"); img <- recorte16("ising")
     ct <- control_corto()      # si una validación falla, la corrida es corta
     expect_error(contaminar(img, nivel = 0.5, semilla = 1), "1/2")
     expect_error(contaminar(img, nivel = 0, semilla = 1), "mayor que 0")
     expect_error(contaminar(img, nivel = 0.1), "semilla")
     expect_error(contaminar(y, nivel = 0.1, semilla = 1), "ya est")
     expect_error(hiper_ising(a_beta = 0), "a_beta")
     expect_error(hiper_gmrf(b_sigma = -1), "b_sigma")
     expect_error(hiper_gmrf(s2_mu = 0), "s2_mu")
     expect_error(hiper_rgb(nu_sigma = 2), "nu_sigma")
     expect_error(hiper_rgb(nu_omega = 1), "nu_omega")
     expect_error(hiper_rgb(S_sigma = matrix(1, 3, 3)), "definida positiva")
     expect_error(control_mcmc(n_iter = 100, n_burn = 100), "menor")
     expect_error(control_mcmc(n_cadenas = 0), "n_cadenas")
     expect_error(control_mcmc(K = 0), "K")
     expect_error(control_mcmc(K = 1.5), "K")
     expect_error(control_mcmc(n_thin = 0), "n_thin")
     expect_error(control_mcmc(rango_acept = c(0.5, 0.2)), "rango_acept")
     expect_error(control_mcmc(paso_ini = -1), "paso_ini")
     expect_error(restaurar(y, modelo = "rgb", control = ct), "no sirve")
     expect_error(restaurar(y, hiper = hiper_gmrf(), control = ct), "hiper_ising")
     expect_error(restaurar(as.array(y), control = ct), "leer_imagen")
     expect_error(restaurar(y, semilla = -1, control = ct), "semilla")
     expect_error(restaurar(y, control = control_mcmc(paso_ini = c(1, 1))), "un solo")
     ini <- valores_iniciales("ising"); ini$rho_ini[1] <- 0.7
     expect_error(restaurar(y, iniciales = ini, control = ct), "rho_ini")
     expect_error(restaurar(y, iniciales = ini[1:2, ], control = ct), "una fila por cadena")
     gris_rgb <- como_imagen(array(leer_extdata("gmrf")[1:16, 1:16], c(16, 16, 3)), "rgb")
     expect_error(restaurar(gris_rgb, control = ct), "grises")
})

test_that("cadenas adicionales: inicios fijos que evitan los valores verdaderos", {
     for (m in c("ising", "gmrf", "rgb")) {
          a <- valores_iniciales(m, 12)
          expect_identical(a[1:3, ], valores_iniciales(m, 3))
          expect_identical(a[1:5, ], valores_iniciales(m, 5))
          expect_false(anyDuplicated(a) > 0)
     }
     rho <- valores_iniciales("ising", 40)$rho_ini
     expect_true(all(rho >= 0.06 & rho <= 0.45) && !any(rho %in% c(0.05, 0.10, 0.20)))
     s2 <- valores_iniciales("gmrf", 40)$sigma2[-(1:3)]
     expect_true(all(abs(outer(s2, c(0.0025, 0.01, 0.04), "/") - 1) > 0.05))
})

test_that("adelgazamiento, número de cadenas y opciones de calibración", {
     y <- observada16("gmrf")
     a <- restaurar(y, control = control_corto(), progreso = FALSE)
     b <- restaurar(y, control = control_corto(n_thin = 4), progreso = FALSE)
     expect_identical(as.vector(b$cadenas[[2]][, "tau"]),
                      as.vector(a$cadenas[[2]][, "tau"])[seq(1, 200, by = 4)])
     expect_identical(b$x_hat, a$x_hat)
     expect_identical(stats::start(b$cadenas), 101)
     # la cadena c no depende del número de cadenas; semilla desplaza las semillas
     u <- restaurar(y, control = control_corto(n_cadenas = 1), progreso = FALSE)
     expect_identical(u$cadenas[[1]], a$cadenas[[1]])
     expect_null(u$diagnosticos$rhat)
     expect_output(print(u), "una sola cadena")
     d <- restaurar(y, control = control_corto(n_cadenas = 4), semilla = 10, progreso = FALSE)
     expect_identical(d$config$seeds_mcmc, 11:14)
     # rango explícito igual al de por defecto: mismo resultado; otro rango: cambia
     e <- restaurar(y, control = control_corto(rango_acept = c(0.25, 0.45), paso_ini = 0.5),
                    progreso = FALSE)
     expect_identical(comparables(e), comparables(a))
     f <- restaurar(y, control = control_corto(rango_acept = c(0.6, 0.8)), progreso = FALSE)
     expect_false(identical(f$paso_final, a$paso_final))
     # los hiperparámetros llegan al modelo
     h <- restaurar(y, hiper = hiper_gmrf(a_sigma = 50, b_sigma = 5), control = control_corto(),
                    progreso = FALSE)
     expect_false(identical(h$x_hat, a$x_hat))
})

test_that("print(), plot() y evaluar() funcionan en los tres modelos", {
     pdf(NULL); on.exit(dev.off())
     for (m in c("ising", "gmrf", "rgb")) {
          img <- recorte16(m); y <- observada16(m)
          fit <- restaurar(y, control = control_corto(), progreso = FALSE)
          expect_s3_class(fit, "restauracion")
          expect_s3_class(fit$cadenas, "mcmc.list")
          expect_output(print(y), "contaminada")
          expect_output(print(fit), "criterio de convergencia")
          expect_invisible(plot(img))
          expect_invisible(plot(fit))
          expect_invisible(plot(fit, original = img))
          expect_invisible(plot(fit, que = "trazas"))
          expect_true(all(is.finite(evaluar(fit, img))))
          expect_error(evaluar(fit, y), "contaminada")
          expect_error(evaluar(fit, leer_imagen(system.file("extdata", archivos[[m]],
                                                            package = "restaurabayes"),
                                                tipos[[m]])), "mismo tipo")
     }
})
