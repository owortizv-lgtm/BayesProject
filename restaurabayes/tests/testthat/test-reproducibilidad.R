modelos <- c("ising", "gmrf", "rgb")

test_that("contaminar() es reproducible y no altera el generador del usuario", {
     img <- recorte16("gmrf")
     previo <- RNGkind()
     on.exit(suppressWarnings(RNGkind(previo[1], previo[2], previo[3])))
     a <- contaminar(img, nivel = 0.10, semilla = 3101)
     set.seed(9, kind = "Wichmann-Hill", normal.kind = "Box-Muller")
     estado <- .Random.seed
     b <- contaminar(img, nivel = 0.10, semilla = 3101)
     expect_identical(a, b)
     expect_identical(.Random.seed, estado)
     expect_false(identical(a$datos, contaminar(img, 0.10, 3102)$datos))
})

test_that("restaurar() no depende del RNGkind del usuario ni cambia su estado", {
     previo <- RNGkind()
     on.exit(suppressWarnings(RNGkind(previo[1], previo[2], previo[3])))
     for (m in modelos) {
          y <- observada16(m)
          RNGkind("Mersenne-Twister", "Inversion", "Rejection")
          a <- restaurar(y, control = control_corto(), progreso = FALSE)
          set.seed(9, kind = "Wichmann-Hill", normal.kind = "Box-Muller")
          estado <- .Random.seed
          b <- restaurar(y, control = control_corto(), progreso = FALSE)
          expect_identical(comparables(a), comparables(b))
          expect_identical(.Random.seed, estado)
     }
})

test_that("la barra de avance no cambia los resultados", {
     # obliga a cli a dibujar la barra aunque la sesión no sea interactiva
     op <- options(cli.dynamic = TRUE, cli.progress_show_after = 0)
     on.exit(options(op))
     ct <- control_mcmc(n_iter = 1500, n_burn = 500, K = 20)
     for (m in modelos) {
          y <- observada16(m)
          sin <- restaurar(y, control = ct, progreso = FALSE)
          txt <- capture.output(con <- restaurar(y, control = ct, progreso = TRUE), type = "message")
          expect_identical(comparables(con), comparables(sin))
          # cli solo redibuja cada 200 ms: no siempre se ven todas las fases
          expect_match(paste(txt, collapse = " "), "Cadena [123]/3 \\| iter [0-9]+/1500 \\| (calen|muestreo)")
     }
})

test_that("en paralelo da lo mismo que en secuencial", {
     for (m in modelos) {
          y <- observada16(m)
          sec <- restaurar(y, control = control_corto(), progreso = FALSE)
          par <- restaurar(y, control = control_corto(paralelo = TRUE, n_nucleos = 2),
                           progreso = FALSE)
          expect_identical(comparables(par), comparables(sec))
     }
})

test_that("el camino PSOCK (Windows) da lo mismo que el secuencial", {
     # los nodos cargan el paquete instalado: con devtools::load_all() no hay qué cargar
     skip_if_not("restaurabayes" %in% rownames(utils::installed.packages()),
                 "restaurabayes no está instalado")
     interno <- getFromNamespace("restaurar_interno", "restaurabayes")
     for (m in modelos) {
          y <- observada16(m)
          sec <- restaurar(y, control = control_corto(), progreso = FALSE)
          capture.output(type = "message",
               par <- interno(y, modelo = NULL, hiper = NULL,
                              control = control_corto(paralelo = TRUE, n_nucleos = 2),
                              iniciales = NULL, semilla = 0, progreso = TRUE, psock = TRUE))
          expect_identical(comparables(par), comparables(sec))
     }
})

test_that("en PSOCK la barra la dibuja la sesión principal y admite más cadenas que nodos", {
     skip_if_not("restaurabayes" %in% rownames(utils::installed.packages()),
                 "restaurabayes no está instalado")
     op <- options(cli.dynamic = TRUE, cli.progress_show_after = 0, cli.width = 200)
     on.exit(options(op))
     interno <- getFromNamespace("restaurar_interno", "restaurabayes")
     y  <- observada16("gmrf")
     ct <- function(...) control_mcmc(n_iter = 1500, n_burn = 500, n_cadenas = 5, ...)
     sec <- restaurar(y, control = ct(), progreso = FALSE)
     txt <- capture.output(type = "message",
          par <- interno(y, modelo = NULL, hiper = NULL, control = ct(paralelo = TRUE, n_nucleos = 2),
                         iniciales = NULL, semilla = 0, progreso = TRUE, psock = TRUE))
     expect_identical(comparables(par), comparables(sec))
     txt <- paste(txt, collapse = " ")
     expect_match(txt, "C1 [1-9][0-9]* % \\| C2 [0-9]+ %")   # avance real, no solo 0 %
     expect_match(txt, "C5 100 %")
})

test_that("un error o la muerte de un nodo PSOCK no bloquea la sesión principal", {
     skip_if_not("restaurabayes" %in% rownames(utils::installed.packages()),
                 "restaurabayes no está instalado")
     repartir <- getFromNamespace("lapply_paralelo", "restaurabayes")
     f <- function(x) switch(x, a = stop("fallo propio"), b = quit(save = "no"), toupper(x))
     environment(f) <- globalenv()
     r <- repartir(list("a", "b", "c", "d"), f, mc.cores = 2, psock = TRUE)
     expect_s3_class(r[[1]], "try-error")
     expect_match(r[[1]], "fallo propio")
     expect_null(r[[2]])
     expect_identical(r[3:4], list("C", "D"))
})

test_that("coincide con la referencia guardada, con tolerancia entre sistemas", {
     # referencia.rds se generó una vez con data-raw/referencia.R
     ref <- readRDS(test_path("referencia.rds"))
     for (m in modelos) {
          fit <- restaurar(observada16(m), control = control_corto(), progreso = FALSE)
          media <- if (m == "ising") fit$pi else fit$x_hat
          expect_equal(media, ref[[m]]$media, tolerance = 1e-8)
          expect_equal(fit$tasa_acept, ref[[m]]$tasa_acept, tolerance = 1e-8)
     }
})

test_that("el nivel de ruido usado al contaminar no entra en la inferencia", {
     for (m in modelos) {
          y <- observada16(m); z <- y; z$nivel <- NULL; z$semilla <- NULL
          a <- comparables(restaurar(y, control = control_corto(), progreso = FALSE))
          b <- comparables(restaurar(z, control = control_corto(), progreso = FALSE))
          expect_identical(a[names(a) != "y"], b[names(b) != "y"])
     }
})
