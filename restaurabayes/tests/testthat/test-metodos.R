# Contenido de print() y plot(), y resúmenes por píxel ----------
ajuste <- function(m, ...) restaurar(observada16(m), control = control_corto(...), progreso = FALSE)

# Fija los diagnósticos de todos los parámetros para probar el veredicto de print().
con_diag <- function(fit, ess = 1000, sup = 1.01, puntual = 1.00) {
     fit$diagnosticos$ess_total[] <- ess
     fit$diagnosticos$rhat[, 1] <- puntual
     fit$diagnosticos$rhat[, 2] <- sup
     fit
}
salida  <- function(fit) paste(capture.output(print(fit)), collapse = "\n")
cumple  <- function(fit) expect_match(salida(fit), "\nCumple el criterio", fixed = TRUE)
no_cumple <- function(fit, pars) {
     txt <- salida(fit)
     expect_false(grepl("\nCumple", txt, fixed = TRUE))
     expect_match(txt, paste0("NO cumple .* en: ", paste(pars, collapse = ", "), "\\."))
}

test_that("de_pi es la desviación estándar del indicador de negro", {
     fit <- ajuste("ising")
     expect_true(any(fit$pi > 0 & fit$pi < 1))
     expect_equal(fit$de_pi, sqrt(fit$pi * (1 - fit$pi)), tolerance = 1e-15)
     expect_identical(fit$x_hat, ifelse(fit$pi > 0.5, 1, -1))
     expect_identical(fit$restaurada$datos, fit$x_hat)
})

test_that("print(): criterio de convergencia y sus casos frontera", {
     pars <- list(ising = c("beta", "rho", "S"), gmrf = c("sigma2", "mu", "tau", "lambda"),
                  rgb = getFromNamespace("crit_rgb", "restaurabayes"))
     for (m in names(pars)) {
          fit <- ajuste(m)
          cumple(con_diag(fit))
          cumple(con_diag(fit, ess = 400))
          no_cumple(con_diag(fit, ess = 399), pars[[m]])
          cumple(con_diag(fit, sup = 1.0499))
          no_cumple(con_diag(fit, sup = 1.05), pars[[m]])
          # decide la cota superior del R-hat, no el valor puntual
          no_cumple(con_diag(fit, sup = 1.20, puntual = 1.00), pars[[m]])
          # falla un solo parámetro: se nombra solo ese
          uno <- con_diag(fit); uno$diagnosticos$ess_total[pars[[m]][2]] <- 399
          no_cumple(uno, pars[[m]][2])
          expect_match(salida(uno), "cota superior del R-hat < 1.05", fixed = TRUE)
     }
     # en RGB, lambda y Omega por separado no entran en el criterio
     fit <- con_diag(fit)
     fit$diagnosticos$ess_total[c("lambda", "w11")] <- 5
     cumple(fit)
})

test_that("print(): nota sobre K solo en Ising con K < 300", {
     fit <- con_diag(ajuste("ising"))
     expect_match(salida(fit), "Nota: K = 20")
     fit$config$control$K <- 299; expect_match(salida(fit), "Nota: K = 299")
     fit$config$control$K <- 300; expect_false(grepl("Nota", salida(fit)))
     expect_false(grepl("Nota", salida(con_diag(ajuste("gmrf")))))
})

# Paneles que dibuja plot(): matriz o arreglo y título de cada uno.
paneles <- function(expr) {
     p <- list()
     testthat::local_mocked_bindings(
          dibujar = function(arr, main) {
               p[[length(p) + 1]] <<- list(arr = arr, main = main); graphics::plot.new()
          }, .package = "restaurabayes")
     pdf(NULL); on.exit(dev.off())
     force(expr)
     p
}

test_that("plot(): paneles correctos y mapa de pi sin invertir", {
     fit <- ajuste("ising")
     p <- paneles(plot(fit, original = recorte16("ising")))
     expect_length(p, 4)
     expect_identical(p[[1]]$arr, as.array(recorte16("ising")))
     expect_identical(p[[2]]$arr, as.array(observada16("ising")))
     expect_identical(p[[3]]$arr, matrix((1 - fit$x_hat) / 2, 16, 16))
     # pi = 1 (negro seguro) se dibuja con 0 = negro
     expect_equal(p[[4]]$arr, matrix(1 - fit$pi, 16, 16))
     expect_gt(cor(as.vector(p[[4]]$arr), as.vector(p[[3]]$arr)), 0.5)
     expect_length(paneles(plot(fit)), 3)
})

test_that("plot(): mapa de la DE, más oscuro donde es mayor; en RGB, promedio de los canales", {
     for (m in c("gmrf", "rgb")) {
          fit <- ajuste(m)
          p  <- paneles(plot(fit))[[3]]
          de <- if (m == "rgb") rowMeans(fit$sd_post) else fit$sd_post
          expect_equal(as.vector(p$arr), 1 - (de - min(de)) / (max(de) - min(de)))
          expect_match(p$main, sprintf("blanco %.3f, negro %.3f", min(de), max(de)), fixed = TRUE)
          expect_identical(grepl("promedio de R, G y B", p$main), m == "rgb")
     }
})

test_that("se avisa de intensidades en otra escala", {
     x <- matrix(seq(0, 255, length.out = 64), 8, 8)
     expect_warning(como_imagen(x, "grises"), "255")
     expect_warning(como_imagen(array(x, c(8, 8, 3)), "rgb"), "255")
     expect_no_warning(como_imagen(x / 255, "grises"))
     expect_no_warning(como_imagen(x / 255 * 1.4 - 0.2, "grises"))    # con ruido: no avisa
     img <- como_imagen(x / 255 * 1.4, "grises")                      # como original: sí
     expect_warning(contaminar(img, 0.1, 10), "fuera de [0, 1]", fixed = TRUE)
})
