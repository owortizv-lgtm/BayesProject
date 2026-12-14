# Equivalencia con los scripts originales del proyecto, en 16 x 16 ----------
P <- function(nombre) getFromNamespace(nombre, "restaurabayes")

test_that("los valores por defecto son los de 30_ejecutar.R", {
     o <- cargar_original()
     expect_identical(hiper_ising()$valores, o$hiper_isi[c("a_b", "b_b", "a_r", "b_r")])
     expect_identical(hiper_gmrf()$valores, o$hiper_gmrf)
     expect_identical(hiper_rgb()$valores, o$hiper_rgb)
     cf <- P("config_proyecto")
     expect_identical(control_mcmc()$K, o$K_ising)
     expect_identical(cf$ising$paso, o$hiper_isi$delta_ini)
     expect_identical(cf$gmrf$paso, o$paso_gmrf)
     expect_identical(cf$rgb$paso, o$paso_rgb)
     expect_identical(c(cf$ising$n_iter, cf$ising$n_burn), c(o$n_iter_isi, o$burn_isi))
     expect_identical(c(cf$gmrf$n_iter, cf$gmrf$n_burn), c(o$n_iter_gmrf, o$burn_gmrf))
     expect_identical(c(cf$rgb$n_iter, cf$rgb$n_burn), c(o$escenarios_rgb$n_iter[1], o$burn_rgb))
     expect_identical(P("suavizado_gmrf"), o$suav_gmrf)
     expect_identical(P("suavizado_rgb"), o$suav_rgb)
     ini <- valores_iniciales("ising")
     expect_identical(ini$beta0, o$inicios_isi$beta0)
     expect_identical(ini$rho_ini, c(o$escenarios_ising$rho_ini_cad1[1], o$inicios_isi$rho_ini[2:3]))
     num <- c("sigma2", "tau", "lambda", "mu", "sd_x")
     expect_identical(valores_iniciales("gmrf")[num], o$inicios_gmrf[num])
     num <- c("sigma", "omega", "lambda", "mu", "sd_x")
     expect_identical(valores_iniciales("rgb")[num], o$inicios_rgb[num])
})

test_that("leer_imagen() y contaminar() coinciden con el original en 128 x 128", {
     o <- cargar_original()
     esc <- list(ising = o$escenarios_ising$seed_ruido, gmrf = o$escenarios_gmrf$seed_ruido,
                 rgb = o$escenarios_rgb$seed_ruido)
     for (m in names(tipos)) {
          arr  <- leer_extdata(m)
          orig <- switch(m, ising = ifelse(as.vector(arr) == 0, 1, -1), gmrf = as.vector(arr),
                         rgb = o$rgb_a_mat(arr))
          img <- leer_imagen(system.file("extdata", archivos[[m]], package = "restaurabayes"), tipos[[m]])
          expect_identical(img$datos, orig)
          f <- switch(m, ising = o$contaminar_ising, gmrf = o$contaminar_gmrf, rgb = o$contaminar_rgb)
          for (s in 1:3) {
               nivel <- c(0.05, 0.10, 0.20)[s]
               expect_identical(contaminar(img, nivel, esc[[m]][s])$datos, f(orig, nivel, esc[[m]][s]))
          }
     }
})

# Compara restaurar() con las 3 cadenas del original: parámetros iteración a iteración, medias
# posteriores por píxel, aceptación, pasos, diagnósticos y métricas.
comparar_modelo <- function(modelo, n_iter, burn, K = 20) {
     o   <- cargar_original()
     img <- recorte16(modelo)
     y   <- observada16(modelo)
     orig <- correr_original(o, modelo, y, n_iter, burn, K)
     fit  <- restaurar(y, control = control_mcmc(n_iter = n_iter, n_burn = burn, K = K),
                       progreso = FALSE)
     post <- (burn + 1):n_iter
     for (c in 1:3) {
          f <- orig[[c]]
          m <- switch(modelo, ising = cbind(beta = f$BETA, rho = f$RHO, S = f$S)[post, ],
                      gmrf = cbind(sigma2 = f$SIGMA2, mu = f$MU, tau = f$TAU, lambda = f$LAMBDA)[post, ],
                      rgb = o$param_rgb(f, filas = post))
          for (p in colnames(m)) expect_identical(as.vector(fit$cadenas[[c]][, p]), unname(m[, p]))
     }
     quitar <- function(l, n) l[setdiff(names(l), n)]
     if (modelo == "ising") {
          pi_c <- rowMeans(sapply(orig, `[[`, "pi"))
          expect_identical(fit$pi, pi_c)
          expect_identical(fit$x_hat, ifelse(pi_c > 0.5, 1, -1))
          expect_identical(fit$tasa_acept, sapply(orig, `[[`, "tasa_acept"))
          expect_identical(fit$paso_final, sapply(orig, `[[`, "delta_final"))
          expect_identical(fit$diagnosticos, o$diagnosticos_ising(orig))
          expect_identical(evaluar(fit, img), o$metricas_ising(fit$x_hat, img$datos, y$datos))
     } else {
          comb <- if (modelo == "gmrf") o$combinar_cadenas_gmrf(orig) else o$combinar_cadenas_rgb(orig)
          expect_identical(fit$x_hat, comb[[1]])
          expect_identical(fit$sd_post, comb$sd_post)
          expect_identical(fit$tasa_acept, t(sapply(orig, `[[`, "tasa_acept")))
          expect_identical(fit$paso_final, t(sapply(orig, `[[`, "paso_final")))
          pm <- o$definir_pix_monitor(y$M, y$N)
          if (modelo == "gmrf") {
               expect_identical(fit$pix_monitor, o$ic_pixeles_gmrf(orig, pm, y$datos))
               expect_identical(fit$diagnosticos, o$diagnosticos_gmrf(orig))
               expect_identical(evaluar(fit, img), o$metricas_gmrf(fit$x_hat, img$datos, y$datos))
          } else {
               expect_identical(fit$pix_monitor, o$ic_pixeles_rgb(orig, pm, y$datos))
               expect_identical(fit$diagnosticos, o$diagnosticos_rgb(orig))
               expect_identical(evaluar(fit, img), o$metricas_rgb(fit$x_hat, img$datos, y$datos))
          }
     }
}

test_that("Ising: restaurar() es idéntico al original", comparar_modelo("ising", 1000, 300))
test_that("GMRF grises: restaurar() es idéntico al original", comparar_modelo("gmrf", 2000, 500))
test_that("GMRF RGB: restaurar() es idéntico al original", comparar_modelo("rgb", 2000, 500))

test_that("log|I + lambda L|: simplicial (paquete) y supernodal (original) coinciden", {
     o <- cargar_original()
     for (n in c(16, 64)) {
          g <- o$construir_grafo(n, n)
          fo <- o$preparar_logdet_rgb(g$L); fp <- P("preparar_logdet_rgb")(g$L)
          for (lam in 10^(-2:5))
               expect_equal(P("logdet_M")(fp, lam), o$logdet_M(fo, lam), tolerance = 1e-10)
     }
})
