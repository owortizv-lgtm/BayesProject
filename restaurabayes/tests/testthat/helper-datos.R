# Recortes de 16 x 16 de las imágenes del paquete ----------
archivos <- c(ising = "horse_binaria.png", gmrf = "camera_grises.png", rgb = "astronaut_rgb.png")
tipos    <- c(ising = "binaria", gmrf = "grises", rgb = "rgb")
semillas <- c(ising = 2101, gmrf = 3101, rgb = 4101)

leer_extdata <- function(modelo)
     png::readPNG(system.file("extdata", archivos[[modelo]], package = "restaurabayes"))
recorte16 <- function(modelo) {
     x <- leer_extdata(modelo); f <- 49:64
     # el recorte binario está en la cabeza del caballo, donde hay blanco y negro
     x <- switch(modelo, ising = x[17:32, 113:128], gmrf = x[f, f], rgb = x[f, f, ])
     como_imagen(x, tipo = tipos[[modelo]])
}
observada16 <- function(modelo)
     contaminar(recorte16(modelo), nivel = 0.10, semilla = semillas[[modelo]])
control_corto <- function(...) control_mcmc(n_iter = 300, n_burn = 100, K = 20, ...)

# Lo que debe coincidir entre dos restauraciones (todo menos tiempos y opciones de ejecución)
comparables <- function(fit)
     unclass(fit)[setdiff(names(fit), c("tiempo", "tiempo_total", "config", "sesion"))]

# Scripts originales ----------
# No viajan en el paquete: se buscan en la variable de entorno RESTAURABAYES_ORIG o subiendo
# desde la carpeta de pruebas.
scripts_orig <- c("01_grafo.R", "03_ising.R", "04_gmrf_grises.R", "05_gmrf_rgb.R")
dir_original <- function() {
     d <- Sys.getenv("RESTAURABAYES_ORIG")
     if (!nzchar(d)) {
          d <- normalizePath(getwd())
          while (!all(file.exists(file.path(d, scripts_orig))) && dirname(d) != d) d <- dirname(d)
     }
     if (!all(file.exists(file.path(d, scripts_orig))))
          testthat::skip("No se encontraron los scripts originales (defina RESTAURABAYES_ORIG).")
     d
}
# Los scripts 01, 03, 04 y 05 solo definen funciones; se cargan en un entorno aislado.
cargar_original <- function() {
     d <- dir_original()
     e <- new.env(parent = globalenv())
     for (f in scripts_orig) source(file.path(d, f), local = e, encoding = "UTF-8")
     # De 30_ejecutar.R solo se evalúan las asignaciones de configuración: no corre nada.
     cfg <- c("K_ising", "n_iter_isi", "burn_isi", "hiper_isi", "inicios_isi", "hiper_gmrf",
              "inicios_gmrf", "suav_gmrf", "paso_gmrf", "n_iter_gmrf", "burn_gmrf",
              "escenarios_ising", "escenarios_gmrf", "escenarios_rgb", "hiper_rgb",
              "inicios_rgb", "suav_rgb", "paso_rgb", "burn_rgb", "seed_pix")
     for (ex in parse(file.path(d, "30_ejecutar.R"), encoding = "UTF-8"))
          if (is.call(ex) && identical(ex[[1]], as.name("<-")) && is.name(ex[[2]]) &&
              as.character(ex[[2]]) %in% cfg) eval(ex, e)
     e
}

# Corre las 3 cadenas con el código original, armando los argumentos como en 30_ejecutar.R.
correr_original <- function(o, modelo, y, n_iter, burn, K) {
     M <- y$M; N <- y$N; y <- y$datos
     g <- o$construir_grafo(M, N)
     pm <- o$definir_pix_monitor(M = M, N = N, n_extra = 7, seed = o$seed_pix)
     lapply(1:3, function(cad) switch(modelo,
          ising = {
               ini <- o$inicios_isi; ini$rho_ini[1] <- o$escenarios_ising$rho_ini_cad1[1]
               h <- o$hiper_isi
               o$mcmc_ising(y = y, g = g, n_iter = n_iter, burn = burn, a_b = h$a_b, b_b = h$b_b,
                            a_r = h$a_r, b_r = h$b_r, delta = h$delta_ini, K = K,
                            beta0 = ini$beta0[cad], rho_ini = ini$rho_ini[cad], seed = ini$seed[cad])
          },
          gmrf = {
               ini <- o$inicios_gmrf
               x <- if (cad == 3) o$media_condicional_gmrf(
                    y = y, g = g, sigma2 = var(y), mu = mean(y), tau = o$suav_gmrf$tau,
                    lambda = o$suav_gmrf$lambda)
               o$mcmc_gmrf(y = y, g = g, n_iter = n_iter, burn = burn, hiper = o$hiper_gmrf,
                           ini = list(sigma2 = ini$sigma2[cad], tau = ini$tau[cad],
                                      lambda = ini$lambda[cad], mu = ini$mu[cad], x = x,
                                      sd_x = ini$sd_x[cad]),
                           paso_ini = o$paso_gmrf, seed = ini$seed[cad], pix_monitor = pm$k)
          },
          rgb = {
               ini <- o$inicios_rgb
               X <- if (cad == 3) o$media_condicional_rgb(
                    Y = y, g = g, Sigma = cov(y), Omega = o$suav_rgb$omega * diag(3),
                    mu = colMeans(y), lambda = o$suav_rgb$lambda)
               o$mcmc_rgb(Y = y, g = g, n_iter = n_iter, burn = burn, hiper = o$hiper_rgb,
                          ini = list(Sigma = ini$sigma[cad] * diag(3), Omega = ini$omega[cad] * diag(3),
                                     mu = rep(ini$mu[cad], 3), lambda = ini$lambda[cad], X = X,
                                     sd_x = ini$sd_x[cad]),
                          paso_ini = o$paso_rgb, seed = ini$seed[cad], pix_monitor = pm$k)
          }))
}
