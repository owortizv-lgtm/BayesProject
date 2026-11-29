# Prueba de equivalencia: paquete restauraBayes frente al código original ----------
# Uso: Rscript 90_equivalencia_paquete.R  (desde la raíz del proyecto; entre 10 y 70 min según la carga de la máquina, 6 núcleos)
# Compara bit a bit (identical) los muestreadores del paquete con la copia original de
# 01_grafo.R, 02_ising.R, 03_gmrf_grises.R, 04_gmrf_rgb.R y src/ (cargada con source +
# sourceCpp en un entorno aparte) y con las cadenas guardadas en output/. Las imágenes
# originales solo se usan para contaminar (semillas declaradas en 99_ejecutar.R).
# Resultado: output/equivalencia_paquete.rds (modelo, objeto, identical, dif_max).
# Ruta de la copia original: variable de entorno RB_ORIG. Por defecto es .refs/codigo_original/,
# el respaldo local del código anterior al paquete (no versionado; .refs/ está en .gitignore).

dir_orig <- Sys.getenv("RB_ORIG", ".refs/codigo_original")
stopifnot("No se encuentra la copia original (RB_ORIG)" = dir.exists(dir_orig))
n_nucleos <- 6

# Código original en un entorno aparte ----------
# sourceCpp deja las funciones C++ originales en el entorno global, que las funciones
# R originales (entorno 'orig', hijo del global) encuentran antes que las del paquete.
orig <- new.env()
owd  <- setwd(dir_orig)
for (f in c("01_grafo.R", "02_ising.R", "03_gmrf_grises.R", "04_gmrf_rgb.R"))
     sys.source(f, envir = orig)
setwd(owd)
suppressPackageStartupMessages(library(restauraBayes))
pkg <- asNamespace("restauraBayes")

# Comparación ----------
tabla <- list()
comparar <- function(modelo, objeto, a, b) {
     ident <- identical(a, b)
     dif <- if (ident) 0 else tryCatch(max(abs(as.numeric(unlist(a)) - as.numeric(unlist(b))),
                                          na.rm = TRUE), error = function(e) NA_real_,
                                       warning = function(w) NA_real_)
     tabla[[length(tabla) + 1]] <<- data.frame(modelo = modelo, objeto = objeto,
                                               identical = ident, dif_max = dif)
     cat(sprintf("%-6s %-55s %s\n", modelo, objeto, if (ident) "IDENTICO" else
          sprintf("DISTINTO (dif. max. = %g)", dif)))
}

# Imágenes y contaminación (interfaz frente a contaminar_*) ----------
horse  <- leer_imagen("imagenes/horse_binaria.png")
camera <- leer_imagen("imagenes/camera_grises.png")
astro  <- leer_imagen("imagenes/astronaut_rgb.png")
x0_bin <- ifelse(as.vector(png::readPNG("imagenes/horse_binaria.png")) == 0, 1, -1)
comparar("ising", "leer_imagen(horse) vs codificacion de 99_ejecutar.R", horse$datos, x0_bin)
comparar("gmrf", "leer_imagen(camera) vs as.vector(readPNG)", camera$datos,
         as.vector(png::readPNG("imagenes/camera_grises.png")))
comparar("rgb", "leer_imagen(astronaut) vs rgb_a_mat(readPNG)", astro$datos,
         orig$rgb_a_mat(png::readPNG("imagenes/astronaut_rgb.png")))
for (s in c(2051, 2101, 2201))
     comparar("ising", sprintf("contaminar() vs contaminar_ising (semilla %d)", s),
              contaminar(horse, nivel = c(`2051` = .05, `2101` = .10, `2201` = .20)[[as.character(s)]],
                         semilla = s)$datos,
              orig$contaminar_ising(x0 = x0_bin, rho0 = c(`2051` = .05, `2101` = .10, `2201` = .20)[[as.character(s)]],
                                    seed = s))
niv <- c(.05, .10, .20)
for (i in 1:3) {
     comparar("gmrf", sprintf("contaminar() vs contaminar_gmrf (semilla %d)", c(3051, 3101, 3201)[i]),
              contaminar(camera, nivel = niv[i], semilla = c(3051, 3101, 3201)[i])$datos,
              orig$contaminar_gmrf(x0 = camera$datos, sigma0 = niv[i], seed = c(3051, 3101, 3201)[i]))
     comparar("rgb", sprintf("contaminar() vs contaminar_rgb (semilla %d)", c(4051, 4101, 4201)[i]),
              contaminar(astro, nivel = niv[i], semilla = c(4051, 4101, 4201)[i])$datos,
              orig$contaminar_rgb(X0 = astro$datos, sigma0 = niv[i], seed = c(4051, 4101, 4201)[i]))
}
g  <- construir_grafo(128, 128)
pm <- definir_pix_monitor(M = 128, N = 128, n_extra = 7, seed = 4242)
comparar("todos", "construir_grafo(128, 128) vs original", g, orig$construir_grafo(128, 128))
comparar("gmrf", "definir_pix_monitor vs original", pm,
         orig$definir_pix_monitor(M = 128, N = 128, n_extra = 7, seed = 4242))

y_isi <- contaminar(horse, nivel = 0.10, semilla = 2101)$datos
y_gr  <- contaminar(camera, nivel = 0.10, semilla = 3101)$datos
Y_rgb <- contaminar(astro, nivel = 0.20, semilla = 4201)$datos

# Inicios del proyecto (99_ejecutar.R) ----------
ini_isi <- data.frame(seed = 1:3, beta0 = c(0.3, 0.8, 1.2), rho_ini = c(0.05, 0.25, 0.45))  # rho0 = 0.10
hiper_gmrf <- list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1, a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01)
ini_gmrf <- data.frame(seed = 1:3, sigma2 = c(0.002, 0.02, 0.2), tau = c(0.1, 1, 10),
                       lambda = c(10, 100, 1000), mu = c(0.2, 0.5, 0.8), sd_x = c(0, 0.1, 0))
hiper_rgb <- list(nu_e = 5, S_e = 0.005 * diag(3), m_mu = rep(0.5, 3), V_mu = diag(3),
                  nu_om = 4, S_om = diag(3), a_l = 1, b_l = 1e-4)
ini_rgb <- data.frame(seed = 1:3, sigma = c(0.002, 0.02, 0.2), omega = c(0.01, 0.1, 1),
                      lambda = c(100, 1e3, 1e4), mu = c(0.2, 0.5, 0.8), sd_x = c(0, 0.1, 0))

# Llamadas a los muestreadores (env = paquete u original) ----------
correr_isi <- function(env, cad, n_iter = 200, burn = 50, y = y_isi, ini = ini_isi)
     env$mcmc_ising(y = y, g = g, n_iter = n_iter, burn = burn, a_b = 2, b_b = 2, a_r = 1, b_r = 1,
                    delta = 0.05, K = 300, beta0 = ini$beta0[cad], rho_ini = ini$rho_ini[cad],
                    seed = ini$seed[cad])
correr_gr <- function(env, cad, n_iter = 300, burn = 100, y = y_gr, ini = ini_gmrf,
                      hiper = hiper_gmrf, suav = list(tau = 1e-3, lambda = 100), pix = pm$k) {
     x_ini <- if (cad == 3)
          env$media_condicional_gmrf(y = y, g = g, sigma2 = var(y), mu = mean(y),
                                     tau = suav$tau, lambda = suav$lambda)
     env$mcmc_gmrf(y = y, g = g, n_iter = n_iter, burn = burn, hiper = hiper,
                   ini = list(sigma2 = ini$sigma2[cad], tau = ini$tau[cad], lambda = ini$lambda[cad],
                              mu = ini$mu[cad], x = x_ini, sd_x = ini$sd_x[cad]),
                   paso_ini = c(tau = 0.5, lambda = 0.5), seed = ini$seed[cad], pix_monitor = pix)
}
correr_rgb <- function(env, cad, n_iter = 200, burn = 50, Y = Y_rgb, ini = ini_rgb,
                       hiper = hiper_rgb, suav = list(omega = 0.01, lambda = 1000), pix = pm$k,
                       ckpt = NULL, parar_en = NULL) {
     X_ini <- if (cad == 3)
          env$media_condicional_rgb(Y = Y, g = g, Sigma = cov(Y), Omega = suav$omega * diag(3),
                                    mu = colMeans(Y), lambda = suav$lambda)
     env$mcmc_rgb(Y = Y, g = g, n_iter = n_iter, burn = burn, hiper = hiper,
                  ini = list(Sigma = ini$sigma[cad] * diag(3), Omega = ini$omega[cad] * diag(3),
                             mu = rep(ini$mu[cad], 3), lambda = ini$lambda[cad], X = X_ini,
                             sd_x = ini$sd_x[cad]),
                  paso_ini = c(lambda = 0.5, escala = 0.5), seed = ini$seed[cad], pix_monitor = pix,
                  ckpt = ckpt, cada_ckpt = 10000, reanudar = TRUE, id_ckpt = sprintf("eq_cad%d", cad),
                  borrar_ckpt = TRUE, parar_en = parar_en)
}
# RGB con un checkpoint a mitad de la corrida: corte simulado en t = 100 y reanudación
dir_ck <- file.path(tempdir(), "ckpt_equivalencia"); dir.create(dir_ck, showWarnings = FALSE)
correr_rgb_ckpt <- function(cad) {
     ruta <- file.path(dir_ck, sprintf("rgb_cad%d.rds", cad))
     stopifnot(is.null(correr_rgb(pkg, cad, ckpt = ruta, parar_en = 100)), file.exists(ruta))
     r <- correr_rgb(pkg, cad, ckpt = ruta)
     stopifnot(identical(r$reanudada_en, 101), !file.exists(ruta))
     r
}

# Tareas en paralelo (paquete y original) ----------
tareas <- c(lapply(1:3, function(k) list(id = sprintf("isi_pkg_%d", k), f = function() correr_isi(pkg, k))),
            lapply(1:3, function(k) list(id = sprintf("isi_orig_%d", k), f = function() correr_isi(orig, k))),
            lapply(1:3, function(k) list(id = sprintf("gr_pkg_%d", k), f = function() correr_gr(pkg, k))),
            lapply(1:3, function(k) list(id = sprintf("gr_orig_%d", k), f = function() correr_gr(orig, k))),
            lapply(1:3, function(k) list(id = sprintf("rgb_pkg_%d", k), f = function() correr_rgb(pkg, k))),
            lapply(1:3, function(k) list(id = sprintf("rgb_orig_%d", k), f = function() correr_rgb(orig, k))),
            lapply(1:3, function(k) list(id = sprintf("rgb_ckpt_%d", k), f = function() correr_rgb_ckpt(k))))
t0  <- proc.time()[["elapsed"]]
out <- parallel::mclapply(tareas, function(ta) ta$f(), mc.cores = n_nucleos, mc.preschedule = FALSE)
names(out) <- vapply(tareas, `[[`, "", "id")
err <- vapply(out, inherits, logical(1), what = "try-error")
if (any(err)) stop("Fallaron tareas: ", paste(names(out)[err], collapse = ", "), "\n", out[err][[1]])
cat(sprintf("Muestreadores (paquete y original): %.0f s\n", proc.time()[["elapsed"]] - t0))

for (k in 1:3) {
     a <- out[[sprintf("isi_pkg_%d", k)]]; b <- out[[sprintf("isi_orig_%d", k)]]
     for (o in c("BETA", "RHO", "S", "pi", "tasa_acept"))
          comparar("ising", sprintf("mcmc_ising paquete vs original: %s (cadena %d)", o, k), a[[o]], b[[o]])
     a <- out[[sprintf("gr_pkg_%d", k)]]; b <- out[[sprintf("gr_orig_%d", k)]]
     for (o in c("SIGMA2", "MU", "TAU", "LAMBDA", "X_MON", "media_x", "var_x", "tasa_acept", "paso_final"))
          comparar("gmrf", sprintf("mcmc_gmrf paquete vs original: %s (cadena %d)", o, k), a[[o]], b[[o]])
     a <- out[[sprintf("rgb_pkg_%d", k)]]; b <- out[[sprintf("rgb_orig_%d", k)]]
     cc <- out[[sprintf("rgb_ckpt_%d", k)]]
     for (o in c("SIGMA", "OMEGA", "MU", "LAMBDA", "X_MON", "media_x", "var_x", "tasa_acept", "paso_final")) {
          comparar("rgb", sprintf("mcmc_rgb paquete vs original: %s (cadena %d)", o, k), a[[o]], b[[o]])
          comparar("rgb", sprintf("mcmc_rgb con checkpoint (t=100) vs original: %s (cad. %d)", o, k), cc[[o]], b[[o]])
     }
}

# Interfaz: restaurar() con progreso TRUE / FALSE frente al original ----------
# GMRF y RGB: inicios por defecto de restaurar() (los del proyecto). Ising: los inicios por
# defecto usan rho_ini = 0.06 en la cadena 1 (para no coincidir con ningún rho0), así que se
# pasan explícitos los del escenario rho0 = 0.10 (rho_ini = 0.05 en la cadena 1).
campos <- list(ising = c("BETA", "RHO", "S", "pi", "tasa_acept"),
               gmrf = c("SIGMA2", "MU", "TAU", "LAMBDA", "X_MON", "media_x", "var_x", "tasa_acept"),
               rgb = c("SIGMA", "OMEGA", "MU", "LAMBDA", "X_MON", "media_x", "var_x", "tasa_acept"))
cad_orig <- list(ising = out[sprintf("isi_orig_%d", 1:3)], gmrf = out[sprintf("gr_orig_%d", 1:3)],
                 rgb = out[sprintf("rgb_orig_%d", 1:3)])
y_obj <- list(ising = contaminar(horse, nivel = 0.10, semilla = 2101),
              gmrf = contaminar(camera, nivel = 0.10, semilla = 3101),
              rgb = contaminar(astro, nivel = 0.20, semilla = 4201))
it <- list(ising = c(200, 50), gmrf = c(300, 100), rgb = c(200, 50))
for (m in names(y_obj)) {
     cat(sprintf("\nrestaurar(%s, progreso = TRUE, paralelo = TRUE):\n", m))
     ini_m <- if (m == "ising") ini_isi[, c("beta0", "rho_ini")] else NULL
     f_si <- restaurar(y_obj[[m]], n_iter = it[[m]][1], burn = it[[m]][2], K = 300,
                       inicios = ini_m, progreso = TRUE, paralelo = TRUE)
     f_no <- restaurar(y_obj[[m]], n_iter = it[[m]][1], burn = it[[m]][2], K = 300,
                       inicios = ini_m, progreso = FALSE, paralelo = FALSE)
     for (k in 1:3) for (o in campos[[m]]) {
          comparar(m, sprintf("restaurar progreso=TRUE vs FALSE: %s (cadena %d)", o, k),
                   f_si$cadenas[[k]][[o]], f_no$cadenas[[k]][[o]])
          comparar(m, sprintf("restaurar(progreso=TRUE) vs original: %s (cadena %d)", o, k),
                   f_si$cadenas[[k]][[o]], cad_orig[[m]][[k]][[o]])
     }
     comparar(m, "restaurar: estimacion progreso=TRUE vs FALSE", f_si$estimacion, f_no$estimacion)
     rm(f_si, f_no); invisible(gc())
}

# Contra los resultados guardados en output/ (primeras 200 iteraciones) ----------
# Se reproduce cada cadena con la configuración guardada en el .rds (burn incluido: la
# calibración de los pasos depende de t <= burn), con n_iter = 200. Las cadenas guardadas
# incluyen el calentamiento, así que se comparan sus filas 1:200.
n_rep <- 200
cat("\nComparación con output/ ...\n")
r <- readRDS("output/ising_rho10.rds")
comparar("ising", "y de contaminar() vs output/ising_rho10.rds", y_isi, r$y)
comparar("ising", "hiper_por_defecto('ising') vs output/ising_rho10.rds", hiper_por_defecto("ising"), r$config$hiper)
ini_g <- r$config$inicios
comparar("ising", "inicios usados en restaurar() (rho0 = 0.10) vs output/ising_rho10.rds",
         ini_isi[, c("beta0", "rho_ini")], ini_g[, c("beta0", "rho_ini")])
# Los inicios por defecto solo difieren en rho_ini de la cadena 1 (0.06 en vez de 0.05)
d_isi <- inicios_por_defecto("ising"); d_isi$rho_ini[1] <- 0.05
comparar("ising", "inicios_por_defecto('ising') con rho_ini[1] = 0.05 vs output/ising_rho10.rds",
         d_isi, ini_g[, c("beta0", "rho_ini")])
guard <- lapply(r$cadenas, function(f) lapply(f[c("BETA", "RHO", "S")], `[`, seq_len(n_rep)))
rep_i <- parallel::mclapply(1:3, function(k) correr_isi(pkg, k, n_iter = n_rep, burn = r$config$burn,
                                                       ini = ini_g), mc.cores = 3)
for (k in 1:3) for (o in c("BETA", "RHO", "S"))
     comparar("ising", sprintf("paquete vs output/ising_rho10.rds: %s[1:%d] (cadena %d)", o, n_rep, k),
              rep_i[[k]][[o]], guard[[k]][[o]])
rm(r, guard, rep_i); invisible(gc())

r <- readRDS("output/gmrf_sig10.rds")
comparar("gmrf", "y de contaminar() vs output/gmrf_sig10.rds", y_gr, r$y)
comparar("gmrf", "hiper_por_defecto('gmrf') vs output/gmrf_sig10.rds", hiper_por_defecto("gmrf"), r$config$hiper)
d_ini <- inicios_por_defecto("gmrf")
comparar("gmrf", "inicios_por_defecto('gmrf') vs output/gmrf_sig10.rds",
         as.list(d_ini[, c("sigma2", "tau", "lambda", "mu", "sd_x")]),
         as.list(r$config$inicios[, c("sigma2", "tau", "lambda", "mu", "sd_x")]))
comparar("gmrf", "suavizado por defecto vs output/gmrf_sig10.rds", attr(d_ini, "suavizado"), r$config$suavizado_ini)
cfg <- r$config; pix_g <- r$cadenas[[1]]$config$pix_monitor
guard <- lapply(r$cadenas, function(f) list(SIGMA2 = f$SIGMA2[seq_len(n_rep)], MU = f$MU[seq_len(n_rep)],
                                            TAU = f$TAU[seq_len(n_rep)], LAMBDA = f$LAMBDA[seq_len(n_rep)],
                                            X_MON = f$X_MON[seq_len(n_rep), , drop = FALSE]))
rm(r); invisible(gc())
rep_g <- parallel::mclapply(1:3, function(k) correr_gr(pkg, k, n_iter = n_rep, burn = cfg$burn,
                                                      ini = cfg$inicios, hiper = cfg$hiper,
                                                      suav = cfg$suavizado_ini, pix = pix_g), mc.cores = 3)
for (k in 1:3) for (o in names(guard[[k]]))
     comparar("gmrf", sprintf("paquete vs output/gmrf_sig10.rds: %s[1:%d] (cadena %d)", o, n_rep, k),
              if (o == "X_MON") rep_g[[k]][[o]] else rep_g[[k]][[o]], guard[[k]][[o]])
rm(guard, rep_g); invisible(gc())

r <- readRDS("output/rgb_sig05.rds")
Y05 <- contaminar(astro, nivel = 0.05, semilla = 4051)$datos
comparar("rgb", "Y de contaminar() vs output/rgb_sig05.rds", Y05, r$Y)
comparar("rgb", "hiper_por_defecto('rgb') vs output/rgb_sig05.rds", hiper_por_defecto("rgb"), r$config$hiper)
d_ini <- inicios_por_defecto("rgb")
comparar("rgb", "inicios_por_defecto('rgb') vs output/rgb_sig05.rds",
         as.list(d_ini[, c("sigma", "omega", "lambda", "mu", "sd_x")]),
         as.list(r$config$inicios[, c("sigma", "omega", "lambda", "mu", "sd_x")]))
comparar("rgb", "suavizado por defecto vs output/rgb_sig05.rds", attr(d_ini, "suavizado"), r$config$suavizado_ini)
cfg <- r$config; pix_r <- r$cadenas[[1]]$config$pix_monitor
guard <- lapply(r$cadenas, function(f) list(SIGMA = f$SIGMA[seq_len(n_rep), ], OMEGA = f$OMEGA[seq_len(n_rep), ],
                                            MU = f$MU[seq_len(n_rep), ], LAMBDA = f$LAMBDA[seq_len(n_rep)],
                                            X_MON = f$X_MON[seq_len(n_rep), ]))
rm(r); invisible(gc())
rep_r <- parallel::mclapply(1:3, function(k) correr_rgb(pkg, k, n_iter = n_rep, burn = cfg$burn, Y = Y05,
                                                       ini = cfg$inicios, hiper = cfg$hiper,
                                                       suav = cfg$suavizado_ini, pix = pix_r), mc.cores = 3)
for (k in 1:3) for (o in names(guard[[k]]))
     comparar("rgb", sprintf("paquete vs output/rgb_sig05.rds: %s[1:%d] (cadena %d)", o, n_rep, k),
              rep_r[[k]][[o]], guard[[k]][[o]])
rm(guard, rep_r); invisible(gc())

# Resultado ----------
tabla <- do.call(rbind, tabla)
saveRDS(tabla, "output/equivalencia_paquete.rds")
cat(sprintf("\n%d comparaciones: %d identicas, %d distintas. Tiempo total: %.0f s\n",
            nrow(tabla), sum(tabla$identical), sum(!tabla$identical), proc.time()[["elapsed"]] - t0))
if (!all(tabla$identical)) print(tabla[!tabla$identical, ], row.names = FALSE)
