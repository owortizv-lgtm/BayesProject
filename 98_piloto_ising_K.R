# Piloto Ising: sensibilidad a K (barridos de la imagen auxiliar del exchange) ----------
# Solo escenario rho0 = 0.10 (semilla de ruido 2101), una cadena por K (seed 1,
# valores iniciales de la cadena 1). La imagen original solo se usa para contaminar.
# Criterio DECLARADO (antes de correr): se elige el K más pequeño tal que, frente
# al K siguiente mayor,
#   |dif. relativa en la media de beta|            < 2 %,
#   |dif. relativa en cada límite del IC 95 % de beta| < 3 %,
#   |dif. absoluta en la tasa de aceptación|       < 0.10.
# Si ninguno cumple, se usa el mayor K de la grilla. Con la grilla original 10/30/100
# ningún par cumplió (la regla de respaldo habría dado K = 100); la grilla se amplió
# con K = 300 y K = 1000 (sin usar x0) y K = 300 es el menor K que cumple el criterio
# frente al siguiente (300 vs 1000). Decisión final en 99_ejecutar.R.
# No se usa la proporción recuperada.
# Uso: Rscript 98_piloto_ising_K.R (desde la raíz). Salida: output/ising_sensK.rds
# Ampliación: Rscript 98_piloto_ising_K.R 300 corre solo los K adicionales dados
# (misma configuración), los compara con output/ising_sensK.rds (sin modificarlo)
# y con las ampliaciones previas (output/ising_sensK<K'>.rds), y guarda
# output/ising_sensK<K>.rds con la tabla combinada.

source("01_grafo.R")
source("02_ising.R")

# Configuración ----------
Ks         <- c(10, 30, 100)
Ks_extra   <- as.numeric(commandArgs(trailingOnly = TRUE))   # vacío = piloto original
rho0       <- 0.10
seed_ruido <- 2101
n_iter_pil <- 4000
burn_pil   <- 1000

horse <- png::readPNG("imagenes/horse_binaria.png")
g     <- construir_grafo(nrow(horse), ncol(horse))
y     <- contaminar_ising(x0 = ifelse(as.vector(horse) == 0, 1, -1),
                          rho0 = rho0, seed = seed_ruido)
rm(horse)   # la verdad no se usa más en el piloto

# Función: tabla resumen de una lista de ajustes ----------
resumir_K <- function(fits, Ks) {
     post <- (burn_pil + 1):n_iter_pil
     do.call(rbind, lapply(seq_along(Ks), function(k) {
          f <- fits[[k]]
          data.frame(K = Ks[k],
                     media_beta = mean(f$BETA[post]),
                     beta_q2.5  = unname(quantile(f$BETA[post], 0.025)),
                     beta_q97.5 = unname(quantile(f$BETA[post], 0.975)),
                     media_rho  = mean(f$RHO[post]),
                     acept      = f$tasa_acept,
                     ess_beta   = metricas_mcmc(f$BETA[post])[["neff"]],
                     ess_rho    = metricas_mcmc(f$RHO[post])[["neff"]],
                     delta      = f$delta_final,
                     tiempo_s   = f$tiempo)
     }))
}

# Función: criterio declarado (fila a frente a fila b, b = K siguiente mayor) ----------
criterio_K <- function(a, b) {
     abs(a$media_beta - b$media_beta) / b$media_beta < 0.02 &&
          abs(a$beta_q2.5 - b$beta_q2.5) / b$beta_q2.5 < 0.03 &&
          abs(a$beta_q97.5 - b$beta_q97.5) / b$beta_q97.5 < 0.03 &&
          abs(a$acept - b$acept) < 0.10
}

# Ampliación con K adicionales (no toca ising_sensK.rds) ----------
if (length(Ks_extra) > 0) {
     base <- readRDS("output/ising_sensK.rds")
     stopifnot(base$config$seed_ruido == seed_ruido, base$config$n_iter == n_iter_pil,
               base$config$burn == burn_pil)
     for (K in Ks_extra) {
          fit <- mcmc_ising(y = y, g = g, n_iter = n_iter_pil, burn = burn_pil, K = K,
                            beta0 = 0.3, rho_ini = 0.05, seed = 1)
          t_K   <- resumir_K(list(fit), K)
          # filas de ampliaciones previas (otros K ya corridos con la misma configuración)
          previos <- list.files("output", pattern = "^ising_sensK[0-9]+\\.rds$", full.names = TRUE)
          previos <- previos[previos != paste0("output/ising_sensK", K, ".rds")]
          t_prev  <- do.call(rbind, lapply(previos, function(f) {
               r <- readRDS(f); r$tabla[r$tabla$K == r$K, ]
          }))
          tabla <- rbind(base$tabla, t_prev, t_K)
          tabla <- tabla[order(tabla$K), ]
          n     <- nrow(tabla)
          cumple <- sapply(seq_len(n - 1), function(k) criterio_K(tabla[k, ], tabla[k + 1, ]))
          print(format(tabla, digits = 4), row.names = FALSE)
          cat("Cumple criterio frente al K siguiente:", paste(tabla$K[-n], cumple), "\n")
          saveRDS(list(K = K,
                       cadena = list(BETA = fit$BETA, RHO = fit$RHO, S = fit$S,
                                     tasa_acept = fit$tasa_acept,
                                     delta_final = fit$delta_final, tiempo = fit$tiempo),
                       tabla = tabla, cumple = cumple,
                       # configuración real de esta corrida (argumentos de mcmc_ising)
                       config = c(list(rho0 = rho0, seed_ruido = seed_ruido), fit$config)),
                  paste0("output/ising_sensK", K, ".rds"))
     }
     quit(save = "no")
}

# Corridas (una por K, en paralelo; cada una fija set.seed internamente) ----------
fits <- parallel::mclapply(Ks, function(K)
     mcmc_ising(y = y, g = g, n_iter = n_iter_pil, burn = burn_pil, K = K,
                beta0 = 0.3, rho_ini = 0.05, seed = 1),
     mc.cores = length(Ks))
names(fits) <- paste0("K", Ks)

# Tabla y aplicación del criterio ----------
tabla  <- resumir_K(fits, Ks)
cumple <- sapply(seq_len(length(Ks) - 1), function(k) criterio_K(tabla[k, ], tabla[k + 1, ]))
K_elegido <- if (any(cumple)) Ks[which(cumple)[1]] else max(Ks)

print(format(tabla, digits = 4), row.names = FALSE)
cat("Cumple criterio frente al K siguiente:", paste(Ks[-length(Ks)], cumple), "\n")
cat("K elegido:", K_elegido, "\n")

dir.create("output", showWarnings = FALSE)
saveRDS(list(Ks = Ks, cadenas = lapply(fits, function(f)
                  list(BETA = f$BETA, RHO = f$RHO, S = f$S, tasa_acept = f$tasa_acept,
                       delta_final = f$delta_final, tiempo = f$tiempo)),
             tabla = tabla, cumple = cumple, K_elegido = K_elegido,
             config = list(rho0 = rho0, seed_ruido = seed_ruido, n_iter = n_iter_pil,
                           burn = burn_pil, seed_mcmc = 1, beta0 = 0.3, rho_ini = 0.05,
                           a_b = 2, b_b = 2, a_r = 1, b_r = 1, delta_ini = 0.05)),
        "output/ising_sensK.rds")
