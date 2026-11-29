# Píxeles con mayor incertidumbre posterior (Discusión de caso.Rmd) ----------
# Uso: Rscript 93_incertidumbre.R (desde la raíz). No corre MCMC: solo lee
# output/ising_rho*.rds, output/gmrf_sig*.rds y, si ya existen los tres,
# output/rgb_sig*.rds.
# Incertidumbre por píxel:
#   Ising: de_pi = sqrt(pi (1 - pi)) (DE posterior de la indicadora X_i = +1).
#   GMRF grises: DE posterior de X_i. RGB: promedio de las DE de los 3 canales.
# Bordes:
#   (a) SIN verdad: a partir de x_hat (estimador puntual).
#   (b) CON la imagen original x0: SOLO para evaluar/describir (permitido, como
#       las métricas de error); no se usa para elegir nada del MCMC.
# Salidas: output/incertidumbre.rds (incluye $calibracion), figuras/calibracion_ic.png,
#          figuras/calibracion_ic_borde.png, figuras/incertidumbre_ising.png,
#          figuras/incertidumbre_gmrf.png (y figuras/incertidumbre_rgb.png si hay RGB).

source("01_grafo.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# Imágenes originales (solo evaluación) ----------
horse  <- png::readPNG("imagenes/horse_binaria.png")
camera <- png::readPNG("imagenes/camera_grises.png")
astro  <- png::readPNG("imagenes/astronaut_rgb.png")
M <- nrow(horse); N <- ncol(horse); P <- M * N
g <- construir_grafo(M = M, N = N)
e <- g$aristas
x0_bin  <- ifelse(as.vector(horse) == 0, 1, -1)   # 0 (negro) -> +1, 1 (blanco) -> -1
x0_gris <- as.vector(camera)
X0_rgb  <- rgb_a_mat(astro)

prop_top    <- 0.05    # fracción de píxeles más inciertos
q_grad      <- 0.90    # borde (a) continuo: gradiente de x_hat sobre su cuantil 0.9
umbral_x0   <- 0.10    # borde (b) continuo: max |x0_i - x0_j| > 0.1

# Utilidades ----------
# máximo, por píxel, de un valor definido sobre las aristas incidentes
max_vecinos <- function(val_arista) {
     m <- numeric(P)
     idx <- c(e[, 1], e[, 2]); v <- c(val_arista, val_arista)
     o <- order(idx, -v); pri <- !duplicated(idx[o])
     m[idx[o][pri]] <- v[o][pri]
     m
}
# gradiente máximo sobre vecinos; z vector (P) o matriz (P x canales: máximo entre canales)
grad_max <- function(z) {
     z <- as.matrix(z)
     d <- apply(z, 2, function(zk) abs(zk[e[, 1]] - zk[e[, 2]]))
     max_vecinos(if (is.matrix(d)) apply(d, 1, max) else d)
}
# índices del top (prop_top) de u (desempates por orden de índice)
top_incierto <- function(u) {
     sel <- logical(length(u))
     sel[order(u, decreasing = TRUE)[seq_len(ceiling(prop_top * length(u)))]] <- TRUE
     sel
}
# resumen de u frente a una máscara de borde
resumen_borde <- function(u, borde, top) {
     c(prop_borde = mean(borde), u_borde = mean(u[borde]), u_no_borde = mean(u[!borde]),
       razon = mean(u[borde]) / mean(u[!borde]), top_en_borde = mean(borde[top]))
}

# Análisis por escenario ----------
# tipo = "binaria" (u = de_pi; x_hat en {-1, +1}) o "continua" (grises o RGB).
# Para RGB: x_hat, sd y x0 son matrices P x 3; u = promedio de las DE de los canales,
# gradientes = máximo entre canales y error = promedio de |x_hat - x0| entre canales.
analizar_incertidumbre <- function(u, x_hat, x0, tipo, sd = NULL) {
     top <- top_incierto(u)
     if (tipo == "binaria") {
          borde_a <- max_vecinos(as.numeric(x_hat[e[, 1]] != x_hat[e[, 2]])) > 0
          borde_b <- max_vecinos(as.numeric(x0[e[, 1]] != x0[e[, 2]])) > 0   # verdad: evaluación
          err     <- as.numeric(x_hat != x0)
          extra <- c(error_top = mean(err[top]), error_resto = mean(err[!top]),
                     error_global = mean(err), spearman_u_error = cor(u, err, method = "spearman"))
     } else {
          ga      <- grad_max(x_hat)
          borde_a <- ga > quantile(ga, q_grad)
          borde_b <- grad_max(x0) > umbral_x0                                  # verdad: evaluación
          x_hat <- as.matrix(x_hat); x0 <- as.matrix(x0); sd <- as.matrix(sd)
          err   <- rowMeans(abs(x_hat - x0))
          cubre <- rowMeans(abs(x_hat - x0) <= 1.96 * sd)   # IC normal aprox., promedio de canales
          extra <- c(spearman_u_error = cor(u, err, method = "spearman"),
                     error_top = mean(err[top]), error_resto = mean(err[!top]),
                     cobertura = mean(cubre),
                     cobertura_borde_a = mean(cubre[borde_a]), cobertura_no_borde_a = mean(cubre[!borde_a]),
                     cobertura_borde_b = mean(cubre[borde_b]), cobertura_no_borde_b = mean(cubre[!borde_b]))
     }
     list(tabla = c(u_media = mean(u), a = resumen_borde(u, borde_a, top),
                    b = resumen_borde(u, borde_b, top), extra),
          mapas = list(u = u, top = top, borde_a = borde_a, borde_b = borde_b))
}

# Figuras ----------
# fila 1: mapa de u (viridis, escala común); filas 2-3: top 5 % frente al borde (a) / (b)
# colores: top y borde = rojo, solo top = negro, solo borde = gris claro, resto = blanco
mascara <- function(top, borde) {
     col <- ifelse(top & borde, "red", ifelse(top, "black", ifelse(borde, "gray80", "white")))
     as.raster(matrix(col, M, N))
}
# relativa = TRUE: mapa de u / media(u) con escala común recortada a los cuantiles
# 0.01-0.95 (en el GMRF la DE es casi constante y la escala absoluta no muestra nada;
# el marco de la grilla, con DE mayor, queda saturado)
fig_incertidumbre <- function(res, archivo, etq_u, etq_nivel, relativa = FALSE) {
     if (relativa) for (k in seq_along(res)) res[[k]]$mapas$u <- res[[k]]$mapas$u / mean(res[[k]]$mapas$u)
     todos <- unlist(lapply(res, function(r) r$mapas$u))
     zl   <- if (relativa) quantile(todos, c(0.01, 0.95), names = FALSE) else c(0, max(todos))
     cols <- hcl.colors(100, "viridis")
     png(archivo, width = 1000, height = 1000)
     layout(matrix(c(1:3, 10, 4:6, 11, 7:9, 12), 3, 4, byrow = TRUE), widths = c(1, 1, 1, 0.22))
     par(mar = c(0.5, 0.5, 3, 0.5))
     for (r in res) {
          k <- 1 + floor(99 * (pmin(pmax(r$mapas$u, zl[1]), zl[2]) - zl[1]) / diff(zl))
          plot(as.raster(matrix(cols[k], M, N)), interpolate = FALSE)
          title(main = bquote(.(etq_u) ~ "(" * .(etq_nivel) == .(sprintf("%.2f", r$nivel)) * ")"),
                cex.main = 1.3)
     }
     for (b in c("a", "b")) for (r in res) {
          plot(mascara(r$mapas$top, r$mapas[[paste0("borde_", b)]]), interpolate = FALSE)
          titulo <- if (b == "a") quote("Top 5 % vs borde (a) de" ~ hat(x)) else quote("Top 5 % vs borde (b) de" ~ x[0])
          title(main = bquote(.(titulo) ~ "(" * .(etq_nivel) == .(sprintf("%.2f", r$nivel)) * ")"),
                cex.main = 1.3)
     }
     par(mar = c(3, 1, 3, 4))
     image(1, seq(zl[1], zl[2], length.out = 100), matrix(seq(zl[1], zl[2], length.out = 100), 1),
           col = cols, axes = FALSE, xlab = "", ylab = "")
     axis(4, las = 1); box()
     par(mar = c(0, 0, 0, 0)); plot.new()
     legend("center", fill = c("red", "black", "gray80"), cex = 1.1, bty = "n",
            legend = c("Top y borde", "Solo top", "Solo borde"))
     plot.new()
     invisible(dev.off())
}

# Ising ----------
niv_ising <- c("rho05", "rho10", "rho20")
res_ising <- lapply(niv_ising, function(n) {
     r <- readRDS(sprintf("output/ising_%s.rds", n))
     stopifnot(isTRUE(all.equal(r$de_pi, sqrt(r$pi * (1 - r$pi)))))
     a <- analizar_incertidumbre(u = r$de_pi, x_hat = r$x_hat, x0 = x0_bin, tipo = "binaria")
     a$nivel <- r$config$rho0
     a
})
names(res_ising) <- niv_ising
fig_incertidumbre(res_ising, "figuras/incertidumbre_ising.png",
                  etq_u = quote(sqrt(pi[i] * (1 - pi[i]))), etq_nivel = quote(rho[0]))

# GMRF grises ----------
niv_gmrf <- c("sig05", "sig10", "sig20")
res_gmrf <- lapply(niv_gmrf, function(n) {
     r <- readRDS(sprintf("output/gmrf_%s.rds", n))
     a <- analizar_incertidumbre(u = r$sd_post, x_hat = r$x_hat, x0 = x0_gris,
                                 tipo = "continua", sd = r$sd_post)
     a$nivel <- r$config$sigma0
     a
})
names(res_gmrf) <- niv_gmrf
fig_incertidumbre(res_gmrf, "figuras/incertidumbre_gmrf.png",
                  etq_u = quote("DE posterior relativa" ~ s[i] / bar(s)), etq_nivel = quote(sigma[0]),
                  relativa = TRUE)

# GMRF RGB (solo si ya existen los tres resultados finales) ----------
arch_rgb <- sprintf("output/rgb_%s.rds", niv_gmrf)
res_rgb  <- NULL
if (all(file.exists(arch_rgb))) {
     res_rgb <- lapply(arch_rgb, function(f) {
          r <- readRDS(f)
          a <- analizar_incertidumbre(u = rowMeans(r$sd_post), x_hat = r$X_hat, x0 = X0_rgb,
                                      tipo = "continua", sd = r$sd_post)
          a$nivel <- r$config$sigma0
          a
     })
     names(res_rgb) <- niv_gmrf
     fig_incertidumbre(res_rgb, "figuras/incertidumbre_rgb.png",
                       etq_u = quote("DE posterior relativa (media RGB)" ~ s[i] / bar(s)),
                       etq_nivel = quote(sigma[0]), relativa = TRUE)
}

# Calibración de los IC y fiabilidad de pi_i (SOLO diagnóstico) ----------
# No se usa para recalibrar ni para elegir nada del MCMC: x0 interviene solo para evaluar.
# GMRF (grises y RGB): IC por píxel con APROXIMACIÓN NORMAL a la marginal posterior,
# media_x +- z_{(1+nivel)/2} * DE_x (media y DE posteriores acumuladas en línea); cobertura
# observada = proporción de píxeles (y canales) con x0 dentro del IC, para niveles 0.05-0.95.
# Además por borde / no borde con las mismas máscaras (a) (de x_hat) y (b) (de x0) de arriba.
# Ising: diagrama de fiabilidad; bins de ancho 0.1 en pi_i = Pr(X_i = +1 | y) y proporción
# observada de x0 = +1 (negro) en cada bin.
niveles_ic <- seq(0.05, 0.95, by = 0.05)
cobertura_ic <- function(x_hat, sd, x0, sel = rep(TRUE, length(x_hat))) {
     d <- abs(x_hat - x0)[sel] / sd[sel]
     sapply(niveles_ic, function(a) mean(d <= qnorm((1 + a) / 2)))
}
calib_gmrf <- function(x_hat, sd, x0, mapas) {
     grupos <- list(todos = rep(TRUE, length(mapas$u)),
                    borde_a = mapas$borde_a, no_borde_a = !mapas$borde_a,
                    borde_b = mapas$borde_b, no_borde_b = !mapas$borde_b)
     x_hat <- as.matrix(x_hat); sd <- as.matrix(sd); x0 <- as.matrix(x0)
     can <- if (ncol(x_hat) == 3) c(R = 1, G = 2, B = 3) else c(gris = 1)
     filas <- list()
     for (gr in names(grupos)) {
          sel <- grupos[[gr]]
          for (k in names(can))
               filas[[length(filas) + 1]] <- data.frame(grupo = gr, canal = k, nominal = niveles_ic,
                    observada = cobertura_ic(x_hat[, can[k]], sd[, can[k]], x0[, can[k]], sel))
          if (length(can) == 3)   # global: todos los pares píxel-canal
               filas[[length(filas) + 1]] <- data.frame(grupo = gr, canal = "global", nominal = niveles_ic,
                    observada = cobertura_ic(as.vector(x_hat), as.vector(sd), as.vector(x0),
                                             rep(sel, 3)))
     }
     do.call(rbind, filas)
}
fiabilidad_pi <- function(pi, x0, mapas, cortes = seq(0, 1, by = 0.1)) {
     grupos <- list(todos = rep(TRUE, length(pi)),
                    borde_a = mapas$borde_a, no_borde_a = !mapas$borde_a,
                    borde_b = mapas$borde_b, no_borde_b = !mapas$borde_b)
     do.call(rbind, lapply(names(grupos), function(gr) {
          sel <- grupos[[gr]]
          bin <- cut(pi[sel], cortes, include.lowest = TRUE)
          data.frame(grupo = gr, bin = levels(bin),
                     n = as.vector(table(bin)),
                     pi_media = as.vector(tapply(pi[sel], bin, mean)),
                     prop_negro = as.vector(tapply(x0[sel] == 1, bin, mean)), row.names = NULL)
     }))
}
cal_ising <- lapply(niv_ising, function(n) {
     r <- readRDS(sprintf("output/ising_%s.rds", n))
     fiabilidad_pi(pi = r$pi, x0 = x0_bin, mapas = res_ising[[n]]$mapas)
})
names(cal_ising) <- niv_ising
# ECE ponderado = sum_b (n_b / N) |pi_media_b - prop_negro_b| (bins de 0.1, todos los píxeles).
# Solo diagnóstico: X0 se usa únicamente para evaluar, no elige nada.
ece_ising <- sapply(cal_ising, function(d) {
     d <- d[d$grupo == "todos" & d$n > 0, ]
     sum(d$n / sum(d$n) * abs(d$pi_media - d$prop_negro))
})
cal_gmrf <- lapply(niv_gmrf, function(n) {
     r <- readRDS(sprintf("output/gmrf_%s.rds", n))
     calib_gmrf(x_hat = r$x_hat, sd = r$sd_post, x0 = x0_gris, mapas = res_gmrf[[n]]$mapas)
})
names(cal_gmrf) <- niv_gmrf
cal_rgb <- NULL
if (!is.null(res_rgb)) {
     cal_rgb <- lapply(niv_gmrf, function(n) {
          r <- readRDS(sprintf("output/rgb_%s.rds", n))
          cb <- calib_gmrf(x_hat = r$X_hat, sd = r$sd_post, x0 = X0_rgb, mapas = res_rgb[[n]]$mapas)
          attr(cb, "n_iter") <- r$config$n_iter
          cb
     })
     names(cal_rgb) <- niv_gmrf
}

# Figuras de calibración ----------
# calibracion_ic.png: un panel por modelo (Ising: fiabilidad; grises; RGB global), una curva
# por escenario. calibracion_ic_borde.png: lo mismo separando borde (a) y no borde (a).
col_esc <- c("black", "dodgerblue3", "firebrick3")
panel_cal <- function(lista, tipo, grupos, ltys, titulo, canal = NULL, etq_nivel) {
     plot(NA, xlim = c(0, 1), ylim = c(0, 1), asp = 1,
          xlab = if (tipo == "ising") quote("Media de" ~ pi[i] ~ "en el bin") else "Nivel nominal",
          ylab = if (tipo == "ising") "Proporción observada de negro (x0 = +1)" else "Cobertura observada",
          main = titulo)
     abline(0, 1, lty = 2, col = "gray50")
     for (k in seq_along(lista)) for (j in seq_along(grupos)) {
          d <- lista[[k]]; d <- d[d$grupo == grupos[j], ]
          if (tipo == "ising") {
               d <- d[d$n > 0, ]
               lines(d$pi_media, d$prop_negro, col = col_esc[k], lty = ltys[j], type = "b", pch = 19,
                     cex = 0.4 + 0.25 * log10(d$n))
          } else {
               d <- d[d$canal == canal, ]
               lines(d$nominal, d$observada, col = col_esc[k], lty = ltys[j], type = "b", pch = 19, cex = 0.6)
          }
     }
     leg <- sprintf("%s = %s", etq_nivel, c("0.05", "0.10", "0.20"))
     if (length(grupos) > 1)
          legend("bottomright", bty = "n", cex = 0.8, col = c(col_esc, "gray30", "gray30"),
                 lty = c(1, 1, 1, ltys), legend = c(leg, grupos))
     else legend("bottomright", bty = "n", cex = 0.85, col = col_esc, lty = 1, legend = leg)
}
n_pan <- if (is.null(cal_rgb)) 2 else 3
for (b in list(list(arch = "figuras/calibracion_ic.png", gr = "todos", lt = 1, suf = ""),
               list(arch = "figuras/calibracion_ic_borde.png", gr = c("borde_a", "no_borde_a"),
                    lt = c(1, 3), suf = " (borde (a) / no borde (a))"))) {
     png(b$arch, width = 450 * n_pan, height = 480)
     par(mfrow = c(1, n_pan), mar = c(4.5, 4.5, 3, 1))
     panel_cal(cal_ising, "ising", b$gr, b$lt, bquote("Ising: fiabilidad de" ~ pi[i] * .(b$suf)),
               etq_nivel = "rho0")
     panel_cal(cal_gmrf, "gmrf", b$gr, b$lt, paste0("Grises: IC normal", b$suf), canal = "gris",
               etq_nivel = "sigma0")
     if (!is.null(cal_rgb))
          panel_cal(cal_rgb, "gmrf", b$gr, b$lt, paste0("RGB (global): IC normal", b$suf),
                    canal = "global", etq_nivel = "sigma0")
     invisible(dev.off())
}

# Tablas y resumen ----------
tabla <- function(res) t(sapply(res, `[[`, "tabla"))
incert <- list(ising = tabla(res_ising), gmrf = tabla(res_gmrf),
               rgb = if (!is.null(res_rgb)) tabla(res_rgb),
               calibracion = list(ising = cal_ising, ising_ece = ece_ising, gmrf = cal_gmrf, rgb = cal_rgb,
                                  niveles = niveles_ic,
                                  nota = paste("Solo diagnóstico (no recalibra ni elige nada).",
                                               "IC GMRF: media +- z * DE (aprox. normal);",
                                               "Ising: bins de ancho 0.1 en pi_i")),
               config = list(prop_top = prop_top, q_grad = q_grad, umbral_x0 = umbral_x0))
saveRDS(incert, "output/incertidumbre.rds")

cols_borde <- c("u_media", "a.u_borde", "a.u_no_borde", "a.razon", "a.top_en_borde",
                "b.prop_borde", "b.u_borde", "b.u_no_borde", "b.razon", "b.top_en_borde")
cat("\nIsing (u = de_pi):\n")
print(round(incert$ising[, c(cols_borde, "error_top", "error_resto", "spearman_u_error")], 4))
cat("\nGMRF grises (u = DE posterior):\n")
print(round(incert$gmrf[, cols_borde], 4))
print(round(incert$gmrf[, c("spearman_u_error", "error_top", "error_resto", "cobertura",
                            "cobertura_borde_a", "cobertura_no_borde_a",
                            "cobertura_borde_b", "cobertura_no_borde_b")], 4))
if (!is.null(res_rgb)) {
     cat("\nGMRF RGB (u = DE posterior media de canales):\n")
     print(round(incert$rgb, 4))
} else cat("\nRGB: faltan output/rgb_sig*.rds; se omite.\n")
cat("\nCalibración (cobertura observada a niveles 0.50 / 0.80 / 0.90 / 0.95, todos los píxeles):\n")
cob_sel <- function(lista, canal) t(sapply(lista, function(d) setNames(
     d$observada[d$grupo == "todos" & d$canal == canal & round(d$nominal, 2) %in% c(0.5, 0.8, 0.9, 0.95)], c("0.50", "0.80", "0.90", "0.95"))))
print(round(cob_sel(cal_gmrf, "gris"), 3))
if (!is.null(cal_rgb)) for (k in c("R", "G", "B", "global")) { cat("RGB", k, "\n"); print(round(cob_sel(cal_rgb, k), 3)) }
