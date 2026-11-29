# Exploración de las imágenes originales (actividad 3.1 de caso.Rmd) ----------
# Uso: Rscript 00_exploracion.R (desde la raíz del proyecto).
# Solo describe las imágenes: nada de aquí se usa para elegir hiperparámetros,
# valores iniciales ni configuración del MCMC (los modelos ya están corridos).
# Salidas: figuras/exploracion_imagenes.png, figuras/exploracion_distribuciones.png
#          y output/exploracion.rds (tablas resumen).

source("01_grafo.R")
dir.create("output", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# Lectura y vectorización ----------
horse     <- png::readPNG("imagenes/horse_binaria.png")
camera    <- png::readPNG("imagenes/camera_grises.png")
astronaut <- png::readPNG("imagenes/astronaut_rgb.png")
stopifnot(identical(dim(horse), c(128L, 128L)),
          identical(dim(camera), c(128L, 128L)),
          identical(dim(astronaut), c(128L, 128L, 3L)))
M <- nrow(horse); N <- ncol(horse)
g <- construir_grafo(M = M, N = N)

x_bin  <- ifelse(img_a_vec(horse) == 0, 1, -1)   # 0 (negro) -> +1, 1 (blanco) -> -1
x_gris <- img_a_vec(camera)
X_rgb  <- rgb_a_mat(astronaut)                    # P x 3 (R, G, B)
colnames(X_rgb) <- c("R", "G", "B")

# Resúmenes ----------
# estadísticos marginales de un vector de intensidades en [0, 1]
resumen_int <- function(z) {
     q <- quantile(z, probs = c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
     c(media = mean(z), de = sd(z), q0 = q[1], q25 = q[2], q50 = q[3],
       q75 = q[4], q100 = q[5], prop_0 = mean(z == 0), prop_1 = mean(z == 1))
}
# estructura espacial: diferencias absolutas sobre las aristas del grafo
resumen_aristas <- function(z, e = g$aristas, umbral = 0.1) {
     d <- abs(z[e[, 1]] - z[e[, 2]])
     q <- quantile(d, probs = c(0.25, 0.5, 0.75, 0.9, 1), names = FALSE)
     c(media_dif = mean(d), q25 = q[1], q50 = q[2], q75 = q[3], q90 = q[4],
       max = q[5], prop_borde = mean(d > umbral))
}

tab_bin <- c(prop_mas1 = mean(x_bin == 1), prop_menos1 = mean(x_bin == -1),
             prop_aristas_discordantes = mean(x_bin[g$aristas[, 1]] != x_bin[g$aristas[, 2]]))
tab_marg <- rbind(gris = resumen_int(x_gris), t(apply(X_rgb, 2, resumen_int)))
tab_ar   <- rbind(gris = resumen_aristas(x_gris), t(apply(X_rgb, 2, resumen_aristas)))
cor_rgb  <- cor(X_rgb)

explo <- list(binaria = tab_bin, marginales = tab_marg, aristas = tab_ar,
              cor_rgb = cor_rgb, n_aristas = nrow(g$aristas), umbral_borde = 0.1)
saveRDS(explo, "output/exploracion.rds")

cat("\nBinaria (+1 = negro, -1 = blanco):\n"); print(round(tab_bin, 4))
cat("\nIntensidades (grises y canales RGB):\n"); print(round(tab_marg, 4))
cat("\nDiferencias absolutas entre vecinos (", nrow(g$aristas), "aristas; borde: > 0.1):\n")
print(round(tab_ar, 4))
cat("\nCorrelación entre canales RGB:\n"); print(round(cor_rgb, 4))

# Figura: imágenes originales ----------
png("figuras/exploracion_imagenes.png", width = 1050, height = 380)
par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2.5, 0.5))
plot(as.raster(horse), interpolate = FALSE);     title("Binaria (horse)", cex.main = 1.4)
plot(as.raster(camera), interpolate = FALSE);    title("Escala de grises (camera)", cex.main = 1.4)
plot(as.raster(astronaut), interpolate = FALSE); title("RGB (astronaut)", cex.main = 1.4)
invisible(dev.off())

# Figura: distribuciones ----------
png("figuras/exploracion_distribuciones.png", width = 1200, height = 400)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.5, 1))
# (a) frecuencias de la binaria codificada
fr <- table(factor(x_bin, levels = c(1, -1)))
bp <- barplot(fr / length(x_bin), names.arg = c("+1 (negro)", "-1 (blanco)"),
              col = c("gray20", "gray90"), ylim = c(0, 1), ylab = "Proporción",
              main = "(a) Binaria: frecuencias")
text(bp, fr / length(x_bin), labels = sprintf("%.3f (n = %d)", fr / length(x_bin), fr),
     pos = 3)
# (b) histograma de grises
hist(x_gris, breaks = seq(0, 1, length.out = 51), col = "gray60", border = "white",
     xlab = "Intensidad", ylab = "Frecuencia", main = "(b) Grises: intensidades")
# (c) histogramas superpuestos por canal
cols_rgb <- c(R = rgb(1, 0, 0, 0.35), G = rgb(0, 0.6, 0, 0.35), B = rgb(0, 0, 1, 0.35))
br <- seq(0, 1, length.out = 51)
hs <- lapply(colnames(X_rgb), function(k) hist(X_rgb[, k], breaks = br, plot = FALSE))
plot(NA, xlim = c(0, 1), ylim = c(0, max(sapply(hs, function(h) max(h$counts)))),
     xlab = "Intensidad", ylab = "Frecuencia", main = "(c) RGB: intensidades por canal")
for (k in 1:3) plot(hs[[k]], col = cols_rgb[k], border = NA, add = TRUE)
legend("topright", legend = c("R", "G", "B"), fill = cols_rgb, bty = "n")
invisible(dev.off())
