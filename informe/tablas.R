# Funciones auxiliares del informe (informe/informe.Rmd) ----------
# Todo número del informe se calcula aquí o en los chunks a partir de output/*.rds.
# El directorio de trabajo al renderizar es informe/; la raíz del proyecto es "..".
# Los .rds grandes (RGB, 113 MB) se resumen una sola vez y se guardan en
# informe/cache_resumenes.rds; se vuelve a leer un .rds solo si cambió su mtime/tamaño.

RAIZ    <- ".."
F_CACHE <- "cache_resumenes.rds"
f_out <- function(...) file.path(RAIZ, "output", ...)
f_fig <- function(...) file.path(RAIZ, "figuras", ...)

NIV_ISING <- c("rho05", "rho10", "rho20")
NIV_GAUSS <- c("sig05", "sig10", "sig20")

# Formato ----------
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
pct <- function(x, d = 2) paste0(formatC(100 * x, format = "f", digits = d), "\u00a0\\%")  # texto y tablas
pc  <- pct
# enteros con espacio duro como separador de miles
nf  <- function(x) format(x, big.mark = "\u00a0", scientific = FALSE, trim = TRUE)
# notación científica en LaTeX: 2.80 x 10^-4
sci <- function(x, d = 2) {
     sapply(x, function(v) {
          if (is.na(v)) return("--")
          if (v == 0) return("0")
          e <- floor(log10(abs(v))); m <- v / 10^e
          if (e >= -2 && e <= 3) return(formatC(v, format = "f", digits = max(0, d + 1 - (e + 1))))
          sprintf("$%s\\times 10^{%d}$", formatC(m, format = "f", digits = d), e)
     })
}
# "media [lo, hi]"
ic <- function(m, lo, hi, d = 3) sprintf("%s [%s, %s]", fmt(m, d), fmt(lo, d), fmt(hi, d))
ic_sci <- function(m, lo, hi, d = 2) sprintf("%s [%s, %s]", sci(m, d), sci(lo, d), sci(hi, d))
# marcador visible de pendiente
pend <- function(txt) sprintf("\\textcolor{red}{\\textbf{[PENDIENTE: %s]}}", txt)
# lista en prosa: "a, b y c"
y_lista <- function(v) {
     if (length(v) <= 1) return(as.character(v))
     paste0(paste(v[-length(v)], collapse = ", "), " y ", v[length(v)])
}

# Tablas (kable + booktabs; sin kableExtra) ----------
tab <- function(df, caption, align = NULL, size = "small", ...) {
     k <- knitr::kable(df, format = "latex", booktabs = TRUE, caption = caption,
                       escape = FALSE, align = align, linesep = "", row.names = FALSE, ...)
     k <- paste(k, collapse = "\n")
     # tablas anchas: se reducen solo si exceden el ancho de la línea (adjustbox)
     k <- sub("\\begin{tabular}", "\\begin{adjustbox}{max width=\\linewidth}\\begin{tabular}", k, fixed = TRUE)
     k <- sub("\\end{tabular}", "\\end{tabular}\\end{adjustbox}", k, fixed = TRUE)
     knitr::asis_output(paste0("\\begingroup\\", size, "\n", k, "\n\\endgroup\n"))
}

# Caché de resúmenes ----------
leer_cache <- function(arch, extraer) {
     ruta <- f_out(arch)
     almacen <- if (file.exists(F_CACHE)) readRDS(F_CACHE) else list()
     if (!file.exists(ruta)) return(NULL)
     info  <- file.info(ruta)
     firma <- list(mtime = as.numeric(info$mtime), size = info$size, ext = paste(deparse(extraer), collapse = ""))
     e <- almacen[[arch]]
     if (!is.null(e) && identical(e$firma, firma)) return(e$obj)
     # memoria: solo se carga un .rds a la vez y se exige > 3000 MB disponibles
     repeat {
          libre <- suppressWarnings(as.numeric(system("free -m | awk 'NR==2{print $7}'", intern = TRUE)))
          if (length(libre) == 0 || is.na(libre) || libre > 3000) break
          Sys.sleep(30)
     }
     obj <- tryCatch({ x <- readRDS(ruta); r <- extraer(x); rm(x); r }, error = function(err) NULL)
     invisible(gc())
     if (is.null(obj)) {                       # archivo en escritura: se usa la copia previa
          warning("No se pudo leer ", arch, "; se usa el resumen en caché.")
          return(if (is.null(e)) NULL else e$obj)
     }
     almacen[[arch]] <- list(firma = firma, obj = obj)
     saveRDS(almacen, F_CACHE)
     invisible(gc())
     obj
}
# Se descartan las cadenas completas (son los objetos pesados); se conservan los
# resúmenes, los mapas por píxel y las tasas de aceptación por cadena.
quitar_cadenas <- function(x, campos) {
     if (!is.null(x$cadenas)) x$cadenas <- lapply(x$cadenas, function(ch) ch[intersect(campos, names(ch))])
     x
}
ext_ising <- function(x) quitar_cadenas(x, c("tasa_acept", "delta_final", "tiempo"))
ext_gauss <- function(x) quitar_cadenas(x, c("tasa_acept", "paso_final", "fallos_chol", "tiempo", "reanudada_en"))
ext_id    <- function(x) x
# ESS por batch means (lotes de 10 000), sumado sobre cadenas; sensibilidad del ESS de coda (AR)
bm_ess <- function(v, b = 10000) {
     m <- length(v) %/% b; v <- v[seq_len(m * b)]
     length(v) * var(v) / (b * var(colMeans(matrix(v, nrow = b))))
}
# RGB con n_iter propio (sig20, 300k): resúmenes + ESS por batch means de Sigma y lambda*Omega
ext_rgb_bm <- function(x) {
     burn <- x$config$burn; ch <- x$cadenas
     S <- rowSums(sapply(ch, function(c) apply(c$SIGMA[-(1:burn), , drop = FALSE], 2, bm_ess)))
     L <- rowSums(sapply(ch, function(c) apply(c$OMEGA[-(1:burn), , drop = FALSE] * c$LAMBDA[-(1:burn)], 2, bm_ess)))
     x <- ext_gauss(x)
     x$bm_ess <- list(Sigma = S, LamOmega = L, lote = 10000)
     x
}
# Corrida de 100k de sig20 (respaldo): solo resúmenes y métricas frente a la verdad (evaluación)
ext_rgb_100k <- function(x) {
     X0r <- png::readPNG(file.path(RAIZ, "imagenes", "astronaut_rgb.png")); X0r <- matrix(X0r, ncol = 3)
     e <- x$X_hat - X0r
     list(config = x$config[c("n_iter", "burn")], resumen = x$diagnosticos$resumen, ess_total = x$diagnosticos$ess_total,
          rhat = x$diagnosticos$rhat, geweke = x$diagnosticos$geweke, criterio = x$criterio,
          mse = mean(e^2), snr = 10 * log10(sum(X0r^2) / sum(e^2)))
}
# Prueba sintética de grises: se conserva lo necesario (sin cadenas)
ext_sint <- function(x) {
     res <- lapply(x$resultados, function(r) list(
          resumen = r$diagnosticos$resumen, ess_total = r$diagnosticos$ess_total, rhat = r$diagnosticos$rhat,
          sigma_hat = r$sigma_hat, cob_pix = cobertura_monitor(r$pix_monitor, x$x_sint), tasa_acept = r$tasa_acept))
     list(theta0 = x$theta0, comparacion = x$comparacion_camera, escenarios = x$config$escenarios,
          config = x$config[c("seed_x", "n_iter", "burn", "n_verif")], resultados = res)
}
# sensibilidad a K: se conserva solo la tabla
ext_sensK <- function(x) x[intersect(names(x), c("K", "tabla", "cumple", "K_elegido", "config"))]

cargar_datos <- function() {
     D <- list()
     D$ising <- lapply(setNames(NIV_ISING, NIV_ISING), function(n) leer_cache(sprintf("ising_%s.rds", n), ext_ising))
     D$ising_met   <- leer_cache("ising_metricas.rds", ext_id)
     D$ising_K100  <- leer_cache("ising_metricas_K100.rds", ext_id)
     D$ising_sensK <- leer_cache("ising_sensK1000.rds", ext_sensK)
     D$ising_sensK_orig <- leer_cache("ising_sensK.rds", ext_sensK)
     D$ising_bfijo <- leer_cache("ising_beta_fijo.rds", function(x) x[c("beta", "rho", "prop_recuperada")])
     D$gmrf <- lapply(setNames(NIV_GAUSS, NIV_GAUSS), function(n) leer_cache(sprintf("gmrf_%s.rds", n), ext_gauss))
     D$gmrf_met   <- leer_cache("gmrf_metricas.rds", ext_id)
     D$gmrf_lfijo <- leer_cache("gmrf_lambda_fijo.rds", function(x) x[c("lambda", "sigma2", "mu", "tau", "mse")])
     D$gmrf_marg  <- leer_cache("gmrf_marginal.rds", function(x) list(
          tabla = lapply(x$resultados, function(r) r$tabla), corr = lapply(x$resultados, function(r) r$corr), verif = x$verificacion_formula,
          moda = lapply(x$resultados, function(r) r$moda), convergencia = sapply(x$resultados, function(r) r$convergencia)))
     D$gmrf_10k <- lapply(setNames(NIV_GAUSS, NIV_GAUSS), function(n) leer_cache(sprintf("gmrf_%s_n10k.rds", n), function(x)
          list(diag = x$diagnosticos, config = x$config[c("n_iter", "burn")])))
     D$gmrf_met_10k <- leer_cache("gmrf_metricas_n10k.rds", ext_id)
     D$rgb <- lapply(setNames(NIV_GAUSS, NIV_GAUSS), function(n)
          leer_cache(sprintf("rgb_%s.rds", n), if (n == "sig20") ext_rgb_bm else ext_gauss))
     D$rgb20_100k <- leer_cache("rgb_sig20_n100k.rds", ext_rgb_100k)
     D$ising_ini005 <- comparar_ini_ising()
     D$rgb_met   <- leer_cache("rgb_metricas.rds", ext_id)
     D$rgb_lfijo <- leer_cache("rgb_lambda_fijo.rds", function(x) x[c("lambda", "Sigma", "Omega", "mu", "Lam", "mse")])
     ext_marg <- function(x) lapply(x, function(r) r[c("n_iter", "th_mcmc", "moda", "ic", "lambda_perfil", "convergencia", "tiempo")])
     # sig05 y sig10 de rgb_marginal.rds; sig20 de la corrida de 300k (en rgb_marginal.rds, $sig20 es de 100k)
     D$rgb_marg  <- leer_cache("rgb_marginal.rds", ext_marg)
     D$rgb_marg$sig20 <- leer_cache("rgb_marginal_sig20_n300k.rds", ext_marg)$sig20
     D$rgb_35k <- lapply(setNames(NIV_GAUSS, NIV_GAUSS), function(n) leer_cache(sprintf("rgb_%s_n35k.rds", n), function(x)
          list(criterio = x$criterio, config = x$config[c("n_iter", "burn")])))
     D$rgb_met_35k <- leer_cache("rgb_metricas_n35k.rds", ext_id)
     D$incert <- leer_cache("incertidumbre.rds", ext_id)
     D$explor <- leer_cache("exploracion.rds", ext_id)
     D$sintetico <- leer_cache("sintetico_gmrf.rds", ext_sint)
     D
}

# Imágenes originales (solo para EVALUAR; nunca para inferir) ----------
cargar_originales <- function() {
     horse  <- png::readPNG(file.path(RAIZ, "imagenes", "horse_binaria.png"))
     camera <- png::readPNG(file.path(RAIZ, "imagenes", "camera_grises.png"))
     astro  <- png::readPNG(file.path(RAIZ, "imagenes", "astronaut_rgb.png"))
     list(bin = ifelse(as.vector(horse) == 0, 1, -1),   # 0 (negro) -> +1; 1 (blanco) -> -1
          gris = as.vector(camera), rgb = matrix(astro, ncol = 3))
}

# Bordes (verdad, solo evaluación): pixel con algún vecino cuyo valor difiere ----------
# umbral = 0 para la imagen binaria (cualquier cambio de estado); 0.1 para grises y RGB
# (como en 93_incertidumbre.R, borde (b))
mascara_borde <- function(x0, aristas, P, umbral) {
     z <- as.matrix(x0)
     d <- apply(z, 2, function(zk) abs(zk[aristas[, 1]] - zk[aristas[, 2]]))
     d <- if (is.matrix(d)) apply(d, 1, max) else d
     m <- numeric(P)
     idx <- c(aristas[, 1], aristas[, 2]); v <- c(d, d)
     o <- order(idx, -v); pri <- !duplicated(idx[o])
     m[idx[o][pri]] <- v[o][pri]
     m > umbral
}

# Cobertura de los IC 95 % de los píxeles monitoreados frente a la verdad ----------
cobertura_monitor <- function(pm, x0) {
     verdad <- if (is.null(pm$canal)) x0[pm$k] else x0[cbind(pm$k, match(pm$canal, c("R", "G", "B")))]
     c(cubre = sum(pm$q2.5 <= verdad & verdad <= pm$q97.5), n = nrow(pm))
}

# Diagnósticos en formato de tabla ----------
# diag: lista del .rds (resumen, ess_total, rhat, geweke); filas = nombres de parámetros
tabla_diag <- function(diag, nombres = NULL, sci_par = NULL, d = 3) {
    rs <- diag$resumen
    p  <- rownames(rs)
    rh <- diag$rhat
    gw <- diag$geweke
    zmax <- apply(abs(gw), 2, max)
    data.frame(par = if (is.null(nombres)) p else nombres[p],
               media = rs[, "media"], ic = NA_character_,
               ess = diag$ess_total[p], rh = rh[p, 1], rhs = rh[p, 2],
               z = zmax[p], stringsAsFactors = FALSE)
}

# lista "a, b y c" usable dentro de $...$ o en texto (\mbox funciona en ambos modos)
ym <- function(v) {
     if (length(v) <= 1) return(as.character(v))
     paste0(paste(v[-length(v)], collapse = ", "), "\\mbox{ y }", v[length(v)])
}

# Resultados derivados más antiguos que sus fuentes (p. ej. incertidumbre.rds tras una nueva corrida) ----------
obsoleto <- function(derivados, fuentes) {
     mt <- function(a) file.mtime(f_out(a))
     d <- derivados[file.exists(f_out(derivados))]
     s <- fuentes[file.exists(f_out(fuentes))]
     if (!length(d) || !length(s)) return(character())
     tope <- max(sapply(s, mt))
     d[sapply(d, function(x) mt(x) < tope)]
}

# Repetición del Ising con rho0 = 0.05 y rho inicial 0.06 frente a la corrida con 0.05 ----------
# (archivos pequeños, se leen sin caché). Devuelve, por cadena y parámetro, las iteraciones que difieren.
comparar_ini_ising <- function() {
     a <- f_out("ising_rho05.rds"); b <- f_out("ising_rho05_rhoini005.rds")
     if (!file.exists(a) || !file.exists(b)) return(NULL)
     a <- readRDS(a); b <- readRDS(b); burn <- a$config$burn
     dif <- lapply(1:3, function(k) sapply(c("BETA", "RHO", "S"), function(n) which(a$cadenas[[k]][[n]] != b$cadenas[[k]][[n]]), simplify = FALSE))
     list(rho_ini_a = a$config$inicios$rho_ini, rho_ini_b = b$config$inicios$rho_ini, dif = dif, burn = burn,
          post_burn_ident = all(sapply(dif, function(d) all(sapply(d, function(i) !any(i > burn))))),
          n_dif = sapply(dif, function(d) max(0, unlist(d))))
}

# Equivalencia del paquete restauraBayes con el código original ----------
# Lee output/equivalencia_paquete.rds (90_equivalencia_paquete.R) y resume número y cobertura.
resumen_equivalencia <- function() {
     x <- readRDS(f_out("equivalencia_paquete.rds"))
     o <- x$objeto
     list(n = nrow(x), n_ok = sum(x$identical), dif_max = max(x$dif_max),
          n_mcmc   = sum(grepl("^mcmc_(ising|gmrf|rgb) (paquete|con checkpoint)", o)),
          n_ckpt   = sum(grepl("checkpoint", o)),
          n_restau = sum(grepl("^restaurar", o)),
          n_200    = sum(grepl("\\[1:200\\]", o)),
          n_otros  = sum(!grepl("^mcmc_|^restaurar|\\[1:200\\]", o)))
}
