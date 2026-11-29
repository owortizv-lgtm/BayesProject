# Interfaz de alto nivel ----------
# Envoltorios sobre los muestreadores del proyecto (mcmc_ising, mcmc_gmrf, mcmc_rgb).
# No cambian la lógica ni el orden de consumo del RNG: con las mismas semillas e inicios
# dan las mismas cadenas que las llamadas directas.

# Imágenes ----------

#' Leer una imagen PNG
#'
#' Lee un PNG, quita el canal alfa si existe y detecta el tipo: `"binaria"` (un canal
#' con valores 0/1), `"grises"` (un canal, o tres canales iguales) o `"rgb"`. Para la
#' binaria aplica la codificación del proyecto: 0 (negro) -> +1 y 1 (blanco) -> -1, de
#' modo que `pi_i = Pr(X_i = +1 | y)` es la probabilidad de negro.
#'
#' @param ruta Ruta del archivo PNG.
#' @param tipo `NULL` (detección automática) o uno de `"binaria"`, `"grises"`, `"rgb"`.
#' @return Objeto de clase `imagen`: lista con `datos` (vector de longitud `P` en orden
#'   por columnas, o matriz `P x 3` para RGB), `M`, `N`, `P`, `tipo`, `contaminada`,
#'   `nivel`, `semilla` y `ruta`.
#' @examples
#' img <- leer_imagen(system.file("extdata", "figura_binaria.png", package = "restauraBayes"))
#' img
#' @export
leer_imagen <- function(ruta, tipo = NULL) {
     img <- png::readPNG(ruta)
     d   <- dim(img)
     if (length(d) == 3) {
          if (d[3] %in% c(2, 4)) img <- img[, , seq_len(d[3] - 1), drop = FALSE]   # canal alfa
          if (dim(img)[3] == 1) {
               img <- img[, , 1]
          } else if (!identical(tipo, "rgb") &&
                     max(abs(img[, , 1] - img[, , 2])) == 0 &&
                     max(abs(img[, , 1] - img[, , 3])) == 0) {
               img <- img[, , 1]                                    # gris guardado en 3 canales
          }
     }
     if (is.null(tipo))
          tipo <- if (length(dim(img)) == 3) "rgb" else if (all(img %in% c(0, 1))) "binaria" else "grises"
     tipo <- match.arg(tipo, c("binaria", "grises", "rgb"))
     M <- dim(img)[1]; N <- dim(img)[2]
     datos <- switch(tipo,
          binaria = {
               if (length(dim(img)) == 3) stop("Una imagen binaria debe tener un solo canal.", call. = FALSE)
               if (!all(img %in% c(0, 1))) {
                    warning("Imagen no binaria: se umbraliza en 0.5.", call. = FALSE)
                    img <- (img >= 0.5) * 1
               }
               ifelse(as.vector(img) == 0, 1, -1)                  # 0 (negro) -> +1, 1 (blanco) -> -1
          },
          grises = {
               if (length(dim(img)) == 3) stop("La imagen tiene 3 canales distintos: use tipo = 'rgb'.", call. = FALSE)
               as.vector(img)
          },
          rgb = {
               if (length(dim(img)) != 3) stop("La imagen no tiene 3 canales.", call. = FALSE)
               rgb_a_mat(img)
          })
     nueva_imagen(datos = datos, M = M, N = N, tipo = tipo, ruta = ruta)
}

# Constructor interno
nueva_imagen <- function(datos, M, N, tipo, contaminada = FALSE, nivel = NA_real_,
                         semilla = NA_real_, ruta = NA_character_) {
     structure(list(datos = datos, M = M, N = N, P = M * N, tipo = tipo,
                    contaminada = contaminada, nivel = nivel, semilla = semilla, ruta = ruta),
               class = "imagen")
}

#' Convertir datos en un objeto `imagen`
#'
#' Acepta un objeto `imagen` (se devuelve igual), una matriz `M x N` (binaria si sus
#' valores están en \{-1, +1\}, ya codificada; si no, grises) o un arreglo `M x N x 3`
#' (RGB).
#'
#' @param x Objeto a convertir.
#' @param tipo `NULL` o tipo forzado.
#' @return Objeto de clase `imagen`.
#' @examples
#' como_imagen(matrix(c(-1, 1, 1, -1), 2, 2))
#' @export
como_imagen <- function(x, tipo = NULL) {
     if (inherits(x, "imagen")) return(x)
     if (is.array(x) && length(dim(x)) == 3) {
          if (dim(x)[3] != 3) stop("Se esperaba un arreglo M x N x 3.", call. = FALSE)
          return(nueva_imagen(datos = rgb_a_mat(x), M = dim(x)[1], N = dim(x)[2], tipo = "rgb"))
     }
     if (!is.matrix(x)) stop("Use una matriz M x N, un arreglo M x N x 3 o leer_imagen().", call. = FALSE)
     if (is.null(tipo)) tipo <- if (all(x %in% c(-1, 1))) "binaria" else "grises"
     nueva_imagen(datos = as.vector(x), M = nrow(x), N = ncol(x), tipo = tipo)
}

#' @method print imagen
#' @export
print.imagen <- function(x, ...) {
     cat(sprintf("<imagen %s %d x %d>", x$tipo, x$M, x$N))
     if (isTRUE(x$contaminada))
          cat(sprintf(" contaminada con %s = %s (semilla %s)",
                      if (x$tipo == "binaria") "rho0" else "sigma0", format(x$nivel), format(x$semilla)))
     cat("\n")
     invisible(x)
}

# Matriz o arreglo listo para as.raster (recorte solo visual)
img_raster <- function(datos, M, N, tipo) {
     switch(tipo,
            binaria = matrix((1 - datos) / 2, M, N),                # +1 -> negro, -1 -> blanco
            grises  = matrix(pmin(pmax(datos, 0), 1), M, N),
            rgb     = mat_a_rgb(pmin(pmax(datos, 0), 1), M, N))
}

panel_img <- function(img, titulo) {
     plot(as.raster(img), interpolate = FALSE)
     title(main = titulo, cex.main = 1)
}

#' @method plot imagen
#' @export
plot.imagen <- function(x, ...) {
     op <- par(mar = c(0.5, 0.5, 2, 0.5)); on.exit(par(op))
     titulo <- if (isTRUE(x$contaminada)) "Contaminada" else "Imagen"
     panel_img(img_raster(x$datos, x$M, x$N, x$tipo), titulo)
     invisible(x)
}

# Contaminación ----------

#' Contaminar una imagen (una realización con semilla obligatoria)
#'
#' Binaria: cada píxel cambia de signo con probabilidad `nivel` (`rho0`). Grises y RGB:
#' ruido gaussiano `N(0, nivel^2)` independiente por píxel y canal (`sigma0`), sin
#' recortar. Da exactamente lo mismo que [contaminar_ising()], [contaminar_gmrf()] o
#' [contaminar_rgb()] con la misma semilla. Una sola realización por escenario: la
#' semilla se declara de antemano y no se prueban varias.
#'
#' @param img Objeto `imagen` (de [leer_imagen()]).
#' @param nivel `rho0` (binaria) o `sigma0` (grises y RGB).
#' @param semilla Semilla (obligatoria).
#' @return Objeto `imagen` con `contaminada = TRUE`.
#' @examples
#' img <- leer_imagen(system.file("extdata", "figura_grises.png", package = "restauraBayes"))
#' y <- contaminar(img, nivel = 0.1, semilla = 3101)
#' y
#' @export
contaminar <- function(img, nivel, semilla) {
     if (missing(semilla) || is.null(semilla) || length(semilla) != 1 || is.na(semilla))
          stop("'semilla' es obligatoria (una sola realizaci\u00f3n declarada de antemano).", call. = FALSE)
     img <- como_imagen(img)
     if (isTRUE(img$contaminada)) warning("La imagen ya estaba contaminada.", call. = FALSE)
     datos <- switch(img$tipo,
                     binaria = contaminar_ising(x0 = img$datos, rho0 = nivel, seed = semilla),
                     grises  = contaminar_gmrf(x0 = img$datos, sigma0 = nivel, seed = semilla),
                     rgb     = contaminar_rgb(X0 = img$datos, sigma0 = nivel, seed = semilla))
     nueva_imagen(datos = datos, M = img$M, N = img$N, tipo = img$tipo, contaminada = TRUE,
                  nivel = nivel, semilla = semilla, ruta = img$ruta)
}

# Configuración por defecto ----------

modelo_de_tipo <- function(modelo, tipo) {
     equiv <- c(ising = "ising", binaria = "ising", gmrf = "gmrf", grises = "gmrf", rgb = "rgb")
     if (identical(modelo, "auto")) return(unname(equiv[tipo]))
     if (!modelo %in% names(equiv)) stop("Modelo desconocido: ", modelo, call. = FALSE)
     unname(equiv[modelo])
}

#' Hiperparámetros por defecto (los declarados en 99_ejecutar.R)
#'
#' Ising: `a_b = 2, b_b = 2` (Gamma de beta), `a_r = 1, b_r = 1` (Beta de rho),
#' `delta_ini = 0.05`. GMRF grises: `a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1,
#' a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01`. RGB: `nu_e = 5, S_e = 0.005 I_3,
#' m_mu = (0.5, 0.5, 0.5), V_mu = I_3, nu_om = 4, S_om = I_3, a_l = 1, b_l = 1e-4`.
#' Ninguno depende de la imagen original ni de los niveles de ruido verdaderos.
#'
#' @param modelo `"ising"`, `"gmrf"` o `"rgb"` (también `"binaria"`, `"grises"`).
#' @return Lista de hiperparámetros.
#' @examples
#' hiper_por_defecto("gmrf")
#' @export
hiper_por_defecto <- function(modelo) {
     switch(modelo_de_tipo(modelo, NA),
            ising = list(a_b = 2, b_b = 2, a_r = 1, b_r = 1, delta_ini = 0.05),
            gmrf  = list(a_s = 1, b_s = 0.01, m_mu = 0.5, s2_mu = 1,
                         a_t = 1, b_t = 0.1, a_l = 1, b_l = 0.01),
            rgb   = list(nu_e = 5, S_e = 0.005 * diag(3), m_mu = rep(0.5, 3), V_mu = diag(3),
                         nu_om = 4, S_om = diag(3), a_l = 1, b_l = 1e-4))
}

#' Valores iniciales por defecto (los del proyecto)
#'
#' Inicios dispersos que no dependen de la imagen original ni del nivel de ruido.
#' Con `cadenas <= 3` se usan las primeras filas de los inicios del proyecto:
#' * Ising: `beta0 = (0.3, 0.8, 1.2)`, `rho_ini = (0.06, 0.25, 0.45)`. Ningún inicio por
#'   defecto coincide con los niveles de ruido del proyecto (`rho0 = 0.05, 0.10, 0.20`).
#'   **Nota de reproducibilidad:** en las corridas del informe la cadena 1 empezó en
#'   `rho_ini = 0.05` en los escenarios `rho0 = 0.10` y `0.20` (donde 0.05 no coincidía
#'   con el valor verdadero) y en `rho_ini = 0.06` en el escenario `rho0 = 0.05`. Para
#'   reproducir exactamente esas corridas hay que pasar `inicios` explícitos a
#'   [restaurar()], p. ej. `data.frame(beta0 = c(0.3, 0.8, 1.2), rho_ini = c(0.05, 0.25, 0.45))`
#'   para `rho0 = 0.10`; también están en `config$inicios` de cada `output/ising_*.rds`.
#' * GMRF grises: `sigma2 = (0.002, 0.02, 0.2)`, `tau = (0.1, 1, 10)`,
#'   `lambda = (10, 100, 1000)`, `mu = (0.2, 0.5, 0.8)`; `x`: cadena 1 = `y`, cadena 2 =
#'   `y + N(0, 0.1^2)`, cadena 3 = media condicional suavizada de `y`
#'   (`tau = 1e-3`, `lambda = 100`, `sigma2 = var(y)`, `mu = mean(y)`).
#' * RGB: `Sigma = (0.002, 0.02, 0.2) I_3`, `Omega = (0.01, 0.1, 1) I_3`,
#'   `lambda = (100, 1e3, 1e4)`, `mu = (0.2, 0.5, 0.8) 1_3`; `X`: `Y`, `Y + N(0, 0.1^2)` y
#'   media condicional de `Y` (`Omega = 0.01 I_3`, `lambda = 1000`, `Sigma = cov(Y)`).
#'
#' Con más de 3 cadenas los valores se interpolan (en escala log para las escalas)
#' entre los extremos anteriores (en el Ising, `rho_ini` va de 0.06 a 0.45).
#'
#' @param modelo `"ising"`, `"gmrf"` o `"rgb"`.
#' @param cadenas Número de cadenas.
#' @return `data.frame` con una fila por cadena; para los GMRF, el atributo
#'   `"suavizado"` guarda los parámetros del inicio suavizado.
#' @examples
#' inicios_por_defecto("ising")
#' @export
inicios_por_defecto <- function(modelo, cadenas = 3) {
     modelo <- modelo_de_tipo(modelo, NA)
     k   <- seq_len(cadenas)
     # valores exactos del proyecto con <= 3 cadenas (sin recalcular la media geométrica)
     geo <- function(v) if (cadenas <= 3) v[k] else exp(seq(log(v[1]), log(v[3]), length.out = cadenas))
     lin <- function(v) if (cadenas <= 3) v[k] else seq(v[1], v[3], length.out = cadenas)
     tipo_x <- function() if (cadenas <= 3) c("y", "y", "suavizado")[k] else ifelse(k %% 3 == 0, "suavizado", "y")
     sd_x   <- function() if (cadenas <= 3) c(0, 0.1, 0)[k] else ifelse(k %% 3 == 2, 0.1, 0)
     switch(modelo,
            ising = data.frame(beta0 = lin(c(0.3, 0.8, 1.2)), rho_ini = lin(c(0.06, 0.25, 0.45))),
            gmrf  = structure(data.frame(sigma2 = geo(c(0.002, 0.02, 0.2)), tau = geo(c(0.1, 1, 10)),
                                         lambda = geo(c(10, 100, 1000)), mu = lin(c(0.2, 0.5, 0.8)),
                                         sd_x = sd_x(), x_ini = tipo_x()),
                              suavizado = list(tau = 1e-3, lambda = 100)),
            rgb   = structure(data.frame(sigma = geo(c(0.002, 0.02, 0.2)), omega = geo(c(0.01, 0.1, 1)),
                                         lambda = geo(c(100, 1e3, 1e4)), mu = lin(c(0.2, 0.5, 0.8)),
                                         sd_x = sd_x(), x_ini = tipo_x()),
                              suavizado = list(omega = 0.01, lambda = 1000)))
}

# Contador ----------
# Barra de cli actualizada cada ~1 % de las iteraciones. Toda llamada a cli se evalúa
# con sin_rng(): la barra no altera la secuencia de números aleatorios.
crear_contador <- function(total, nombre, envir) {
     id   <- sin_rng(cli::cli_progress_bar(
          name = nombre, total = total, clear = FALSE, .envir = envir,
          format = paste("{cli::pb_name} {cli::pb_bar} {cli::pb_percent} | iter",
                         "{cli::pb_current}/{cli::pb_total} | {cli::pb_elapsed} |",
                         "ETA {cli::pb_eta}")))
     cada <- max(1L, as.integer(total %/% 100))
     list(id = id,
          actualizar = function(t) {
               if (t %% cada == 0L || t == total)
                    sin_rng(cli::cli_progress_update(id = id, set = t, .envir = envir))
          },
          cerrar = function() sin_rng(cli::cli_progress_done(id = id, .envir = envir)))
}

fmt_seg <- function(s) {
     if (s < 60) sprintf("%.0f s", s) else if (s < 3600) sprintf("%.1f min", s / 60) else sprintf("%.1f h", s / 3600)
}

# Restauración ----------

#' Restaurar una imagen por MCMC
#'
#' Ajusta el modelo bayesiano correspondiente (Ising para binaria, GMRF para escala de
#' grises, GMRF multivariado para RGB) con varias cadenas y devuelve la imagen
#' restaurada, la DE posterior por píxel, las cadenas y los diagnósticos. Llama a
#' [mcmc_ising()], [mcmc_gmrf()] o [mcmc_rgb()] sin cambiar su lógica: con las mismas
#' semillas e inicios, las cadenas son idénticas a las de las llamadas directas.
#'
#' **Estimación del tiempo.** Con `progreso = TRUE` y `n_calibracion > 0`, antes de empezar
#' se corren `1` y `1 + n_calibracion` iteraciones de la cadena 1 (sin checkpoint) y se
#' informa el tiempo estimado. La calibración se evalúa guardando y restaurando
#' `.Random.seed`, y cada cadena llama a `set.seed(semilla)` al empezar, así que no
#' altera las cadenas.
#'
#' **Contador.** Barra de `cli` con porcentaje, iteración, tiempo transcurrido y restante,
#' actualizada cada ~1 % de las iteraciones; las llamadas a `cli` no consumen números
#' aleatorios (se restaura `.Random.seed`), por lo que `progreso = FALSE` da exactamente
#' las mismas cadenas. En paralelo, las cadenas 2, 3, ... corren en procesos hijos
#' (`parallel::mcparallel`) y la cadena 1 en el proceso principal: **la barra muestra el
#' progreso de la cadena 1**, que es representativo porque todas hacen el mismo trabajo
#' por iteración. En secuencia hay una barra por cadena. Ctrl+C interrumpe (los barridos
#' en C++ llaman a `checkUserInterrupt`) y termina los procesos hijos.
#'
#' En Windows (`.Platform$OS.type == "windows"`) las cadenas corren en secuencia.
#'
#' **RNG global.** La cadena 1 corre siempre en el proceso principal (en paralelo y en
#' secuencia) y llama a `set.seed(semillas[1])`; por eso, al terminar, el estado global del
#' RNG (`.Random.seed`) queda modificado (en secuencia, por la última cadena corrida). Si
#' necesita conservarlo, guárdelo antes y restáurelo después.
#'
#' @param y Imagen contaminada (objeto `imagen` de [contaminar()] o [leer_imagen()], o una
#'   matriz / arreglo; ver [como_imagen()]). No se recorta.
#' @param modelo `"auto"` (según el tipo de imagen), `"ising"`, `"gmrf"` o `"rgb"`.
#' @param hiper Hiperparámetros; por defecto [hiper_por_defecto()].
#' @param n_iter,burn Iteraciones totales y de calentamiento: enteros positivos con
#'   `burn < n_iter` (las cadenas guardadas incluyen el calentamiento; las medias por
#'   píxel solo usan el post-calentamiento).
#' @param cadenas Número de cadenas.
#' @param semillas Semillas de las cadenas (una por cadena).
#' @param inicios `data.frame` de inicios (formato de [inicios_por_defecto()]); `NULL` usa
#'   los del proyecto.
#' @param K Barridos de la imagen auxiliar del exchange (solo Ising).
#' @param progreso Mostrar la estimación de tiempo y la barra de progreso.
#' @param paralelo Correr las cadenas en paralelo (no en Windows).
#' @param ckpt Solo RGB: prefijo de ruta para los puntos de control; la cadena `k` usa
#'   `paste0(ckpt, "_cad", k, ".rds")`. Ver [mcmc_rgb()].
#' @param n_calibracion Iteraciones de calibración para estimar el tiempo (0 = no estimar).
#' @param ... Argumentos adicionales para el muestreador (p. ej. `paso_ini`, `adaptar`,
#'   `n_ajuste`, `pix_monitor`, `cada_ckpt`, `borrar_ckpt`, `verbose`).
#' @return Objeto de clase `restauracion`: lista con `modelo`, `y`, `estimacion`
#'   (x_hat: signo de `pi_i - 0.5` en el Ising; media posterior en los GMRF), `pi` (Ising),
#'   `de` (DE posterior por píxel; en el Ising `sqrt(pi (1 - pi))`), `cadenas`,
#'   `diagnosticos`, `ic_pixeles` (GMRF), `tasa_acept`, `config` y `tiempo`.
#' @examples
#' img <- leer_imagen(system.file("extdata", "figura_binaria.png", package = "restauraBayes"))
#' y   <- contaminar(img, nivel = 0.1, semilla = 2101)
#' fit <- restaurar(y, n_iter = 60, burn = 20, K = 5, paralelo = FALSE, progreso = FALSE)
#' fit
#' @export
restaurar <- function(y, modelo = "auto", hiper = NULL, n_iter, burn, cadenas = 3,
                      semillas = seq_len(cadenas), inicios = NULL, K = 300,
                      progreso = TRUE, paralelo = TRUE, ckpt = NULL, n_calibracion = 5, ...) {
     t0     <- proc.time()[["elapsed"]]
     es_entero_pos <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v) &&
          v >= 1 && v == round(v)
     if (missing(n_iter) || !es_entero_pos(n_iter))
          stop("'n_iter' debe ser un entero positivo.", call. = FALSE)
     if (missing(burn) || !es_entero_pos(burn))
          stop("'burn' debe ser un entero positivo.", call. = FALSE)
     if (burn >= n_iter)
          stop(sprintf("'burn' (%s) debe ser menor que 'n_iter' (%s).", format(burn), format(n_iter)),
               call. = FALSE)
     y      <- como_imagen(y)
     modelo <- modelo_de_tipo(modelo, y$tipo)
     if (is.null(hiper))   hiper   <- hiper_por_defecto(modelo)
     if (is.null(inicios)) inicios <- inicios_por_defecto(modelo, cadenas)
     if (length(semillas) != cadenas) stop("Se necesita una semilla por cadena.", call. = FALSE)
     if (nrow(inicios) < cadenas) stop("'inicios' tiene menos filas que cadenas.", call. = FALSE)
     if (!is.null(ckpt) && modelo != "rgb") warning("'ckpt' solo se usa en el modelo RGB.", call. = FALSE)
     extra <- list(...)
     g  <- construir_grafo(y$M, y$N)
     pm <- if (modelo != "ising")
          sin_rng(definir_pix_monitor(M = y$M, N = y$N, n_extra = 7, seed = 4242))
     if (!is.null(extra$pix_monitor) && modelo != "ising")
          pm <- data.frame(k = extra$pix_monitor, i = (extra$pix_monitor - 1) %% y$M + 1,
                           j = (extra$pix_monitor - 1) %/% y$M + 1)
     suav <- attr(inicios, "suavizado")
     if (is.null(suav)) suav <- attr(inicios_por_defecto(modelo, 1), "suavizado")

     # Una cadena (k), con n_it iteraciones y contador opcional
     correr_cadena <- function(k, n_it = n_iter, bu = burn, prog = NULL, usar_ckpt = TRUE) {
          args <- switch(modelo,
               ising = list(y = y$datos, g = g, n_iter = n_it, burn = bu,
                            a_b = hiper$a_b, b_b = hiper$b_b, a_r = hiper$a_r, b_r = hiper$b_r,
                            delta = hiper$delta_ini, K = K, beta0 = inicios$beta0[k],
                            rho_ini = inicios$rho_ini[k], seed = semillas[k]),
               gmrf = {
                    yv    <- y$datos
                    x_ini <- if (identical(inicios$x_ini[k], "suavizado"))
                         media_condicional_gmrf(y = yv, g = g, sigma2 = var(yv), mu = mean(yv),
                                                tau = suav$tau, lambda = suav$lambda)
                    list(y = yv, g = g, n_iter = n_it, burn = bu, hiper = hiper,
                         ini = list(sigma2 = inicios$sigma2[k], tau = inicios$tau[k],
                                    lambda = inicios$lambda[k], mu = inicios$mu[k],
                                    x = x_ini, sd_x = inicios$sd_x[k]),
                         seed = semillas[k], pix_monitor = pm$k)
               },
               rgb = {
                    Yv    <- y$datos
                    X_ini <- if (identical(inicios$x_ini[k], "suavizado"))
                         media_condicional_rgb(Y = Yv, g = g, Sigma = cov(Yv),
                                               Omega = suav$omega * diag(3), mu = colMeans(Yv),
                                               lambda = suav$lambda)
                    a <- list(Y = Yv, g = g, n_iter = n_it, burn = bu, hiper = hiper,
                              ini = list(Sigma = inicios$sigma[k] * diag(3),
                                         Omega = inicios$omega[k] * diag(3),
                                         mu = rep(inicios$mu[k], 3), lambda = inicios$lambda[k],
                                         X = X_ini, sd_x = inicios$sd_x[k]),
                              seed = semillas[k], pix_monitor = pm$k)
                    if (!is.null(ckpt) && usar_ckpt) {
                         a$ckpt    <- sprintf("%s_cad%d.rds", ckpt, k)
                         a$id_ckpt <- sprintf("%s_cad%d", basename(ckpt), k)
                    }
                    a
               })
          ex <- extra
          ex$pix_monitor <- NULL                                    # ya incorporado en pm
          if (!usar_ckpt) ex[c("ckpt", "cada_ckpt", "reanudar", "id_ckpt", "borrar_ckpt", "parar_en")] <- NULL
          args <- utils::modifyList(args, ex)
          args$progreso <- prog
          fun <- switch(modelo, ising = mcmc_ising, gmrf = mcmc_gmrf, rgb = mcmc_rgb)
          do.call(fun, args)
     }

     usar_par <- isTRUE(paralelo) && cadenas > 1 && .Platform$OS.type != "windows"
     nombre_m <- c(ising = "Ising", gmrf = "GMRF grises", rgb = "GMRF RGB")[[modelo]]

     # Estimación del tiempo (no altera el RNG de las cadenas) ----------
     t_est <- NA_real_
     if (isTRUE(progreso) && n_calibracion > 0 && n_iter > 1) {
          n_cal <- min(n_calibracion, n_iter - 1)
          t1 <- sin_rng(system.time(correr_cadena(1, n_it = 1, bu = 1, usar_ckpt = FALSE))[["elapsed"]])
          t2 <- sin_rng(system.time(correr_cadena(1, n_it = 1 + n_cal, bu = 1 + n_cal,
                                                  usar_ckpt = FALSE))[["elapsed"]])
          seg_iter <- max(t2 - t1, 1e-6) / n_cal
          t_est <- seg_iter * n_iter * (if (usar_par) 1 else cadenas)
          cli::cli_alert_info(paste0(
               nombre_m, " ", y$M, " x ", y$N, ": ", cadenas, " cadena(s) de ", n_iter,
               " iteraciones (", sprintf("%.3g", seg_iter * 1000), " ms/iter). Tiempo estimado: ",
               fmt_seg(t_est), if (usar_par) " (en paralelo)" else " (en secuencia)", "."))
     }

     # Cadenas ----------
     entorno <- environment()
     if (usar_par) {
          trabajos <- lapply(seq_len(cadenas)[-1], function(k)
               parallel::mcparallel(correr_cadena(k), mc.set.seed = FALSE, silent = TRUE))
          pids <- vapply(trabajos, function(j) j$pid, integer(1))
          recogidos <- FALSE
          on.exit(if (!recogidos) {
               tools::pskill(pids)
               suppressWarnings(parallel::mccollect(trabajos, wait = FALSE))
          }, add = TRUE)
          if (isTRUE(progreso)) {
               cli::cli_alert_info(paste0("Cadenas en paralelo (", cadenas,
                                          " procesos). La barra muestra el progreso de la cadena 1."))
               cont <- crear_contador(total = n_iter, nombre = "Cadena 1", envir = entorno)
               res1 <- correr_cadena(1, prog = cont$actualizar)
               cont$cerrar()
          } else {
               res1 <- correr_cadena(1)
          }
          resto <- parallel::mccollect(trabajos, wait = TRUE)
          recogidos <- TRUE
          resto <- resto[as.character(pids)]
          res <- c(list(res1), unname(resto))
     } else {
          res <- vector("list", cadenas)
          for (k in seq_len(cadenas)) {
               if (isTRUE(progreso)) {
                    cont <- crear_contador(total = n_iter, nombre = sprintf("Cadena %d/%d", k, cadenas),
                                           envir = entorno)
                    res[[k]] <- correr_cadena(k, prog = cont$actualizar)
                    cont$cerrar()
               } else {
                    res[[k]] <- correr_cadena(k)
               }
          }
     }
     fallos <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
     if (any(fallos))
          stop("Fallaron las cadenas: ", paste(which(fallos), collapse = ", "), ". ",
               paste(unique(vapply(res[fallos], function(r) if (is.null(r)) "NULL" else as.character(r), "")),
                     collapse = " | "), call. = FALSE)

     # Resumen ----------
     diagnosticar <- function(f) tryCatch(f(res), error = function(e) {
          warning("No se pudieron calcular los diagn\u00f3sticos: ", conditionMessage(e), call. = FALSE)
          NULL
     })
     ic <- NULL
     if (modelo == "ising") {
          pi_c <- rowMeans(sapply(res, function(f) f$pi))
          est  <- ifelse(pi_c > 0.5, 1, -1)
          de   <- sqrt(pi_c * (1 - pi_c))
          dg   <- diagnosticar(diagnosticos_ising)
          tasa <- vapply(res, `[[`, numeric(1), "tasa_acept")
          tasa <- matrix(tasa, ncol = 1, dimnames = list(paste0("cadena", seq_len(cadenas)), "beta"))
     } else if (modelo == "gmrf") {
          pi_c <- NULL
          comb <- combinar_cadenas_gmrf(res)
          est  <- comb$x_hat; de <- comb$sd_post
          dg   <- diagnosticar(diagnosticos_gmrf)
          ic   <- tryCatch(ic_pixeles_gmrf(cadenas = res, pix = pm, y = y$datos), error = function(e) NULL)
          tasa <- t(sapply(res, `[[`, "tasa_acept"))
          rownames(tasa) <- paste0("cadena", seq_len(cadenas))
     } else {
          pi_c <- NULL
          comb <- combinar_cadenas_rgb(res)
          est  <- comb$X_hat; de <- comb$sd_post
          dg   <- diagnosticar(diagnosticos_rgb)
          ic   <- tryCatch(ic_pixeles_rgb(cadenas = res, pix = pm, Y = y$datos), error = function(e) NULL)
          tasa <- t(sapply(res, `[[`, "tasa_acept"))
          rownames(tasa) <- paste0("cadena", seq_len(cadenas))
     }
     structure(list(modelo = modelo, y = y, estimacion = est, pi = pi_c, de = de,
                    cadenas = res, diagnosticos = dg, ic_pixeles = ic, tasa_acept = tasa,
                    config = list(hiper = hiper, n_iter = n_iter, burn = burn, cadenas = cadenas,
                                  semillas = semillas, inicios = inicios[seq_len(cadenas), , drop = FALSE],
                                  suavizado = if (modelo != "ising") suav,
                                  K = if (modelo == "ising") K, paralelo = usar_par, extra = extra),
                    tiempo = list(total = proc.time()[["elapsed"]] - t0,
                                  por_cadena = vapply(res, `[[`, numeric(1), "tiempo"),
                                  estimado = t_est)),
               class = "restauracion")
}

# Métodos ----------

#' @method print restauracion
#' @export
print.restauracion <- function(x, ...) {
     nombre_m <- c(ising = "Ising", gmrf = "GMRF escala de grises", rgb = "GMRF RGB")[[x$modelo]]
     cat(sprintf("Restauraci\u00f3n bayesiana (%s) de una imagen %d x %d\n", nombre_m, x$y$M, x$y$N))
     cat(sprintf("  %d cadenas x %d iteraciones (calentamiento %d) | tiempo %s\n",
                 x$config$cadenas, x$config$n_iter, x$config$burn, fmt_seg(x$tiempo$total)))
     if (x$modelo == "ising")
          cat(sprintf("  K = %d | pi_i > 0.5 en %.1f %% de los p\u00edxeles\n",
                      as.integer(x$config$K), 100 * mean(x$pi > 0.5)))
     cat("  Use summary() para par\u00e1metros y diagn\u00f3sticos, plot() para las im\u00e1genes",
         "y evaluar() para las m\u00e9tricas.\n")
     invisible(x)
}

#' Resumen de una restauración
#'
#' Tabla con media posterior, IC 95 %, ESS combinado, R-hat (punto y cota superior de
#' `coda::gelman.diag`) por parámetro, y tasas de aceptación por cadena.
#'
#' @param object Objeto `restauracion`.
#' @param ... No usado.
#' @return Objeto `summary.restauracion` (lista con `tabla` y `tasa_acept`).
#' @method summary restauracion
#' @export
summary.restauracion <- function(object, ...) {
     dg <- object$diagnosticos
     tabla <- NULL
     if (!is.null(dg)) {
          rs  <- dg$resumen; p <- rownames(rs)
          rh  <- if (is.null(dg$rhat)) matrix(NA_real_, length(p), 2, dimnames = list(p, NULL)) else dg$rhat[p, , drop = FALSE]
          tabla <- data.frame(media = rs[, "media"], de = rs[, "de"], q2.5 = rs[, "q2.5"],
                              q97.5 = rs[, "q97.5"], ess = unname(dg$ess_total[p]),
                              rhat = rh[, 1], rhat_sup = rh[, 2], row.names = p)
     }
     structure(list(modelo = object$modelo, tabla = tabla, tasa_acept = object$tasa_acept,
                    config = object$config), class = "summary.restauracion")
}

#' @method print summary.restauracion
#' @export
print.summary.restauracion <- function(x, digits = 4, ...) {
     cat(sprintf("Modelo: %s | %d cadenas | n_iter = %d | burn = %d\n",
                 x$modelo, x$config$cadenas, x$config$n_iter, x$config$burn))
     cat("\nPar\u00e1metros (post-calentamiento, cadenas combinadas; IC 95 %; R-hat de coda::gelman.diag):\n")
     if (is.null(x$tabla)) cat("  (diagn\u00f3sticos no disponibles)\n") else print(signif(x$tabla, digits))
     cat("\nTasa de aceptaci\u00f3n (post-calentamiento):\n")
     print(round(x$tasa_acept, 3))
     invisible(x)
}

#' Gráfico de una restauración
#'
#' Tres paneles: contaminada | restaurada | DE posterior por píxel (GMRF; en RGB la raíz
#' de la varianza media de los 3 canales) o mapa de `pi_i = Pr(X_i = +1 | y)` (Ising,
#' negro = `pi_i` cercano a 1). Las imágenes se recortan a \[0, 1\] solo para visualizar.
#'
#' @param x Objeto `restauracion`.
#' @param ... No usado.
#' @return `x`, invisible.
#' @method plot restauracion
#' @export
plot.restauracion <- function(x, ...) {
     op <- par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2, 0.5)); on.exit(par(op))
     M <- x$y$M; N <- x$y$N; tipo <- x$y$tipo
     panel_img(img_raster(x$y$datos, M, N, tipo), "Contaminada")
     panel_img(img_raster(x$estimacion, M, N, tipo),
               if (x$modelo == "ising") "Restaurada (pi > 0.5)" else "Restaurada (media posterior)")
     if (x$modelo == "ising") {
          panel_img(matrix(1 - x$pi, M, N), "pi_i = Pr(X_i = +1 | y)")
     } else {
          de <- if (x$modelo == "rgb") sqrt(rowMeans(x$de^2)) else x$de
          m  <- matrix(de, M, N)
          graphics::image(t(m[nrow(m):1, ]), col = hcl.colors(100, "viridis"), axes = FALSE, asp = 1,
                useRaster = TRUE)
          title(main = sprintf("DE posterior (m\u00e1x. %.3g)", max(de)), cex.main = 1)
     }
     invisible(x)
}

# Evaluación ----------

#' Evaluar una restauración frente a la imagen original
#'
#' Aparte de [contaminar()], es la única función de la interfaz que recibe la imagen
#' original; ninguna función de inferencia ([restaurar()], `mcmc_*`, [hiper_por_defecto()],
#' [inicios_por_defecto()]) la recibe. La original solo
#' sirve para evaluar el resultado ya obtenido: nunca debe usarse para elegir
#' hiperparámetros, valores iniciales, pasos, `K`, número de iteraciones ni la
#' realización del ruido.
#'
#' Binaria: proporción de píxeles recuperados y la de `y` (línea base). Grises: MSE y
#' SNR de la restaurada y de `y`. RGB: MSE y SNR global y por canal. Sin recortar.
#'
#' @param fit Objeto `restauracion`.
#' @param original Imagen original (objeto `imagen` o matriz / arreglo).
#' @return Vector (binaria, grises) o matriz (RGB) de métricas.
#' @examples
#' img <- leer_imagen(system.file("extdata", "figura_binaria.png", package = "restauraBayes"))
#' y   <- contaminar(img, nivel = 0.1, semilla = 2101)
#' fit <- restaurar(y, n_iter = 60, burn = 20, K = 5, paralelo = FALSE, progreso = FALSE)
#' evaluar(fit, img)
#' @export
evaluar <- function(fit, original) {
     stopifnot("'fit' debe ser un objeto 'restauracion'" = inherits(fit, "restauracion"))
     original <- como_imagen(original)
     if (original$M != fit$y$M || original$N != fit$y$N || original$tipo != fit$y$tipo)
          stop("La original no coincide en tama\u00f1o o tipo con la imagen restaurada.", call. = FALSE)
     switch(fit$modelo,
            ising = metricas_ising(x_hat = fit$estimacion, x0 = original$datos, y = fit$y$datos),
            gmrf  = metricas_gmrf(x_hat = fit$estimacion, x0 = original$datos, y = fit$y$datos),
            rgb   = metricas_rgb(X_hat = fit$estimacion, X0 = original$datos, Y = fit$y$datos))
}
