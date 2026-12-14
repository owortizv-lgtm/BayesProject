# Utilidades internas: generador aleatorio, valores del proyecto, barra de avance y
# validación de argumentos.

# Generador aleatorio ----------
# Fija también el tipo de generador: el resultado no depende del RNGkind() del usuario.
fijar_semilla <- function(seed) {
     set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
              sample.kind = "Rejection")
}

# Evalúa expr y deja el generador aleatorio del usuario como estaba.
conservar_rng <- function(expr) {
     tipo   <- RNGkind()
     previa <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
     on.exit({
          # sample.kind = "Rounding" avisa al restaurarse: el aviso no aporta aquí
          suppressWarnings(RNGkind(tipo[1], tipo[2], tipo[3]))
          if (is.null(previa)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", previa, envir = globalenv())
     })
     expr
}

# Valores declarados en 30_ejecutar.R ----------
config_proyecto <- list(
     ising = list(tipo = "binaria", n_iter = 12000, n_burn = 2000,
                  paso = 0.05, rango = c(0.20, 0.40)),
     gmrf  = list(tipo = "grises", n_iter = 30000, n_burn = 1000,
                  paso = c(tau = 0.5, lambda = 0.5), rango = c(0.25, 0.45)),
     rgb   = list(tipo = "rgb", n_iter = 100000, n_burn = 2000,
                  paso = c(lambda = 0.5, escala = 0.5), rango = c(0.25, 0.50)))
suavizado_gmrf <- list(tau = 1e-3, lambda = 100)     # x inicial de la cadena 3 (grises)
suavizado_rgb  <- list(omega = 0.01, lambda = 1000)  # X inicial de la cadena 3 (RGB)

# Valores iniciales de las cadenas 4, 5, ...: puntos entre los extremos a y b declarados.
# Fracciones 1/4, 3/4, 1/8, 5/8, ... (van der Corput): la cadena c no depende del número
# total de cadenas. Si un punto cae a menos del 10 % de un valor verdadero de la
# simulación (evitar), se desplaza a 1.15 veces ese valor.
entre_extremos <- function(m, a, b, log = FALSE, evitar = NULL) {
     f <- vapply(seq_len(m) + 1, function(k) {        # k = 1 daría 1/2 (cadena 2)
          v <- 0; base <- 1 / 2
          while (k > 0) { v <- v + base * (k %% 2); k <- k %/% 2; base <- base / 2 }
          v
     }, numeric(1))
     z <- if (log) exp(log(a) + f * (log(b) - log(a))) else a + f * (b - a)
     for (t in evitar) z[abs(z / t - 1) < 0.10] <- 1.15 * t
     z
}

# Barra de avance ----------
# Devuelve la función avance(t, tasa) que llama el MCMC y la función cerrar().
crear_barra <- function(cadena, n_cadenas, n_iter, n_burn) {
     cada <- max(1, n_iter %/% 100)
     fase <- function(t) if (t <= n_burn) "calentamiento" else "muestreo"
     id <- conservar_rng(cli::cli_progress_bar(
          format = paste0("Cadena ", cadena, "/", n_cadenas,
                          " | iter {cli::pb_current}/{cli::pb_total}",
                          " | {cli::pb_extra$fase}",
                          " | aceptaci\u00f3n {cli::pb_extra$tasa}",
                          " | restante {cli::pb_eta}"),
          total = n_iter, extra = list(fase = fase(1), tasa = "--"),
          clear = FALSE, .auto_close = FALSE))
     list(avance = function(t, tasa) {
               if (t %% cada != 0 && t != n_iter) return(invisible())
               txt <- if (anyNA(tasa)) "--" else paste(sprintf("%.2f", tasa), collapse = "/")
               conservar_rng(cli::cli_progress_update(
                    id = id, set = t, extra = list(fase = fase(t), tasa = txt)))
          },
          cerrar = function() conservar_rng(cli::cli_progress_done(id = id)))
}

# Avance en paralelo con PSOCK (Windows) ----------
# Cada nodo anota su última iteración en un archivo de dir_fin; la sesión principal los lee
# y dibuja una sola barra con el porcentaje de cada cadena.
archivo_avance <- function(dir_fin, cadena) file.path(dir_fin, paste0("avance", cadena))
anotar_avance <- function(cadena, n_iter, dir_fin) {
     cada <- max(1, n_iter %/% 100)
     function(t, tasa) {
          if (t %% cada != 0 && t != n_iter) return(invisible())
          # sin carpeta, la sesión principal terminó o se interrumpió: la cadena para
          if (!dir.exists(dir_fin)) error("Corrida interrumpida.")
          # un fallo al escribir solo afecta a la barra, no a la cadena
          try(suppressWarnings(writeLines(as.character(t), archivo_avance(dir_fin, cadena))),
              silent = TRUE)
          invisible()
     }
}
# Última iteración de cada cadena; si un archivo aún no se puede leer, deja el valor previo.
leer_avance <- function(dir_fin, previo) {
     for (c in seq_along(previo)) {
          t <- tryCatch(suppressWarnings(as.numeric(readLines(archivo_avance(dir_fin, c), n = 1))),
                        error = function(e) NA)
          if (length(t) == 1 && !is.na(t)) previo[c] <- max(previo[c], t)
     }
     previo
}
crear_barra_paralela <- function(n_cadenas, n_iter, dir_fin) {
     hecho <- rep(0, n_cadenas)
     txt <- function() paste(sprintf("C%d %d %%", seq_len(n_cadenas),
                                     as.integer(floor(100 * hecho / n_iter))), collapse = " | ")
     id <- conservar_rng(cli::cli_progress_bar(
          format = "Avance {cli::pb_percent} | restante {cli::pb_eta} | {cli::pb_extra$txt}",
          total = n_cadenas * n_iter, extra = list(txt = txt()), clear = FALSE,
          auto_terminate = FALSE, .auto_close = FALSE))
     list(vigilar = function() {
               hecho <<- leer_avance(dir_fin, hecho)
               conservar_rng(cli::cli_progress_update(id = id, set = sum(hecho),
                                                      extra = list(txt = txt())))
          },
          cerrar = function() conservar_rng(cli::cli_progress_done(id = id)))
}

# Aviso de cadena terminada desde un proceso bifurcado ----------
# Cada cadena deja un archivo vacío en dir_fin; el contador es el número de archivos.
# Se usa echo porque RStudio no muestra los message() de los procesos bifurcados.
avisar_fin <- function(cadena, n_cadenas, dir_fin) {
     file.create(file.path(dir_fin, paste0("cadena", cadena)))
     system2("echo", shQuote(sprintf("Cadenas terminadas: %d/%d", length(list.files(dir_fin)),
                                     n_cadenas)))
}

# Validación ----------
error <- function(...) stop(..., call. = FALSE)
es_num <- function(x, n = 1) is.numeric(x) && length(x) == n && all(is.finite(x))
validar_positivo <- function(x, nombre) {
     if (!es_num(x) || x <= 0) error("`", nombre, "` debe ser un n\u00famero mayor que 0.")
     x
}
validar_entero <- function(x, nombre, minimo) {
     if (!es_num(x) || x != round(x) || x < minimo)
          error("`", nombre, "` debe ser un entero mayor o igual que ", minimo, ".")
     x
}
# semilla >= 0; con n cadenas, la última usa semilla + n
validar_semilla <- function(x, n = 0) {
     validar_entero(x, "semilla", 0)
     if (x + n > .Machine$integer.max)
          error("`semilla` es demasiado grande: el m\u00e1ximo es ", .Machine$integer.max - n, ".")
     x
}
validar_logico <- function(x, nombre) {
     if (!is.logical(x) || length(x) != 1 || is.na(x))
          error("`", nombre, "` debe ser TRUE o FALSE.")
     x
}
# escalar s -> s I_3; matriz 3 x 3 simétrica definida positiva -> la misma matriz
validar_matriz3 <- function(S, nombre) {
     if (es_num(S)) S <- S * diag(3)
     ok <- is.matrix(S) && is.numeric(S) && all(dim(S) == 3) && all(is.finite(S)) &&
          isSymmetric(unname(S)) &&
          all(eigen(S, symmetric = TRUE, only.values = TRUE)$values > 0)
     if (!ok) error("`", nombre, "` debe ser un n\u00famero mayor que 0 o una matriz 3 x 3 ",
                    "sim\u00e9trica y definida positiva.")
     S
}
