# Funciones públicas del paquete.

# Imágenes ----------

# Objeto imagen_rb: datos = vector de longitud P (+1/-1 o intensidades) o matriz P x 3,
# con los píxeles por columnas.
nueva_imagen <- function(datos, tipo, M, N, nivel = NULL, semilla = NULL)
     structure(list(datos = datos, tipo = tipo, M = M, N = N, nivel = nivel,
                    semilla = semilla), class = "imagen_rb")

#' Leer una imagen PNG
#'
#' Lee un PNG desde una ruta local o una URL y lo deja listo para [contaminar()] o
#' [restaurar()]. Un canal alfa completamente opaco se descarta.
#'
#' @param ruta Ruta del archivo PNG o dirección `http(s)://` de descarga directa (en
#'   GitHub, la del botón *Raw*).
#' @param tipo Tipo de imagen, que determina el modelo:
#'   * `"binaria"` (por defecto): solo valores 0 y 1. El negro (0) se codifica como +1 y el
#'     blanco (1) como -1 (informe, sección 4.3).
#'   * `"grises"`: intensidades en \[0, 1\].
#'   * `"rgb"`: tres canales con intensidades en \[0, 1\].
#' @return Un objeto `imagen_rb`: una lista con `datos` (vector de longitud P = M x N, o
#'   matriz P x 3 en RGB, con los píxeles por columnas), `tipo`, `M` (filas) y `N` (columnas).
#' @seealso [como_imagen()] para partir de una matriz.
#' @examples
#' ruta <- system.file("extdata", "horse_binaria.png", package = "restaurabayes")
#' img <- leer_imagen(ruta, tipo = "binaria")
#' img
#' plot(img)
#' @export
leer_imagen <- function(ruta, tipo = c("binaria", "grises", "rgb")) {
     tipo <- match.arg(tipo)
     if (!is.character(ruta) || length(ruta) != 1 || is.na(ruta) || !nzchar(ruta))
          error("`ruta` debe ser un texto con la ruta o la URL de un archivo PNG.")
     if (grepl("^https?://", ruta)) {
          archivo <- tempfile(fileext = ".png")
          on.exit(unlink(archivo), add = TRUE)
          # mode = "wb": sin esto, Windows corrompe el PNG
          est <- tryCatch(utils::download.file(ruta, archivo, mode = "wb", quiet = TRUE),
                          error = function(e) 1L)
          if (est != 0) error("No se pudo descargar la imagen: ", ruta)
     } else {
          archivo <- ruta
          if (!file.exists(archivo)) error("No existe el archivo: ", archivo)
     }
     arr <- tryCatch(png::readPNG(archivo), error = function(e)
          error("No se pudo leer como PNG: ", ruta,
                ". Solo se admite el formato PNG (en GitHub, use el enlace Raw)."))
     como_imagen(arr, tipo = tipo)
}

#' Crear una imagen a partir de una matriz o un arreglo
#'
#' Útil para recortar una imagen o para usar datos que no vienen de un PNG. Los valores de
#' grises y RGB no se recortan a \[0, 1\]: se conservan durante toda la inferencia.
#'
#' Si los valores parecen estar en otra escala (menores que -1 o mayores que 2, como en 0-255),
#' da un aviso: los hiperparámetros por defecto suponen intensidades en \[0, 1\]. Una imagen ya
#' contaminada puede salirse un poco de \[0, 1\] sin problema.
#'
#' @param x Matriz M x N (binaria o grises) o arreglo M x N x 3 (RGB), con M y N de al
#'   menos 4.
#' @inheritParams leer_imagen
#' @return Un objeto `imagen_rb`; ver [leer_imagen()].
#' @examples
#' ruta <- system.file("extdata", "camera_grises.png", package = "restaurabayes")
#' recorte <- png::readPNG(ruta)[31:60, 51:80]
#' plot(como_imagen(recorte, tipo = "grises"))
#' @export
como_imagen <- function(x, tipo = c("binaria", "grises", "rgb")) {
     tipo <- match.arg(tipo)
     if (!is.numeric(x) || !length(dim(x)) %in% 2:3)
          error("`x` debe ser una matriz M x N o un arreglo M x N x canales.")
     n_can <- if (length(dim(x)) == 3) dim(x)[3] else 1
     if (!n_can %in% 1:4) error("La imagen debe tener entre 1 y 4 canales, y tiene ", n_can, ".")
     if (!all(is.finite(x))) error("La imagen tiene valores faltantes o no finitos.")
     if (tipo != "binaria" && (min(x) < -1 || max(x) > 2))
          warning("Las intensidades no parecen estar en [0, 1]: si la escala es 0-255, divida por 255.",
                  call. = FALSE)
     M <- dim(x)[1]; N <- dim(x)[2]
     if (M < 4 || N < 4) error("La imagen debe tener al menos 4 x 4 p\u00edxeles.")
     if (n_can %in% c(2, 4)) {                          # el último canal es alfa
          if (any(x[, , n_can] != 1)) error("La imagen tiene transparencia: gu\u00e1rdela sin canal alfa.")
          n_can <- n_can - 1
          x <- x[, , seq_len(n_can)]
     }
     if (tipo == "rgb") {
          if (n_can != 3) error("La imagen no tiene 3 canales: use tipo = \"grises\" o \"binaria\".")
          return(nueva_imagen(rgb_a_mat(x), tipo, M, N))
     }
     if (n_can == 3) {                                  # gris guardado como RGB
          if (any(x[, , 1] != x[, , 2]) || any(x[, , 1] != x[, , 3]))
               error("La imagen tiene 3 canales distintos: use tipo = \"rgb\".")
          x <- x[, , 1]
     }
     v <- as.vector(x)
     if (tipo == "binaria") {
          if (!all(v %in% c(0, 1)))
               error("La imagen no es binaria (solo 0 y 1): use tipo = \"grises\".")
          v <- ifelse(v == 0, 1, -1)                    # 0 (negro) -> +1, 1 (blanco) -> -1
     }
     nueva_imagen(v, tipo, M, N)
}

#' Métodos para imágenes
#'
#' `plot()` dibuja la imagen; `as.array()` la devuelve en el formato de [png::writePNG()]
#' (binaria: 0 negro y 1 blanco).
#'
#' @param x Objeto `imagen_rb` de [leer_imagen()], [contaminar()] o [restaurar()].
#' @param main Título. Por defecto, el tipo de imagen y el nivel de ruido.
#' @param recortar Si es `TRUE`, limita las intensidades a \[0, 1\]. Solo sirve para
#'   visualizar o guardar; `plot()` siempre lo hace y la inferencia nunca.
#' @param ... Sin uso.
#' @return `plot()` y `print()` devuelven `x` de forma invisible; `as.array()`, una matriz
#'   M x N o un arreglo M x N x 3.
#' @examples
#' ruta <- system.file("extdata", "astronaut_rgb.png", package = "restaurabayes")
#' img <- leer_imagen(ruta, tipo = "rgb")
#' plot(img)
#' png::writePNG(as.array(img), file.path(tempdir(), "copia.png"))
#' @name imagen_rb
NULL

#' @rdname imagen_rb
#' @export
as.array.imagen_rb <- function(x, recortar = TRUE, ...) {
     v <- if (x$tipo == "binaria") (1 - x$datos) / 2 else x$datos
     if (recortar) v <- pmin(pmax(v, 0), 1)
     if (x$tipo == "rgb") mat_a_rgb(v, x$M, x$N) else vec_a_img(v, x$M, x$N)
}

#' @rdname imagen_rb
#' @export
plot.imagen_rb <- function(x, main = NULL, ...) {
     if (is.null(main)) main <- titulo_imagen(x)
     dibujar(as.array(x), main)
     invisible(x)
}

#' @rdname imagen_rb
#' @export
print.imagen_rb <- function(x, ...) {
     cat(sprintf("Imagen %s de %d x %d p\u00edxeles", x$tipo, x$M, x$N))
     if (!is.null(x$nivel))
          cat(sprintf(", contaminada (nivel = %s, semilla = %s)", format(x$nivel), format(x$semilla)))
     cat("\n")
     invisible(x)
}

titulo_imagen <- function(x) {
     if (is.null(x$nivel)) paste("Imagen", x$tipo)
     else sprintf("Contaminada (nivel = %s)", format(x$nivel))
}
dibujar <- function(arr, main) {
     M <- dim(arr)[1]; N <- dim(arr)[2]
     plot(NA, xlim = c(0, N), ylim = c(0, M), asp = 1, axes = FALSE, xlab = "", ylab = "",
          xaxs = "i", yaxs = "i", main = main)
     graphics::rasterImage(grDevices::as.raster(arr), 0, 0, N, M, interpolate = FALSE)
}

#' Contaminar una imagen con ruido
#'
#' Genera una sola realización del ruido con una semilla declarada. El resultado no guarda
#' la imagen original, así que [restaurar()] no tiene acceso a ella. Sí guarda `nivel` y
#' `semilla`, solo como registro: los muestreadores reciben únicamente los datos observados
#' (`y$datos`). Si la imagen original tiene intensidades fuera de \[0, 1\], da un aviso.
#'
#' @param img Imagen original: objeto `imagen_rb` de [leer_imagen()].
#' @param nivel Nivel de ruido. En imágenes binarias es rho_0, la probabilidad de que un
#'   píxel cambie de estado, en (0, 1/2). En grises y RGB es sigma_0, la desviación estándar
#'   del ruido gaussiano (en RGB, independiente por canal). Por defecto, 0.10. El proyecto
#'   usó 0.05, 0.10 y 0.20. Ver el mecanismo de contaminación en el informe, sección 4.3.
#' @param semilla Entero que fija el ruido. No tiene valor por defecto: hay que declararla
#'   de antemano y no probar varias. Conviene que no coincida con las semillas de las cadenas
#'   (1, 2 y 3 por defecto); [restaurar()] avisa si ocurre. El proyecto usó, para 0.05, 0.10 y 0.20, las semillas
#'   2051, 2101 y 2201 (binaria); 3051, 3101 y 3201 (grises); 4051, 4101 y 4201 (RGB).
#' @return Un objeto `imagen_rb` con la imagen contaminada, sin recortar a \[0, 1\].
#' @examples
#' ruta <- system.file("extdata", "horse_binaria.png", package = "restaurabayes")
#' img <- leer_imagen(ruta, tipo = "binaria")
#' y <- contaminar(img, nivel = 0.10, semilla = 2101)
#' plot(y)
#' @export
contaminar <- function(img, nivel = 0.10, semilla) {
     validar_imagen(img, "img")
     if (missing(semilla)) error("Falta `semilla`: decl\u00e1rela para que el ruido sea reproducible.")
     validar_semilla(semilla)
     validar_positivo(nivel, "nivel")
     if (img$tipo == "binaria" && nivel >= 0.5)
          error("En im\u00e1genes binarias `nivel` (rho) debe estar entre 0 y 1/2.")
     if (!is.null(img$nivel)) error("La imagen ya est\u00e1 contaminada: parta de la original.")
     if (img$tipo != "binaria" && (min(img$datos) < 0 || max(img$datos) > 1))
          warning("La imagen original tiene intensidades fuera de [0, 1]: revise su escala.",
                  call. = FALSE)
     f <- switch(img$tipo, binaria = contaminar_ising, grises = contaminar_gmrf,
                 rgb = contaminar_rgb)
     nueva_imagen(conservar_rng(f(img$datos, nivel, semilla)), img$tipo, img$M, img$N,
                  nivel = nivel, semilla = semilla)
}

# Hiperparámetros ----------

#' Hiperparámetros del modelo de Ising
#'
#' Previas `beta ~ G(a_beta, b_beta)` y `rho ~ Beta(a_rho, b_rho)` truncada en (0, 1/2)
#' (informe, sección 5.1 y apéndice A). Los valores por defecto son los
#' del proyecto.
#'
#' @param a_beta,b_beta Forma y tasa de la Gamma de beta, la dependencia espacial (valores
#'   grandes favorecen vecinos iguales). Por defecto, 2 y 2. Ver la condicional de beta en el
#'   apéndice A del informe.
#' @param a_rho,b_rho Parámetros de la Beta truncada de rho, la probabilidad de que el ruido
#'   cambie un píxel. Por defecto, 1 y 1 (uniforme en (0, 1/2)). Ver la condicional de
#'   rho en el apéndice A del informe.
#' @return Un objeto `hiper_rb` para el argumento `hiper` de [restaurar()].
#' @references
#' Besag, J. (1974). Spatial interaction and the statistical analysis of lattice systems.
#' *Journal of the Royal Statistical Society: Series B*, 36(2), 192-236.
#' @examples
#' hiper_ising(a_beta = 4, b_beta = 8)
#' @export
hiper_ising <- function(a_beta = 2, b_beta = 2, a_rho = 1, b_rho = 1) {
     nuevo_hiper("ising", list(
          a_b = validar_positivo(a_beta, "a_beta"), b_b = validar_positivo(b_beta, "b_beta"),
          a_r = validar_positivo(a_rho, "a_rho"), b_r = validar_positivo(b_rho, "b_rho")),
          c("a_beta", "b_beta", "a_rho", "b_rho"))
}

#' Hiperparámetros del GMRF en escala de grises
#'
#' Previas `sigma2 ~ IG(a_sigma, b_sigma)`, `mu ~ N(m_mu, s2_mu)`, `tau ~ G(a_tau, b_tau)` y
#' `lambda ~ G(a_lambda, b_lambda)` (informe, sección 6.1 y apéndice B). Los valores por
#' defecto son los del proyecto.
#'
#' @param a_sigma,b_sigma Forma y escala de la Gamma Inversa de sigma2, la varianza del
#'   ruido. Por defecto, 1 y 0.01. Ver la condicional de sigma^2 en el apéndice B del
#'   informe.
#' @param m_mu,s2_mu Media y varianza de la Normal de mu, la intensidad de referencia. Por
#'   defecto, 0.5 y 1. Ver la condicional de mu en el apéndice B del informe.
#' @param a_tau,b_tau Forma y tasa de la Gamma de tau, la concentración alrededor de mu. Por
#'   defecto, 1 y 0.1. Ver la condicional de tau en el apéndice B del informe.
#' @param a_lambda,b_lambda Forma y tasa de la Gamma de lambda, la suavidad espacial. Por
#'   defecto, 1 y 0.01. Ver la condicional de lambda en el apéndice B del informe.
#' @return Un objeto `hiper_rb` para el argumento `hiper` de [restaurar()].
#' @references
#' Rue, H. y Held, L. (2005). *Gaussian Markov random fields: Theory and applications*.
#' Chapman & Hall/CRC.
#' @examples
#' hiper_gmrf(a_lambda = 2, b_lambda = 0.02)
#' @export
hiper_gmrf <- function(a_sigma = 1, b_sigma = 0.01, m_mu = 0.5, s2_mu = 1,
                       a_tau = 1, b_tau = 0.1, a_lambda = 1, b_lambda = 0.01) {
     if (!es_num(m_mu)) error("`m_mu` debe ser un n\u00famero.")
     nuevo_hiper("gmrf", list(
          a_s = validar_positivo(a_sigma, "a_sigma"), b_s = validar_positivo(b_sigma, "b_sigma"),
          m_mu = m_mu, s2_mu = validar_positivo(s2_mu, "s2_mu"),
          a_t = validar_positivo(a_tau, "a_tau"), b_t = validar_positivo(b_tau, "b_tau"),
          a_l = validar_positivo(a_lambda, "a_lambda"), b_l = validar_positivo(b_lambda, "b_lambda")),
          c("a_sigma", "b_sigma", "m_mu", "s2_mu", "a_tau", "b_tau", "a_lambda", "b_lambda"))
}

#' Hiperparámetros del GMRF multivariado (RGB)
#'
#' Previas `Sigma ~ IW_3(nu_sigma, S_sigma)`, `mu ~ N_3(m_mu, V_mu)`,
#' `Omega ~ W_3(nu_omega, S_omega)` y `lambda ~ G(a_lambda, b_lambda)` (informe, sección 7.1
#' y apéndice C). Los valores por defecto son los del proyecto.
#'
#' Parametrización: la media de `W_3(nu, S)` es `nu S` y la de `IW_3(nu, S)` es
#' `S / (nu - 4)` si `nu > 4`.
#'
#' @param nu_sigma,S_sigma Grados de libertad (mayores que 2) y matriz de escala de la Wishart
#'   Inversa de Sigma, la covarianza del ruido entre canales. Por defecto, 5 y `0.005 I_3`. Ver
#'   la condicional de Sigma en el apéndice C del informe.
#' @param m_mu,V_mu Media (vector de 3, o un número para los tres canales) y covarianza de la
#'   Normal de mu, las intensidades de referencia. Por defecto, 0.5 en cada canal e `I_3`.
#'   Ver la condicional de mu en el apéndice C del informe.
#' @param nu_omega,S_omega Grados de libertad (mayores que 2) y matriz de escala de la Wishart
#'   de Omega, la precisión entre canales. Por defecto, 4 e `I_3`. Ver la condicional de
#'   Omega en el apéndice C del informe.
#' @param a_lambda,b_lambda Forma y tasa de la Gamma de lambda, la suavidad espacial relativa a
#'   Omega. Por defecto, 1 y 1e-4. Ver la condicional de lambda en el apéndice C del informe.
#'
#'   Cada matriz puede darse como matriz 3 x 3 simétrica definida positiva o como un número
#'   `s`, que equivale a `s I_3`.
#' @return Un objeto `hiper_rb` para el argumento `hiper` de [restaurar()].
#' @references
#' Rue, H. y Held, L. (2005). *Gaussian Markov random fields: Theory and applications*.
#' Chapman & Hall/CRC.
#' @examples
#' hiper_rgb(nu_sigma = 6, S_sigma = 0.01)
#' @export
hiper_rgb <- function(nu_sigma = 5, S_sigma = 0.005, m_mu = 0.5, V_mu = 1,
                      nu_omega = 4, S_omega = 1, a_lambda = 1, b_lambda = 1e-4) {
     if (es_num(m_mu)) m_mu <- rep(m_mu, 3)
     if (!es_num(m_mu, 3)) error("`m_mu` debe ser un n\u00famero o un vector de 3 n\u00fameros.")
     for (p in c("nu_sigma", "nu_omega"))
          if (!es_num(get(p)) || get(p) <= 2) error("`", p, "` debe ser mayor que 2.")
     nuevo_hiper("rgb", list(
          nu_e = nu_sigma, S_e = validar_matriz3(S_sigma, "S_sigma"),
          m_mu = m_mu, V_mu = validar_matriz3(V_mu, "V_mu"),
          nu_om = nu_omega, S_om = validar_matriz3(S_omega, "S_omega"),
          a_l = validar_positivo(a_lambda, "a_lambda"), b_l = validar_positivo(b_lambda, "b_lambda")),
          c("nu_sigma", "S_sigma", "m_mu", "V_mu", "nu_omega", "S_omega", "a_lambda", "b_lambda"))
}

# valores: lista con los nombres que usan los muestreadores; publicos: nombres de la API
nuevo_hiper <- function(modelo, valores, publicos)
     structure(list(modelo = modelo, valores = valores, publicos = publicos), class = "hiper_rb")

#' @export
print.hiper_rb <- function(x, ...) {
     cat("Hiperpar\u00e1metros del modelo ", x$modelo, ":\n", sep = "")
     for (k in seq_along(x$valores)) {
          v <- x$valores[[k]]
          if (is.matrix(v) && identical(v, v[1] * diag(3))) v <- paste(format(v[1]), "* I_3")
          cat("  ", x$publicos[k], " = ", paste(format(v), collapse = ", "), "\n", sep = "")
     }
     invisible(x)
}

# Control del MCMC ----------

#' Parámetros de ejecución del MCMC
#'
#' @param n_iter Iteraciones por cadena, incluido el calentamiento. `NULL` (por defecto) usa el
#'   valor del proyecto: 12000 (Ising), 30000 (grises) y 100000 (RGB). En RGB con ruido
#'   sigma_0 = 0.20 el proyecto necesitó 300000 para cumplir su criterio de convergencia. Estos
#'   valores no garantizan que se cumpla: en grises con sigma_0 = 0.05, el tamaño efectivo de
#'   sigma2 fue 394.6, menos de los 400 exigidos. Si `print()` dice que no se cumple, aumente
#'   `n_iter`.
#' @param n_burn Iteraciones de calentamiento, que se descartan. `NULL` (por defecto) usa el
#'   valor del proyecto (2000 en Ising, 1000 en grises y 2000 en RGB) o la mitad de `n_iter` si
#'   es menor. Los pasos se calibran en lotes de 50 iteraciones de calentamiento: con
#'   `n_burn < 50` no hay calibración y se usa `paso_ini` en toda la corrida.
#' @param n_thin Adelgazamiento: se guarda una de cada `n_thin` iteraciones de las cadenas de
#'   parámetros. Por defecto, 1. Solo afecta a `cadenas`; los resúmenes por píxel y los
#'   diagnósticos usan todas las iteraciones posteriores al calentamiento.
#' @param n_cadenas Número de cadenas. Por defecto, 3. Con una sola no hay R-hat.
#' @param K Solo Ising: barridos de Gibbs de la imagen auxiliar en el algoritmo de intercambio.
#'   Por defecto, 300. El intercambio es aproximado para todo K finito; en el piloto del
#'   proyecto K = 10, 30 y 100 no cumplieron el criterio declarado. El tiempo crece casi en
#'   proporción a K. Ver el informe, sección 5.3 y apéndice A.
#' @param paralelo Si es `TRUE`, corre las cadenas a la vez (procesos bifurcados en Linux y macOS,
#'   clúster PSOCK en Windows). Por defecto, `FALSE`. El resultado es idéntico en ambos casos,
#'   pero cada proceso ocupa memoria. En macOS los procesos bifurcados (`fork`) pueden ser
#'   inestables dentro de RStudio: si falla, use la terminal o `paralelo = FALSE`.
#' @param n_nucleos Máximo de procesos si `paralelo = TRUE`. `NULL` (por defecto) usa los núcleos
#'   detectados menos uno, sin pasar de `n_cadenas`.
#' @param paso_ini Desviación estándar inicial de las propuestas de Metropolis-Hastings. `NULL`
#'   (por defecto) usa los valores del proyecto: 0.05 para beta (Ising), `c(tau = 0.5,
#'   lambda = 0.5)` en escala logarítmica (grises) y `c(lambda = 0.5, escala = 0.5)` (RGB). Un
#'   solo número se aplica a las dos propuestas.
#' @param rango_acept Rango objetivo de la tasa de aceptación, `c(mínimo, máximo)`. Si un lote de
#'   50 iteraciones del calentamiento queda fuera, el paso se ajusta hacia el centro del rango;
#'   después del calentamiento queda fijo. `NULL` (por defecto) usa `c(0.20, 0.40)` en Ising,
#'   `c(0.25, 0.45)` en grises y `c(0.25, 0.50)` en RGB.
#' @return Un objeto `control_rb` para el argumento `control` de [restaurar()].
#' @references
#' Møller, J., Pettitt, A. N., Reeves, R. y Berthelsen, K. K. (2006). An efficient Markov chain
#' Monte Carlo method for distributions with intractable normalising constants. *Biometrika*,
#' 93(2), 451-458.
#'
#' Murray, I., Ghahramani, Z. y MacKay, D. J. C. (2006). MCMC for doubly-intractable
#' distributions. *Proceedings of UAI 2006*, 359-366.
#'
#' Liang, F. (2010). A double Metropolis-Hastings sampler for spatial models with intractable
#' normalizing constants. *Journal of Statistical Computation and Simulation*, 80(9),
#' 1007-1022.
#' @examples
#' # corrida corta de prueba (no sirve para inferencia)
#' control_mcmc(n_iter = 200, n_burn = 100, K = 20)
#' @export
control_mcmc <- function(n_iter = NULL, n_burn = NULL, n_thin = 1, n_cadenas = 3, K = 300,
                         paralelo = FALSE, n_nucleos = NULL, paso_ini = NULL,
                         rango_acept = NULL) {
     if (!is.null(n_iter)) validar_entero(n_iter, "n_iter", 2)
     if (!is.null(n_burn)) validar_entero(n_burn, "n_burn", 0)
     if (!is.null(n_iter) && !is.null(n_burn) && n_burn >= n_iter)
          error("`n_burn` debe ser menor que `n_iter`.")
     validar_entero(n_thin, "n_thin", 1)
     validar_entero(n_cadenas, "n_cadenas", 1)
     validar_entero(K, "K", 1)
     validar_logico(paralelo, "paralelo")
     if (!is.null(n_nucleos)) validar_entero(n_nucleos, "n_nucleos", 1)
     if (!is.null(paso_ini) &&
         (!is.numeric(paso_ini) || !length(paso_ini) %in% 1:2 || !all(is.finite(paso_ini)) ||
          any(paso_ini <= 0)))
          error("`paso_ini` debe tener uno o dos n\u00fameros mayores que 0.")
     if (!is.null(rango_acept) &&
         (!es_num(rango_acept, 2) || rango_acept[1] <= 0 || rango_acept[2] >= 1 ||
          rango_acept[1] >= rango_acept[2]))
          error("`rango_acept` debe ser c(m\u00ednimo, m\u00e1ximo), con 0 < m\u00ednimo < m\u00e1ximo < 1.")
     structure(list(n_iter = n_iter, n_burn = n_burn, n_thin = n_thin, n_cadenas = n_cadenas,
                    K = K, paralelo = paralelo, n_nucleos = n_nucleos, paso_ini = paso_ini,
                    rango_acept = rango_acept), class = "control_rb")
}

# Completa los valores NULL de control según el modelo.
resolver_control <- function(control, modelo) {
     cf <- config_proyecto[[modelo]]
     n_iter <- if (is.null(control$n_iter)) cf$n_iter else control$n_iter
     n_burn <- if (is.null(control$n_burn)) min(cf$n_burn, n_iter %/% 2) else control$n_burn
     if (n_burn >= n_iter) error("`n_burn` debe ser menor que `n_iter` (", n_iter, ").")
     if (control$n_thin > n_iter - n_burn)
          error("`n_thin` supera las iteraciones posteriores al calentamiento.")
     paso <- cf$paso
     if (!is.null(control$paso_ini)) {
          p <- control$paso_ini
          if (length(p) > length(paso)) error("En el modelo de Ising `paso_ini` es un solo n\u00famero.")
          if (length(p) == 2 && !is.null(names(p))) {
               if (!setequal(names(p), names(paso)))
                    error("Los nombres de `paso_ini` deben ser: ",
                          paste(names(paso), collapse = ", "), ".")
               p <- p[names(paso)]
          }
          paso[] <- p
     }
     rango <- if (is.null(control$rango_acept)) cf$rango else control$rango_acept
     control[c("n_iter", "n_burn")] <- list(n_iter, n_burn)
     control$paso_ini <- paso
     control$rango_acept <- rango
     # round(): (0.20 + 0.40) / 2 no es exactamente 0.30, el centro del código original
     control$centro_acept <- round(mean(rango), 10)
     control
}

#' @export
print.control_rb <- function(x, ...) {
     cat("Control del MCMC:\n")
     for (p in names(x))
          cat("  ", p, " = ", if (is.null(x[[p]])) "seg\u00fan el modelo"
              else paste(format(x[[p]]), collapse = ", "), "\n", sep = "")
     invisible(x)
}

# Valores iniciales ----------

#' Valores iniciales de las cadenas
#'
#' Devuelve los valores iniciales que usa [restaurar()] por defecto, con una fila por cadena.
#' Sirve para verlos o modificarlos antes de pasarlos en `iniciales`. Están dispersos, son
#' los que declaró el proyecto y no dependen de la imagen original ni del nivel de ruido.
#'
#' Desde la cuarta cadena se toman puntos intermedios entre los extremos declarados, evitando
#' los valores verdaderos de las simulaciones del proyecto.
#'
#' @param modelo `"ising"`, `"gmrf"` (escala de grises) o `"rgb"`.
#' @param n_cadenas Número de cadenas. Por defecto, 3.
#' @return Un `data.frame`. En Ising, columnas `beta0` y `rho_ini`; la imagen siempre arranca en
#'   `y`. En grises, `sigma2`, `tau`, `lambda` y `mu`; en RGB, `sigma` y `omega` (múltiplos de
#'   la identidad para Sigma y Omega), `lambda` y `mu`. En estos dos modelos, `x_ini` indica si
#'   la imagen arranca en `"y"` o en un `"suavizado"` de `y`, y `sd_x` es la desviación estándar
#'   del ruido que se le suma.
#' @details En Ising la cadena 1 usa `rho_ini = 0.06`. El proyecto usó 0.05 en los escenarios con
#'   rho_0 = 0.10 y 0.20; para repetir exactamente esas dos corridas hay que cambiar ese valor.
#' @examples
#' ini <- valores_iniciales("ising")
#' ini$beta0[1] <- 0.4
#' ini
#' @export
valores_iniciales <- function(modelo = c("ising", "gmrf", "rgb"), n_cadenas = 3) {
     modelo <- match.arg(modelo)
     validar_entero(n_cadenas, "n_cadenas", 1)
     m  <- max(0, n_cadenas - 3)
     s0 <- c(0.05, 0.10, 0.20)                          # valores verdaderos que se evitan
     tab <- if (modelo == "ising") {
          data.frame(beta0   = c(0.3, 0.8, 1.2, entre_extremos(m, 0.3, 1.2)),
                     rho_ini = c(0.06, 0.25, 0.45, entre_extremos(m, 0.06, 0.45, evitar = s0)))
     } else {
          var_ini <- c(0.002, 0.02, 0.2,
                       entre_extremos(m, 0.002, 0.2, log = TRUE, evitar = s0^2))
          mu   <- c(0.2, 0.5, 0.8, entre_extremos(m, 0.2, 0.8))
          tipo <- rep_len(1:3, 3 + m)                   # y | y + ruido | suavizado de y
          x    <- data.frame(x_ini = c("y", "y", "suavizado")[tipo], sd_x = c(0, 0.1, 0)[tipo])
          if (modelo == "gmrf")
               data.frame(sigma2 = var_ini, tau = c(0.1, 1, 10, entre_extremos(m, 0.1, 10, log = TRUE)),
                          lambda = c(10, 100, 1000, entre_extremos(m, 10, 1000, log = TRUE)), mu = mu, x)
          else
               data.frame(sigma = var_ini, omega = c(0.01, 0.1, 1, entre_extremos(m, 0.01, 1, log = TRUE)),
                          lambda = c(100, 1e3, 1e4, entre_extremos(m, 100, 1e4, log = TRUE)), mu = mu, x)
     }
     tab[seq_len(n_cadenas), , drop = FALSE]
}

validar_iniciales <- function(ini, modelo, n_cadenas) {
     base <- valores_iniciales(modelo, n_cadenas)
     if (is.null(ini)) return(base)
     if (!is.data.frame(ini) || nrow(ini) != n_cadenas || !all(names(base) %in% names(ini)))
          error("`iniciales` debe ser un data.frame con una fila por cadena (", n_cadenas,
                ") y las columnas ", paste(names(base), collapse = ", "),
                ". Parta de valores_iniciales(\"", modelo, "\", ", n_cadenas, ").")
     ini <- ini[names(base)]
     num <- setdiff(names(base), "x_ini")
     if (!all(vapply(ini[num], function(v) is.numeric(v) && all(is.finite(v)), logical(1))))
          error("Los valores de `iniciales` deben ser n\u00fameros finitos.")
     if (any(unlist(ini[setdiff(num, c("mu", "sd_x"))]) <= 0) || any(ini$sd_x < 0))
          error("En `iniciales`, los par\u00e1metros de escala deben ser mayores que 0 y `sd_x` no puede ser negativo.")
     if (modelo == "ising" && any(ini$rho_ini >= 0.5))
          error("En `iniciales`, `rho_ini` debe estar entre 0 y 1/2.")
     if (modelo != "ising") {
          ini$x_ini <- as.character(ini$x_ini)          # correr_cadena() compara con texto, no factor
          if (!all(ini$x_ini %in% c("y", "suavizado")))
               error("En `iniciales`, `x_ini` debe ser \"y\" o \"suavizado\".")
     }
     ini
}

# Restauración ----------
validar_imagen <- function(x, nombre) {
     if (!inherits(x, "imagen_rb"))
          error("`", nombre, "` debe ser una imagen de leer_imagen(), como_imagen() o contaminar().")
     invisible(x)
}

# Corre una cadena. Función de nivel superior: los nodos PSOCK la reciben por referencia al
# paquete. tarea: cadena, seed e ini; comun: lo que comparten todas las cadenas.
correr_cadena <- function(tarea, comun) {
     ct <- comun$control; y <- comun$y; g <- comun$g; ini <- tarea$ini
     avance <- NULL
     if (comun$aviso == "barra") {
          barra  <- crear_barra(tarea$cadena, ct$n_cadenas, ct$n_iter, ct$n_burn)
          avance <- barra$avance
          on.exit(barra$cerrar(), add = TRUE)
     }
     if (comun$aviso == "archivo")
          avance <- anotar_avance(tarea$cadena, ct$n_iter, comun$dir_fin)
     args <- list(g = g, n_iter = ct$n_iter, burn = ct$n_burn, seed = tarea$seed,
                  rango = ct$rango_acept, centro = ct$centro_acept, progreso = avance)
     suavizar <- identical(ini$x_ini, "suavizado")      # X inicial calculada solo con y
     f <- switch(comun$modelo,
          ising = do.call(mcmc_ising, c(list(y = y, K = ct$K, delta = ct$paso_ini,
                                             beta0 = ini$beta0, rho_ini = ini$rho_ini),
                                        comun$hiper, args)),
          gmrf = {
               x <- if (suavizar)
                    media_condicional_gmrf(y = y, g = g, sigma2 = var(y), mu = mean(y),
                                           tau = suavizado_gmrf$tau, lambda = suavizado_gmrf$lambda)
               do.call(mcmc_gmrf, c(list(
                    y = y, hiper = comun$hiper, paso_ini = ct$paso_ini, pix_monitor = comun$pix$k,
                    ini = list(sigma2 = ini$sigma2, tau = ini$tau, lambda = ini$lambda,
                               mu = ini$mu, x = x, sd_x = ini$sd_x)), args))
          },
          rgb = {
               X <- if (suavizar)
                    media_condicional_rgb(Y = y, g = g, Sigma = cov(y),
                                          Omega = suavizado_rgb$omega * diag(3),
                                          mu = colMeans(y), lambda = suavizado_rgb$lambda)
               do.call(mcmc_rgb, c(list(
                    Y = y, hiper = comun$hiper, paso_ini = ct$paso_ini, pix_monitor = comun$pix$k,
                    ini = list(Sigma = ini$sigma * diag(3), Omega = ini$omega * diag(3),
                               mu = rep(ini$mu, 3), lambda = ini$lambda, X = X,
                               sd_x = ini$sd_x)), args))
          })
     if (comun$aviso == "contador")
          avisar_fin(tarea$cadena, ct$n_cadenas, comun$dir_fin)
     f
}

# Número de procesos. R CMD check permite 2 como máximo.
contar_nucleos <- function(control) {
     if (!control$paralelo) return(1)
     n <- control$n_nucleos
     if (is.null(n)) {
          n <- parallel::detectCores()
          n <- if (is.na(n)) 1 else max(1, n - 1)
     }
     lim <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
     if (nzchar(lim) && lim != "false") n <- min(n, 2)
     min(n, control$n_cadenas)
}

#' Restaurar una imagen contaminada
#'
#' Ajusta por MCMC el modelo que corresponde al tipo de imagen y devuelve la imagen restaurada
#' con su incertidumbre. La imagen original no interviene: ni en los valores iniciales ni en los
#' hiperparámetros. El nivel de ruido tampoco: el modelo lo estima. El objeto `y` guarda el nivel y
#' la semilla de [contaminar()] como registro, pero los muestreadores solo reciben `y$datos`.
#'
#' @section Modelos:
#' * **`"ising"`** (binaria): Gibbs por tablero de ajedrez para la imagen, Beta truncada para rho
#'   e intercambio aproximado con `K` barridos para beta (Møller et al., 2006; Murray et al.,
#'   2006; Liang, 2010).
#' * **`"gmrf"`** (grises): campo gaussiano de Markov con precisión `tau I + lambda L`; Gibbs para
#'   la imagen, sigma2 y mu, y Metropolis-Hastings para tau y lambda con Cholesky disperso (Rue y
#'   Held, 2005).
#' * **`"rgb"`**: campo multivariado con precisión `(I + lambda L) x Omega` (producto de
#'   Kronecker); Gibbs para la imagen, Sigma, mu y Omega, Metropolis-Hastings para lambda y un
#'   movimiento de escala conjunto de lambda y Omega (Liu y Sabatti, 2000).
#'
#' @section Tiempo:
#' Con los valores por defecto una imagen de 128 x 128 tarda horas. Para probar, use una corrida
#' corta como `control_mcmc(n_iter = 200, n_burn = 100, K = 20)`, que no sirve para inferencia. El
#' `README` del paquete da tiempos aproximados.
#'
#' @section Reproducibilidad:
#' En la misma máquina el resultado es idéntico con la misma semilla, en secuencial o en paralelo.
#' Entre sistemas operativos puede diferir en los últimos decimales. El estado del generador
#' aleatorio del usuario no cambia.
#'
#' @param y Imagen contaminada: objeto `imagen_rb` de [contaminar()], [leer_imagen()] o
#'   [como_imagen()]. No se recorta a \[0, 1\].
#' @param modelo `"ising"`, `"gmrf"` o `"rgb"`. `NULL` (por defecto) lo elige según el tipo de `y`.
#' @param hiper Hiperparámetros: [hiper_ising()], [hiper_gmrf()] o [hiper_rgb()]. `NULL` (por
#'   defecto) usa los del proyecto para el modelo.
#' @param control Parámetros de ejecución: [control_mcmc()].
#' @param iniciales Valores iniciales, con una fila por cadena. `NULL` (por defecto) usa
#'   [valores_iniciales()].
#' @param semilla Entero mayor o igual que 0. La cadena c usa la semilla `semilla + c`; con 0 (por
#'   defecto) son 1, 2 y 3, las del proyecto. Si alguna coincide con la semilla del ruido de `y`, da
#'   un aviso, porque la cadena repetiría los números aleatorios del ruido; las semillas no cambian.
#' @param progreso Si es `TRUE` (por defecto) muestra el avance: una barra por cadena. En
#'   paralelo, en Windows muestra una sola barra con el porcentaje de cada cadena, y en Linux y
#'   macOS un contador de cadenas terminadas. No cambia los resultados.
#' @return Un objeto `restauracion`, una lista con:
#'   * `modelo`, `y` y `restaurada`: el modelo, la imagen observada y la restaurada (`imagen_rb`).
#'   * `cadenas`: `coda::mcmc.list` con los parámetros, sin calentamiento y con el adelgazamiento
#'     pedido. En RGB, `s`, `w` y `lw` seguidos de dos índices son los elementos de Sigma, Omega y
#'     `lambda * Omega`.
#'   * Ising: `pi`, la probabilidad posterior de que cada píxel sea negro; `de_pi`, la desviación
#'     estándar posterior del indicador "el píxel es negro", `sqrt(pi (1 - pi))` (no es el error de
#'     estimación de `pi`); y `x_hat` (+1 si `pi > 0.5`, -1 si no).
#'   * Grises y RGB: `x_hat` y `sd_post`, media y desviación estándar posteriores por píxel, y
#'     `pix_monitor`, intervalos del 95 % de 12 píxeles fijados por posición.
#'   * `diagnosticos`: resumen posterior, tamaño efectivo, R-hat y Geweke (`NULL` si la corrida es
#'     demasiado corta para calcularlos).
#'   * `tasa_acept`, `paso_final` y, en grises y RGB, `fallos_chol` (propuestas rechazadas porque
#'     falló la factorización de Cholesky), por cadena.
#'   * `config`, `tiempo` (segundos por cadena) y `sesion` (versiones y sistema operativo).
#' @references
#' Besag, J. (1974). Spatial interaction and the statistical analysis of lattice systems.
#' *Journal of the Royal Statistical Society: Series B*, 36(2), 192-236.
#'
#' Liang, F. (2010). A double Metropolis-Hastings sampler for spatial models with intractable
#' normalizing constants. *Journal of Statistical Computation and Simulation*, 80(9), 1007-1022.
#'
#' Liu, J. S. y Sabatti, C. (2000). Generalised Gibbs sampler and multigrid Monte Carlo for
#' Bayesian computation. *Biometrika*, 87(2), 353-369.
#'
#' Møller, J., Pettitt, A. N., Reeves, R. y Berthelsen, K. K. (2006). An efficient Markov chain
#' Monte Carlo method for distributions with intractable normalising constants. *Biometrika*,
#' 93(2), 451-458.
#'
#' Murray, I., Ghahramani, Z. y MacKay, D. J. C. (2006). MCMC for doubly-intractable
#' distributions. *Proceedings of UAI 2006*, 359-366.
#'
#' Rue, H. y Held, L. (2005). *Gaussian Markov random fields: Theory and applications*. Chapman &
#' Hall/CRC.
#'
#' Sosa, J. *The Bayesian Way*.
#' @seealso [evaluar()], [plot.restauracion()]
#' @examples
#' # recorte de 24 x 24 y pocas iteraciones, solo para ilustrar
#' ruta <- system.file("extdata", "horse_binaria.png", package = "restaurabayes")
#' img <- como_imagen(png::readPNG(ruta)[9:32, 97:120], tipo = "binaria")
#' y <- contaminar(img, nivel = 0.10, semilla = 2101)
#' fit <- restaurar(y, control = control_mcmc(n_iter = 300, n_burn = 100, K = 10),
#'                  progreso = FALSE)
#' fit
#' plot(fit)
#' evaluar(fit, original = img)
#' @export
restaurar <- function(y, modelo = NULL, hiper = NULL, control = control_mcmc(),
                      iniciales = NULL, semilla = 0, progreso = TRUE) {
     restaurar_interno(y, modelo, hiper, control, iniciales, semilla, progreso)
}

# psock = TRUE fuerza en cualquier sistema el camino paralelo de Windows (pruebas).
restaurar_interno <- function(y, modelo, hiper, control, iniciales, semilla, progreso,
                              psock = .Platform$OS.type == "windows") {
     validar_imagen(y, "y")
     del_tipo <- names(which(vapply(config_proyecto, `[[`, "", "tipo") == y$tipo))
     if (is.null(modelo)) modelo <- del_tipo
     if (!is.character(modelo) || length(modelo) != 1 || !modelo %in% names(config_proyecto))
          error("`modelo` debe ser \"ising\", \"gmrf\" o \"rgb\".")
     if (modelo != del_tipo)
          error("El modelo \"", modelo, "\" no sirve para una imagen ", y$tipo,
                ": use \"", del_tipo, "\".")
     if (is.null(hiper))
          hiper <- switch(modelo, ising = hiper_ising(), gmrf = hiper_gmrf(), rgb = hiper_rgb())
     if (!inherits(hiper, "hiper_rb") || hiper$modelo != modelo)
          error("`hiper` debe venir de hiper_", modelo, "().")
     if (!inherits(control, "control_rb")) error("`control` debe venir de control_mcmc().")
     validar_semilla(semilla, control$n_cadenas)
     validar_logico(progreso, "progreso")
     control   <- resolver_control(control, modelo)
     n_cad     <- control$n_cadenas
     iniciales <- validar_iniciales(iniciales, modelo, n_cad)
     if (modelo == "gmrf" && var(y$datos) == 0) error("La imagen es constante: no hay nada que restaurar.")
     if (modelo == "rgb" && rcond(cov(y$datos)) < 1e-12)
          error("Los canales de la imagen son constantes o combinaci\u00f3n lineal exacta o casi exacta entre s\u00ed: ",
                "si es una imagen gris guardada como RGB, use tipo = \"grises\".")

     n_nuc <- contar_nucleos(control)
     aviso <- if (!progreso) "ninguno" else if (n_nuc <= 1) "barra"
              else if (psock) "archivo" else "contador"
     seeds <- as.integer(semilla + seq_len(n_cad))
     # solo avisa: no cambia las semillas
     if (!is.null(y$semilla) && y$semilla %in% seeds)
          warning("La semilla del ruido (", y$semilla, ") es tambi\u00e9n la de una cadena: use otra ",
                  "`semilla` en restaurar() para que no compartan n\u00fameros aleatorios.",
                  call. = FALSE)
     tareas <- lapply(seq_len(n_cad), function(c)
          list(cadena = c, seed = seeds[c], ini = as.list(iniciales[c, ])))
     dir_fin <- tempfile("cadenas")
     barra   <- NULL
     if (aviso %in% c("contador", "archivo")) {
          dir.create(dir_fin)
          on.exit(unlink(dir_fin, recursive = TRUE), add = TRUE)
          cli::cli_inform("Corriendo {n_cad} cadenas en {n_nuc} procesos.")
     }
     if (aviso == "archivo") {
          barra <- crear_barra_paralela(n_cad, control$n_iter, dir_fin)
          on.exit(barra$cerrar(), add = TRUE)
     }
     t0 <- proc.time()[["elapsed"]]
     res <- conservar_rng({
          pix <- definir_pix_monitor(M = y$M, N = y$N)
          # solo los datos observados: ni el nivel ni la semilla del ruido
          comun <- list(modelo = modelo, y = y$datos, g = construir_grafo(y$M, y$N),
                        hiper = hiper$valores, control = control, pix = pix, aviso = aviso,
                        dir_fin = dir_fin)
          lapply_paralelo(tareas, correr_cadena, comun = comun, mc.cores = n_nuc,
                          mc.preschedule = FALSE, psock = psock, vigilar = barra$vigilar)
     })
     total <- proc.time()[["elapsed"]] - t0
     mal <- which(!vapply(res, is.list, logical(1)))    # NULL: proceso terminado (p. ej., sin RAM)
     if (length(mal) > 0)
          error("Fall\u00f3 la cadena ", mal[1], ": ",
                if (is.null(res[[mal[1]]])) "el proceso termin\u00f3 sin resultado (\u00bfmemoria insuficiente?)."
                else as.character(res[[mal[1]]]))

     resumir_cadenas(res, y, modelo, hiper, control, iniciales, seeds, pix, total)
}

# Combina las cadenas y arma el objeto restauracion.
resumir_cadenas <- function(res, y, modelo, hiper, control, iniciales, seeds, pix, total) {
     post   <- (control$n_burn + 1):control$n_iter
     guarda <- seq(control$n_burn + 1, control$n_iter, by = control$n_thin)
     matriz <- switch(modelo,
          ising = function(f) cbind(beta = f$BETA, rho = f$RHO, S = f$S)[guarda, , drop = FALSE],
          gmrf  = function(f) cbind(sigma2 = f$SIGMA2, mu = f$MU, tau = f$TAU,
                                    lambda = f$LAMBDA)[guarda, , drop = FALSE],
          rgb   = function(f) param_rgb(f, filas = guarda))
     cadenas <- coda::mcmc.list(lapply(res, function(f)
          coda::mcmc(matriz(f), start = guarda[1], thin = control$n_thin)))
     diagnosticar <- switch(modelo, ising = diagnosticos_ising, gmrf = diagnosticos_gmrf,
                            rgb = diagnosticos_rgb)
     dg <- tryCatch(diagnosticar(res), error = function(e) {
          warning("No se pudieron calcular los diagn\u00f3sticos: corrida demasiado corta o cadena ",
                  "constante (", conditionMessage(e), ").", call. = FALSE)
          NULL
     })
     campo <- function(nombre) t(sapply(res, `[[`, nombre))
     pixeles <- switch(modelo,
          ising = {
               pi_c <- rowMeans(sapply(res, `[[`, "pi"))
               list(pi = pi_c, de_pi = sqrt(pi_c * (1 - pi_c)), x_hat = ifelse(pi_c > 0.5, 1, -1),
                    tasa_acept = sapply(res, `[[`, "tasa_acept"),
                    paso_final = sapply(res, `[[`, "delta_final"))
          },
          gmrf = c(combinar_cadenas_gmrf(res),
                   list(pix_monitor = ic_pixeles_gmrf(cadenas = res, pix = pix, y = y$datos),
                        tasa_acept = campo("tasa_acept"), paso_final = campo("paso_final"),
                        fallos_chol = campo("fallos_chol"))),
          rgb = c(setNames(combinar_cadenas_rgb(res), c("x_hat", "sd_post")),
                  list(pix_monitor = ic_pixeles_rgb(cadenas = res, pix = pix, Y = y$datos),
                       tasa_acept = campo("tasa_acept"), paso_final = campo("paso_final"),
                       fallos_chol = sapply(res, `[[`, "fallos_chol"))))
     structure(c(
          list(modelo = modelo, y = y,
               restaurada = nueva_imagen(pixeles$x_hat, y$tipo, y$M, y$N), cadenas = cadenas),
          pixeles,
          list(diagnosticos = dg,
               config = list(hiper = hiper, control = control, inicios = iniciales,
                             seeds_mcmc = seeds, M = y$M, N = y$N),
               tiempo = sapply(res, `[[`, "tiempo"), tiempo_total = total,
               sesion = list(R = R.version.string, plataforma = R.version$platform,
                             sistema = utils::sessionInfo()$running,
                             Matrix = as.character(utils::packageVersion("Matrix")),
                             restaurabayes = as.character(utils::packageVersion("restaurabayes"))))),
          class = "restauracion")
}

# Métodos de restauracion ----------

#' Métodos para una restauración
#'
#' `print()` resume la posterior de los parámetros y revisa la convergencia con el criterio que usó
#' el proyecto: tamaño efectivo (ESS) combinado de al menos 400 y cota superior del R-hat menor que
#' 1.05. Si no se cumple, aumente `n_iter`. En Ising estas medidas no detectan el sesgo del
#' intercambio aproximado, que depende de `K`. En RGB el criterio se aplica a Sigma, mu y `lambda * Omega`, porque lambda y Omega
#' por separado están débilmente identificados.
#'
#' `plot()` muestra la imagen observada, la restaurada y la incertidumbre por píxel, o las trazas
#' de los parámetros. La incertidumbre es la probabilidad posterior de negro en Ising y la
#' desviación estándar (DE) posterior en grises. En RGB es el promedio de las DE de los tres
#' canales; los valores por canal están en `sd_post`.
#'
#' @param x Objeto `restauracion` de [restaurar()].
#' @param que `"imagenes"` (por defecto) o `"trazas"`.
#' @param original Imagen original, opcional; solo agrega un panel para comparar.
#' @param ... Sin uso.
#' @return `x`, de forma invisible.
#' @seealso [restaurar()]
#' @name metodos_restauracion
NULL

#' @rdname metodos_restauracion
#' @export
print.restauracion <- function(x, ...) {
     ct <- x$config$control
     cat(sprintf("Restauraci\u00f3n bayesiana: modelo %s, imagen de %d x %d\n", x$modelo, x$y$M, x$y$N))
     cat(sprintf("%d cadenas de %d iteraciones (%d de calentamiento), semillas %s\n", ct$n_cadenas,
                 ct$n_iter, ct$n_burn, paste(x$config$seeds_mcmc, collapse = ", ")))
     cat(sprintf("Tiempo: %.1f s | Aceptaci\u00f3n por cadena: %s\n", x$tiempo_total,
                 paste(apply(as.matrix(x$tasa_acept), 1, function(v)
                      paste(sprintf("%.2f", v), collapse = "/")), collapse = ", ")))
     dg <- x$diagnosticos
     if (is.null(dg)) {
          cat("Sin diagn\u00f3sticos: la corrida es demasiado corta.\n")
          return(invisible(x))
     }
     tab <- cbind(dg$resumen, ess = dg$ess_total,
                  rhat_sup = if (is.null(dg$rhat)) NA else dg$rhat[, "Upper C.I."])
     crit <- if (x$modelo == "rgb") crit_rgb else rownames(tab)
     cat("\nPosterior de los par\u00e1metros:\n")
     print(signif(tab[if (x$modelo == "rgb") c("lambda", crit) else crit, ], 4))
     umbral <- "(ESS >= 400 y cota superior del R-hat < 1.05)"
     if (is.null(dg$rhat)) {
          cat("\nCon una sola cadena no se puede evaluar el R-hat.\n")
     } else {
          ok <- tab[crit, "ess"] >= 400 & tab[crit, "rhat_sup"] < 1.05
          if (all(ok %in% TRUE)) cat("\nCumple el criterio de convergencia ", umbral, ".\n", sep = "")
          else cat("\nNO cumple el criterio de convergencia ", umbral, " en: ",
                   paste(crit[!(ok %in% TRUE)], collapse = ", "),
                   ".\nAumente n_iter antes de interpretar los resultados.\n", sep = "")
     }
     if (x$modelo == "ising" && ct$K < 300)
          cat("Nota: K = ", ct$K, " es menor que 300, el valor del proyecto. ESS y R-hat no miden el ",
              "sesgo\ndel intercambio aproximado, que crece al reducir K.\n", sep = "")
     invisible(x)
}

#' @rdname metodos_restauracion
#' @export
plot.restauracion <- function(x, que = c("imagenes", "trazas"), original = NULL, ...) {
     que <- match.arg(que)
     if (que == "trazas") {
          pars <- switch(x$modelo, ising = c("beta", "rho", "S"),
                         gmrf = c("sigma2", "mu", "tau", "lambda"),
                         rgb = c("lambda", "s11", "s22", "s33", "mu_R", "mu_G", "mu_B",
                                 "lw11", "lw22", "lw33"))
          op <- graphics::par(mfrow = grDevices::n2mfrow(length(pars)), mar = c(4, 4, 2, 1))
          on.exit(graphics::par(op))
          for (p in pars) coda::traceplot(x$cadenas[, p], main = p, xlab = "iteraci\u00f3n", ylab = "")
          return(invisible(x))
     }
     if (!is.null(original)) validar_original(x, original)
     op <- graphics::par(mfrow = c(1, 3 + !is.null(original)), mar = c(0.5, 0.5, 3, 0.5))
     on.exit(graphics::par(op))
     if (!is.null(original)) plot(original, main = "Original")
     plot(x$y, main = "Observada")
     plot(x$restaurada, main = "Restaurada")
     if (x$modelo == "ising") {
          dibujar(vec_a_img(1 - x$pi, x$y$M, x$y$N), "Prob. posterior de negro")
     } else {
          de <- if (x$modelo == "rgb") rowMeans(x$sd_post) else x$sd_post
          r  <- range(de)
          z  <- if (diff(r) > 0) (de - r[1]) / diff(r) else 0 * de
          dibujar(vec_a_img(1 - z, x$y$M, x$y$N),
                  sprintf(paste0(if (x$modelo == "rgb") "DE posterior, promedio de R, G y B"
                                 else "DE posterior", "\n(blanco %.3f, negro %.3f)"), r[1], r[2]))
     }
     invisible(x)
}

# Evaluación ----------
validar_original <- function(fit, original) {
     validar_imagen(original, "original")
     if (!is.null(original$nivel)) error("`original` es una imagen contaminada: use la imagen limpia.")
     if (original$tipo != fit$y$tipo || original$M != fit$y$M || original$N != fit$y$N)
          error("`original` debe tener el mismo tipo y tama\u00f1o que la imagen restaurada.")
}

#' Evaluar una restauración con la imagen original
#'
#' Es la única función que calcula errores con la imagen original. [plot.restauracion()] también la
#' acepta, pero solo para dibujarla, y [restaurar()] nunca la recibe. El resultado no debe usarse para elegir hiperparámetros, `K`, iteraciones ni semillas.
#'
#' @param fit Objeto `restauracion` de [restaurar()].
#' @param original Imagen original: objeto `imagen_rb` del mismo tipo y tamaño.
#' @return
#'   * Ising: vector con `prop_recuperada`, la proporción de píxeles iguales a los originales, y
#'     `referencia_y`, la misma proporción en la imagen contaminada.
#'   * Grises: vector con el error cuadrático medio (`mse_`) y la relación señal-ruido en decibelios
#'     (`snr_`) de la imagen restaurada y de la contaminada (`_y`).
#'   * RGB: matriz con esas mismas medidas, global y por canal.
#' @inherit restaurar examples
#' @export
evaluar <- function(fit, original) {
     if (!inherits(fit, "restauracion")) error("`fit` debe venir de restaurar().")
     validar_original(fit, original)
     f <- switch(fit$modelo, ising = metricas_ising, gmrf = metricas_gmrf, rgb = metricas_rgb)
     f(fit$x_hat, original$datos, fit$y$datos)
}
