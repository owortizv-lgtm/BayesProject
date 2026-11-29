#' restauraBayes: restauración bayesiana de imágenes con campos de Markov
#'
#' Modelo de Ising (Gibbs por tablero de ajedrez + exchange aproximado), GMRF en
#' escala de grises (Gibbs + MH(tau, lambda) con Cholesky disperso) y GMRF RGB
#' (Gibbs con Wishart / Wishart Inversa + MH(lambda) + movimiento de escala), con
#' barridos en C++. Las condicionales completas se derivan en `teoria.tex` del proyecto.
#'
#' Interfaz principal: [leer_imagen()], [contaminar()], [restaurar()] y [evaluar()].
#' Los muestreadores de bajo nivel ([mcmc_ising()], [mcmc_gmrf()], [mcmc_rgb()]), con las
#' mismas semillas e inicios, producen cadenas idénticas bit a bit a las del código con el
#' que se obtuvieron los resultados del informe (comprobado en `90_equivalencia_paquete.R`:
#' muestreadores frente al código anterior, reanudación desde checkpoint y primeras 200
#' iteraciones de `ising_rho10`, `gmrf_sig10` y `rgb_sig05`).
#'
#' @keywords internal
#' @useDynLib restauraBayes, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @import Matrix
#' @importFrom stats rnorm runif rgamma dgamma pbeta qbeta quantile sd var cov setNames
#' @importFrom graphics par plot title layout axis box
#' @importFrom grDevices as.raster gray.colors hcl.colors
#' @importFrom methods as is
"_PACKAGE"

# Diagnósticos comunes ----------

#' ESS, error estándar de Monte Carlo y coeficiente de variación de Monte Carlo
#'
#' @param x Vector con la cadena (post-calentamiento).
#' @return Vector `c(neff, eemc, cvmc)`.
#' @examples
#' set.seed(1)
#' metricas_mcmc(cumsum(rnorm(500)) / 10 + rnorm(500))
#' @export
metricas_mcmc <- function(x) {
     neff <- round(as.numeric(coda::effectiveSize(coda::mcmc(x))), 1)
     eemc <- stats::sd(x) / sqrt(neff)
     c(neff = neff, eemc = eemc, cvmc = eemc / abs(mean(x)))
}

# Evaluar sin tocar el RNG ----------
# Guarda y restaura .Random.seed del entorno global: lo que se evalúa (barra de cli,
# calibración del tiempo) no altera la secuencia de números aleatorios de las cadenas.
sin_rng <- function(expr) {
     genv <- globalenv()
     hay  <- exists(".Random.seed", envir = genv, inherits = FALSE)
     if (hay) {
          sem <- get(".Random.seed", envir = genv, inherits = FALSE)   # incluye el tipo de RNG
          on.exit(assign(".Random.seed", sem, envir = genv), add = TRUE)
     } else {
          on.exit(if (exists(".Random.seed", envir = genv, inherits = FALSE))
               rm(".Random.seed", envir = genv), add = TRUE)
     }
     force(expr)
}
