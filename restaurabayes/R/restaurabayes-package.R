#' restaurabayes: restauración bayesiana de imágenes
#'
#' Recupera una imagen a partir de una versión contaminada con ruido. El flujo es
#' [leer_imagen()], [contaminar()] (opcional, para simulaciones), [restaurar()] y
#' [evaluar()].
#'
#' Las secciones y los apéndices citados corresponden al informe final del caso de estudio,
#' en la carpeta `informe/` del repositorio <https://github.com/owortizv-lgtm/BayesProject>,
#' donde se derivan las distribuciones condicionales completas.
#'
#' @references
#' Besag, J. (1974). Spatial interaction and the statistical analysis of lattice systems.
#' *Journal of the Royal Statistical Society: Series B*, 36(2), 192-236.
#'
#' Rue, H. y Held, L. (2005). *Gaussian Markov random fields: Theory and applications*.
#' Chapman & Hall/CRC.
#'
#' Sosa, J. *The Bayesian Way*.
#'
#' @importFrom methods as
#' @importFrom stats cov dgamma pbeta qbeta quantile rgamma rnorm runif sd setNames var
#' @importFrom Matrix Cholesky
#' @keywords internal
"_PACKAGE"
