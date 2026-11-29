# Compatibilidad: el GMRF en escala de grises (Gibbs + MH(tau, lambda), src/gmrf.cpp) vive
# ahora en el paquete restauraBayes (restauraBayes/R/gmrf_grises.R, restauraBayes/src/gmrf.cpp).
# Instalar: R CMD INSTALL restauraBayes. Ya no se usa Rcpp::sourceCpp.
suppressPackageStartupMessages(library(restauraBayes))
