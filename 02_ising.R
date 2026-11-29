# Compatibilidad: el modelo de Ising (Gibbs + exchange aproximado, src/ising.cpp) vive ahora
# en el paquete restauraBayes (restauraBayes/R/ising.R y restauraBayes/src/ising.cpp).
# Instalar: R CMD INSTALL restauraBayes. Ya no se usa Rcpp::sourceCpp.
suppressPackageStartupMessages(library(restauraBayes))
