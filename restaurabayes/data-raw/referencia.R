# Genera tests/testthat/referencia.rds (se corrió una sola vez).
# Uso, desde la carpeta del paquete y con restaurabayes instalado: Rscript data-raw/referencia.R
library(restaurabayes)
source(file.path("tests", "testthat", "helper-datos.R"), encoding = "UTF-8")
ref <- lapply(c(ising = "ising", gmrf = "gmrf", rgb = "rgb"), function(m) {
     fit <- restaurar(observada16(m), control = control_corto(), progreso = FALSE)
     list(media = if (m == "ising") fit$pi else fit$x_hat, tasa_acept = fit$tasa_acept)
})
saveRDS(ref, file.path("tests", "testthat", "referencia.rds"), version = 3)
