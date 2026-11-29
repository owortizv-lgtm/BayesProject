# Compatibilidad: el código del grafo, la vectorización y las verificaciones vive ahora en
# el paquete restauraBayes (restauraBayes/R/grafo.R). Instalar: R CMD INSTALL restauraBayes
# Verificación: verificar_grafo(construir_grafo(128, 128)) o devtools::test("restauraBayes").
library(Matrix)   # 01_grafo.R original adjuntaba Matrix; algunos scripts lo asumen
suppressPackageStartupMessages(library(restauraBayes))
