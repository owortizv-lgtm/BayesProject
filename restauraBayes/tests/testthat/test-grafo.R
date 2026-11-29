# Antes: bloque if (sys.nframe() == 0) de 01_grafo.R

test_that("grafo y vectorización pasan las verificaciones", {
     expect_output(verificar_grafo(construir_grafo(4, 5)), "OK")
     expect_output(verificar_vectorizacion(4, 5), "OK")
     expect_output(verificar_grafo(construir_grafo(16, 16), P_max_eigen = 300), "OK")
     expect_output(verificar_vectorizacion(16, 16), "OK")
     g <- construir_grafo(16, 16)
     expect_s4_class(g$A, "dgCMatrix")
     expect_equal(sort(unique(g$d)), c(2, 3, 4))
     expect_equal(max(abs(Matrix::rowSums(g$L))), 0)
})

test_that("log|Q| y log|I + lambda L| coinciden con los autovalores analíticos", {
     M <- 16; N <- 12
     g <- construir_grafo(M, N)
     e <- as.vector(outer(2 - 2 * cos(pi * (0:(M - 1)) / M), 2 - 2 * cos(pi * (0:(N - 1)) / N), "+"))
     expect_equal(logdet_Q(preparar_logdet(g$L), tau = 0.7, lambda = 3), sum(log(0.7 + 3 * e)),
                  tolerance = 1e-10)
     expect_equal(logdet_M(preparar_logdet_rgb(g$L), lambda = 250), sum(log(1 + 250 * e)),
                  tolerance = 1e-10)
})
