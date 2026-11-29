# Grafo de vecindad y vectorización ----------
# Grafo de 4 vecinos para una imagen M x N, matrices A, D, L = D - A (Matrix)
# y utilidades de vectorización. Orden de píxeles: por columnas (as.vector),
# es decir, el píxel (i, j) tiene índice i + (j - 1) * M.

library(Matrix)

# Construcción del grafo ----------
# Nota: A es dgCMatrix (CSC); A@p (punteros) y A@i (índices de fila) ya vienen
# en base 0, listos para pasarlos a Rcpp como vecinos en formato CSR/CSC
# (A es simétrica, así que columnas = filas).
construir_grafo <- function(M, N) {
     P   <- M * N
     idx <- matrix(seq_len(P), M, N)
     # aristas verticales (i,j)-(i+1,j) y horizontales (i,j)-(i,j+1)
     v <- cbind(as.vector(idx[-M, ]), as.vector(idx[-1, ]))
     h <- cbind(as.vector(idx[, -N]), as.vector(idx[, -1]))
     e <- rbind(v, h)
     A <- Matrix::sparseMatrix(i = c(e[, 1], e[, 2]),
                               j = c(e[, 2], e[, 1]),
                               x = 1, dims = c(P, P))
     d <- Matrix::rowSums(A)
     D <- Matrix::Diagonal(P, d)
     L <- D - A
     list(A = A, D = D, L = L, d = d, aristas = e, M = M, N = N, P = P)
}

# Vectorización ----------
# imagen matricial -> vector (y de vuelta)
img_a_vec <- function(img) as.vector(img)
vec_a_img <- function(x, M, N) matrix(x, M, N)

# RGB: arreglo M x N x 3 -> matriz P x 3 (columnas R, G, B)
# Orden: as.vector(rgb_a_mat(img)) apila por canal (R, G, B), lo que
# corresponde a la precisión Omega %x% (I_P + lambda L). teoria.tex
# (\section{Imagen RGB) apila por píxel con Q = (I_P + lambda L) %x% Omega,
# que corresponde a as.vector(t(X)). En 04 no construir la matriz 3P x 3P:
# usar |Q| = |I_P + lambda L|^3 |Omega|^P (misma sección de teoria.tex).
rgb_a_mat <- function(img) {
     stopifnot("rgb_a_mat requiere un arreglo M x N x 3 (sin canal alfa)" =
                    length(dim(img)) == 3 && dim(img)[3] == 3)
     matrix(img, ncol = 3)
}
mat_a_rgb <- function(X, M, N) array(X, dim = c(M, N, 3))

# Tablero de ajedrez ----------
# Color (i + j) %% 2 de cada píxel, en orden por columnas (longitud P).
# Para el Gibbs por tablero del Ising: dos píxeles del mismo color nunca son
# vecinos, así que cada color se actualiza en bloque.
colorear_tablero <- function(M, N) {
     as.vector(outer(seq_len(M), seq_len(N), "+") %% 2)
}

# Adyacencia de una cadena de longitud k (dispersa)
adyacencia_cadena <- function(k) {
     if (k == 1) return(Matrix::Matrix(0, 1, 1, sparse = TRUE))
     Matrix::bandSparse(k, k, k = c(-1, 1),
                        diagonals = list(rep(1, k - 1), rep(1, k - 1)))
}

# Verificación del grafo ----------
verificar_grafo <- function(g, P_max_eigen = 200, n_pix = 10, seed = 1) {
     stopifnot("verificar_grafo requiere M, N >= 2" = g$M >= 2 && g$N >= 2)
     M <- g$M; N <- g$N; P <- g$P; A <- g$A; L <- g$L
     # A completa frente a construcción independiente (suma de Kronecker)
     Aref <- Matrix::kronecker(Matrix::Diagonal(N), adyacencia_cadena(M)) +
             Matrix::kronecker(adyacencia_cadena(N), Matrix::Diagonal(M))
     stopifnot(max(abs(A - Aref)) == 0)
     # A simétrica, binaria y con diagonal cero
     stopifnot(Matrix::isSymmetric(A),
               all(A@x == 1),
               all(Matrix::diag(A) == 0))
     # número de aristas
     n_ar <- M * (N - 1) + N * (M - 1)
     stopifnot(nrow(g$aristas) == n_ar, Matrix::nnzero(A) == 2 * n_ar)
     # grados y sus conteos exactos (requiere M, N >= 2)
     d <- g$d
     stopifnot(all(d %in% c(2, 3, 4)),
               sum(d == 2) == 4,
               sum(d == 3) == 2 * (M - 2) + 2 * (N - 2),
               sum(d == 4) == (M - 2) * (N - 2),
               all(Matrix::diag(g$D) == d))
     # filas de L suman cero
     stopifnot(max(abs(Matrix::rowSums(L))) == 0)
     # L semidefinida positiva con un único autovalor ~0 (grafo conexo)
     if (P <= P_max_eigen) {
          ev <- eigen(as.matrix(L), symmetric = TRUE, only.values = TRUE)$values
          stopifnot(min(ev) > -1e-10, sum(abs(ev) < 1e-10) == 1)
          # autovalores analíticos: (2 - 2cos(pi a/M)) + (2 - 2cos(pi b/N))
          ev_an <- as.vector(outer(2 - 2 * cos(pi * (0:(M - 1)) / M),
                                   2 - 2 * cos(pi * (0:(N - 1)) / N), "+"))
          stopifnot(max(abs(sort(ev) - sort(ev_an))) < 1e-8)
     }
     # tablero de ajedrez: toda arista une colores distintos
     col <- colorear_tablero(M, N)
     stopifnot(length(col) == P, all(col[g$aristas[, 1]] != col[g$aristas[, 2]]))
     # orden por columnas: vecinos según A == vecinos de malla
     # (4 esquinas explícitas + píxeles al azar)
     set.seed(seed)
     ii <- c(1, M, 1, M, sample(M, n_pix, replace = TRUE))
     jj <- c(1, 1, N, N, sample(N, n_pix, replace = TRUE))
     for (r in seq_along(ii)) {
          i <- ii[r]; j <- jj[r]
          k <- i + (j - 1) * M
          cand <- rbind(c(i - 1, j), c(i + 1, j), c(i, j - 1), c(i, j + 1))
          ok   <- cand[, 1] >= 1 & cand[, 1] <= M & cand[, 2] >= 1 & cand[, 2] <= N
          malla <- sort(cand[ok, 1] + (cand[ok, 2] - 1) * M)
          stopifnot(identical(as.numeric(sort(which(A[k, ] != 0))), as.numeric(malla)))
     }
     res <- list(M = M, N = N, P = P, aristas = n_ar, grados = table(d))
     cat(sprintf("Grafo %d x %d (P = %d): OK | aristas = %d | grados: %s\n",
                 M, N, P, n_ar,
                 paste(names(res$grados), res$grados, sep = ":", collapse = " ")))
     invisible(res)
}

# Verificación de la vectorización ----------
verificar_vectorizacion <- function(M, N, seed = 1) {
     set.seed(seed)
     P <- M * N
     # escala de grises / binaria
     x <- matrix(runif(P), M, N)
     stopifnot(identical(vec_a_img(img_a_vec(x), M, N), x),
               img_a_vec(x)[2 + (3 - 1) * M] == x[2, 3])
     # RGB
     img <- array(runif(P * 3), dim = c(M, N, 3))
     X   <- rgb_a_mat(img)
     stopifnot(identical(dim(X), c(as.integer(P), 3L)))
     for (k in 1:3) stopifnot(identical(X[, k], as.vector(img[, , k])))
     stopifnot(identical(mat_a_rgb(X, M, N), img))
     cat(sprintf("Vectorizacion %d x %d: OK\n", M, N))
     invisible(TRUE)
}

# Prueba (solo con Rscript, no con source) ----------
# Ejecutar desde la raíz del proyecto (rutas relativas imagenes/).
if (sys.nframe() == 0) {
     # malla pequeña (incluye chequeo de autovalores)
     verificar_grafo(construir_grafo(4, 5))
     verificar_vectorizacion(4, 5)
     # dimensiones reales de las imágenes (solo dim(), no su contenido)
     archivos <- c(binaria = "imagenes/horse_binaria.png",
                   grises  = "imagenes/camera_grises.png",
                   rgb     = "imagenes/astronaut_rgb.png")
     for (nm in names(archivos)) {
          dd <- dim(png::readPNG(archivos[[nm]]))
          cat(sprintf("%s: dim = %s\n", nm, paste(dd, collapse = " x ")))
          if (nm != "rgb" && length(dd) == 3)
               cat("  aviso: imagen 3D (canales =", dd[3], ")\n")
          if (nm == "rgb" && (length(dd) != 3 || dd[3] != 3))
               cat("  aviso: se esperaban 3 canales\n")
          verificar_grafo(construir_grafo(dd[1], dd[2]))
          verificar_vectorizacion(dd[1], dd[2])
     }
}
