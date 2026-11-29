# Grafo de vecindad y vectorización ----------
# Código movido sin cambios de lógica desde 01_grafo.R del proyecto.
# Orden de píxeles: por columnas (as.vector); el píxel (i, j) tiene índice i + (j - 1) M.

#' Grafo de 4 vecinos de una imagen M x N
#'
#' Construye la adyacencia `A` (`dgCMatrix`), la matriz de grados `D` y el
#' laplaciano `L = D - A` de la grilla con vecindad de 4 vecinos. Los píxeles se
#' ordenan por columnas: el píxel `(i, j)` tiene índice `i + (j - 1) M`.
#' `A@p` y `A@i` están en base 0 y se pasan directamente a los barridos en C++
#' (A es simétrica, así que columnas = filas).
#'
#' @param M,N Número de filas y columnas.
#' @return Lista con `A`, `D`, `L`, `d` (grados), `aristas` (matriz de 2 columnas),
#'   `M`, `N` y `P = M N`.
#' @examples
#' g <- construir_grafo(4, 5)
#' table(g$d)
#' @export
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

#' Vectorización de imágenes
#'
#' `img_a_vec` y `vec_a_img` convierten entre matriz `M x N` y vector en orden por
#' columnas. `rgb_a_mat` convierte un arreglo `M x N x 3` en una matriz `P x 3`
#' (columnas R, G, B) y `mat_a_rgb` hace lo inverso.
#'
#' `as.vector(rgb_a_mat(img))` apila por canal, lo que corresponde a la precisión
#' `Omega %x% (I_P + lambda L)`; teoria.tex (sección Imagen RGB) apila por píxel con
#' `Q = (I_P + lambda L) %x% Omega` (equivale a `as.vector(t(X))`).
#'
#' @param img Matriz `M x N` (`img_a_vec`) o arreglo `M x N x 3` sin canal alfa (`rgb_a_mat`).
#' @param x Vector de longitud `M N`.
#' @param X Matriz `P x 3`.
#' @param M,N Dimensiones de la imagen.
#' @return Vector, matriz o arreglo según la función.
#' @examples
#' x <- matrix(1:6, 2, 3)
#' identical(vec_a_img(img_a_vec(x), 2, 3), x)
#' @name vectorizacion
NULL

#' @rdname vectorizacion
#' @export
img_a_vec <- function(img) as.vector(img)

#' @rdname vectorizacion
#' @export
vec_a_img <- function(x, M, N) matrix(x, M, N)

#' @rdname vectorizacion
#' @export
rgb_a_mat <- function(img) {
     stopifnot("rgb_a_mat requiere un arreglo M x N x 3 (sin canal alfa)" =
                    length(dim(img)) == 3 && dim(img)[3] == 3)
     matrix(img, ncol = 3)
}

#' @rdname vectorizacion
#' @export
mat_a_rgb <- function(X, M, N) array(X, dim = c(M, N, 3))

#' Tablero de ajedrez
#'
#' Color `(i + j) %% 2` de cada píxel, en orden por columnas (longitud `P`). Dos
#' píxeles del mismo color nunca son vecinos, así que cada color se actualiza en bloque.
#'
#' @param M,N Dimensiones de la imagen.
#' @return Vector numérico de 0 y 1.
#' @examples
#' matrix(colorear_tablero(3, 4), 3, 4)
#' @export
colorear_tablero <- function(M, N) {
     as.vector(outer(seq_len(M), seq_len(N), "+") %% 2)
}

#' Adyacencia de una cadena de longitud k (dispersa)
#'
#' @param k Longitud de la cadena.
#' @return Matriz dispersa `k x k`.
#' @examples
#' adyacencia_cadena(4)
#' @export
adyacencia_cadena <- function(k) {
     if (k == 1) return(Matrix::Matrix(0, 1, 1, sparse = TRUE))
     Matrix::bandSparse(k, k, k = c(-1, 1),
                        diagonals = list(rep(1, k - 1), rep(1, k - 1)))
}

#' Verificaciones del grafo y de la vectorización
#'
#' `verificar_grafo` comprueba `A` frente a una construcción independiente (suma de
#' Kronecker), simetría, número de aristas, grados 2/3/4, `rowSums(L) == 0`,
#' autovalores analíticos de la malla (si `P <= P_max_eigen`), el tablero de ajedrez y
#' el orden por columnas. `verificar_vectorizacion` comprueba las conversiones de
#' [vectorizacion]. Ambas se detienen con error si algo falla.
#'
#' @param g Grafo de [construir_grafo()] (requiere `M, N >= 2`).
#' @param P_max_eigen Tamaño máximo para el chequeo de autovalores.
#' @param n_pix Número de píxeles al azar para el chequeo de vecinos.
#' @param M,N Dimensiones de la imagen.
#' @param seed Semilla (solo para los píxeles o datos de prueba).
#' @return Invisible: resumen (`verificar_grafo`) o `TRUE`.
#' @examples
#' verificar_grafo(construir_grafo(4, 5))
#' verificar_vectorizacion(4, 5)
#' @export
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

#' @rdname verificar_grafo
#' @export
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
