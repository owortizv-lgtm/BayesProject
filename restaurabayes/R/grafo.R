# Copia de 01_grafo.R (md5 b83c2355dd21ce33df04b0f08893624a) para el paquete restaurabayes.
# Cambios frente al original (no alteran las cadenas):
#   - sin library(Matrix) ni el bloque de prueba final (usa rutas del proyecto).
#   - lapply_paralelo(): los nodos PSOCK cargan el paquete y la sesión principal puede
#     mostrar el avance mientras espera; argumentos psock y vigilar.
#   - set.seed(seed) -> fijar_semilla(seed): misma semilla, con el generador fijado.

# Grafo de vecindad y vectorización
# Grafo de 4 vecinos para una imagen M x N, matrices A, D, L = D - A (Matrix)
# Orden de píxeles: por columnas (as.vector), es decir, el píxel (i, j) tiene
# índice i + (j - 1) * M.

# Construcción del grafo
# A es dgCMatrix (dispersa, simétrica). Los barridos de Gibbs no recorren A: usan
# preparar_vecinos(), que da los vecinos de cada píxel como índices.
construir_grafo <- function(M, N) {
     P   <- M * N #número píxeles
     idx <- matrix(seq_len(P), M, N) #matriz con índice de cada píxel
     #aristas verticales (i,j)-(i+1,j) y horizontales (i,j)-(i,j+1)
     v <- cbind(as.vector(idx[-M, ]), as.vector(idx[-1, ])) 
     h <- cbind(as.vector(idx[, -N]), as.vector(idx[, -1]))
     e <- rbind(v, h) #lista de aristas
     A <- Matrix::sparseMatrix(i = c(e[, 1], e[, 2]),
                               j = c(e[, 2], e[, 1]),
                               x = 1, dims = c(P, P)) #coloca un 1 en cada arista
     d <- Matrix::rowSums(A) 
     D <- Matrix::Diagonal(P, d) #matriz diagonal de grados
     L <- D - A
     list(A = A, D = D, L = L, d = d, aristas = e, M = M, N = N, P = P)
}
#la matriz L se usa en la precisión de GMRF y RGB

# Vecinos por color del tablero (para los barridos vectorizados en R)
# Se calcula una vez por cadena. Para cada color (0 y 1) guarda:
#   idx         píxeles de ese color, en orden creciente;
#   v1, ..., v4 vecino izquierdo (k - M), superior (k - 1), inferior (k + 1) y derecho
#               (k + M) de cada píxel de idx: orden creciente, igual que las filas de A;
#   d, grados   grado de cada píxel y posiciones (dentro de idx) agrupadas por grado.
# Un vecino que cae fuera de la imagen apunta al "píxel fantasma" P + 1, que vale 0
# (los barridos trabajan con c(x, 0)); así la suma de vecinos es
# z[v1] + z[v2] + z[v3] + z[v4] para todos los píxeles, sin casos de borde.
# e1, e2: extremos de cada arista (una vez cada una), para S(x), x'Lx y X'LX.
preparar_vecinos <- function(g) {
     M <- g$M; N <- g$N; P <- g$P #saca M, N y P del grafo
     k <- seq_len(P) #índices del píxel
     i <- (k - 1L) %% M + 1L                     # fila del píxel k
     j <- (k - 1L) %/% M + 1L                    # columna del píxel k
     fant <- P + 1L #índice del píxel fantasma que vale 0
     nb <- cbind(ifelse(j > 1, k - M, fant), ifelse(i > 1, k - 1L, fant),
                 ifelse(i < M, k + 1L, fant), ifelse(j < N, k + M, fant)) #matrix Px4 con los vecinos de cada píxel
     storage.mode(nb) <- "integer" #guarda índices como enteros
     col <- colorear_tablero(M, N)
     color <- lapply(c(0, 1), function(cc) {
          ii <- which(col == cc)
          list(idx = ii, n = length(ii),
               v1 = nb[ii, 1], v2 = nb[ii, 2], v3 = nb[ii, 3], v4 = nb[ii, 4],
               d = g$d[ii], grados = split(seq_along(ii), g$d[ii]))
     })
     list(color = color, e1 = g$aristas[, 1], e2 = g$aristas[, 2], P = P)
}

# Vectorización
# imagen matricial -> vector (y de vuelta)
img_a_vec <- function(img) as.vector(img)
vec_a_img <- function(x, M, N) matrix(x, M, N)

# RGB: arreglo M x N x 3 -> matriz P x 3 (columnas R, G, B)
# Orden: as.vector(rgb_a_mat(img)) apila por canal (R, G, B), lo que
# corresponde a la precisión Omega %x% (I_P + lambda L) (informe, sección 4.1).
rgb_a_mat <- function(img) {
     stopifnot("rgb_a_mat requiere un arreglo M x N x 3 (sin canal alfa)" =
                    length(dim(img)) == 3 && dim(img)[3] == 3)
     matrix(img, ncol = 3)
}
mat_a_rgb <- function(X, M, N) array(X, dim = c(M, N, 3))

# Tablero de ajedrez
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

# Paralelización portátil (Linux, macOS y Windows) ----------
# psock: TRUE fuerza el camino de Windows en cualquier sistema (pruebas internas).
# vigilar: función sin argumentos que la sesión principal llama mientras espera (PSOCK).
# En PSOCK cada nodo recibe las rutas de librerías, carga restaurabayes y obtiene los
# datos como argumentos: no usa setwd() ni exporta globalenv().
lapply_paralelo <- function(X, FUN, ..., mc.cores = 1L, mc.preschedule = TRUE,
                            psock = .Platform$OS.type == "windows", vigilar = NULL) {
     n_nuc <- min(mc.cores, length(X))
     if (!psock || n_nuc <= 1)
          return(parallel::mclapply(X, FUN, ..., mc.cores = n_nuc,
                                    mc.preschedule = mc.preschedule))
     cl <- parallel::makePSOCKcluster(n_nuc)
     on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
     preparar <- function(rutas) {
          .libPaths(rutas); loadNamespace("restaurabayes"); NULL
     }
     environment(preparar) <- globalenv()   # el nodo aún no encuentra el paquete
     parallel::clusterCall(cl, preparar, .libPaths())
     repartir_psock(cl, X, FUN, ..., vigilar = vigilar)
}

# Reparte una tarea a la vez por nodo, como parallel::parLapplyLB(chunk.size = 1), que no
# devuelve el control hasta terminar. Aquí la sesión principal espera en tramos de 0.5 s y
# llama a vigilar(): así dibuja la barra, porque RStudio no muestra la salida de los nodos.
# Usa el formato de mensajes de los nodos de parallel (EXEC / VALUE). Si un nodo muere, su
# tarea queda en NULL y las demás siguen en los otros nodos.
repartir_psock <- function(cl, X, FUN, ..., vigilar = NULL) {
     res   <- vector("list", length(X)); names(res) <- names(X)
     cola  <- seq_along(X)
     tarea <- rep(NA_integer_, length(cl))              # tarea en curso de cada nodo
     vivo  <- rep(TRUE, length(cl))
     repeat {
          for (k in which(vivo & is.na(tarea))) {
               if (length(cola) == 0) break
               datos <- list(fun = correr_protegida, args = list(FUN, X[[cola[1]]], ...),
                             return = TRUE, tag = NULL)
               vivo[k] <- tryCatch({
                    serialize(list(type = "EXEC", data = datos, tag = NULL), cl[[k]]$con)
                    TRUE
               }, error = function(e) FALSE)
               if (vivo[k]) { tarea[k] <- cola[1]; cola <- cola[-1] }
          }
          activos <- which(!is.na(tarea))
          if (length(activos) == 0) break
          listos <- activos[socketSelect(lapply(activos, function(k) cl[[k]]$con), timeout = 0.5)]
          for (k in listos) {
               msj <- tryCatch(unserialize(cl[[k]]$con), error = function(e) NULL)
               if (is.null(msj)) vivo[k] <- FALSE
               else if (!is.null(msj$value)) res[[tarea[k]]] <- msj$value
               tarea[k] <- NA
          }
          if (!is.null(vigilar)) vigilar()
     }
     res
}
correr_protegida <- function(FUN, x, ...) try(FUN(x, ...), silent = TRUE)

# Verificación del grafo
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
     fijar_semilla(seed)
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
     fijar_semilla(seed)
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
