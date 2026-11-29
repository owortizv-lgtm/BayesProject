// Barridos de Gibbs para el modelo de Ising (teoria.tex, \section{Imagen binaria)
// Vecinos en formato CSC de A (simétrica): vecinos de i = Ai[Ap[i] : Ap[i+1]-1], base 0.
// RNG de R (R::runif): reproducible con set.seed().
// Codigo movido sin cambios desde src/ising.cpp del proyecto (solo se anadio
// checkUserInterrupt, que no consume numeros aleatorios).
#include <Rcpp.h>
using namespace Rcpp;

// Barrido por tablero de ajedrez ----------
// P(X_i = +1 | .) = 1 / (1 + exp(-(2 beta S_i + 2 h_i))),  S_i = suma de vecinos.
// Con h_i = 0.5 * y_i * log((1 - rho) / rho) se obtiene sigma(eta_i) de teoria.tex;
// con h = 0 es el Ising sin datos (imagen auxiliar del exchange).
// Primero color 0 y luego color 1, píxeles en orden creciente; se aplican
// n_barridos barridos. Devuelve una copia (no modifica x).
//' @rdname barrido_ising
//' @export
// [[Rcpp::export]]
NumericVector barrido_ising(NumericVector x, IntegerVector Ap, IntegerVector Ai,
                            IntegerVector colores, double beta, NumericVector h,
                            int n_barridos = 1) {
     NumericVector z = clone(x);
     const int P = z.size();
     for (int b = 0; b < n_barridos; b++) {
          Rcpp::checkUserInterrupt();   // Ctrl+C (no consume RNG)
          for (int c = 0; c < 2; c++) {
               for (int i = 0; i < P; i++) {
                    if (colores[i] != c) continue;
                    double s = 0.0;
                    for (int k = Ap[i]; k < Ap[i + 1]; k++) s += z[Ai[k]];
                    double p = 1.0 / (1.0 + std::exp(-(2.0 * beta * s + 2.0 * h[i])));
                    z[i] = (R::runif(0.0, 1.0) < p) ? 1.0 : -1.0;
               }
          }
     }
     return z;
}

// Estadístico suficiente ----------
// S(x) = sum_{i~j} x_i x_j, cada arista una vez (j > i en la lista CSC).
//' @rdname barrido_ising
//' @export
// [[Rcpp::export]]
double estadistico_S(NumericVector x, IntegerVector Ap, IntegerVector Ai) {
     const int P = x.size();
     double S = 0.0;
     for (int i = 0; i < P; i++)
          for (int k = Ap[i]; k < Ap[i + 1]; k++)
               if (Ai[k] > i) S += x[i] * x[Ai[k]];
     return S;
}
