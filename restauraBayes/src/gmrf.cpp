// Barrido de Gibbs para el GMRF en escala de grises (teoria.tex, \section{Escala de grises)
// X_i | . ~ N(m_i, v_i),  v_i = (1/sigma2 + tau + lambda d_i)^(-1),
//                         m_i = v_i (y_i/sigma2 + tau mu + lambda sum_{j in N_i} x_j).
// Vecinos en formato CSC de A (simétrica): vecinos de i = Ai[Ap[i] : Ap[i+1]-1], base 0.
// RNG de R (R::rnorm): reproducible con set.seed().
#include <Rcpp.h>
using namespace Rcpp;

// Barrido por tablero de ajedrez ----------
// Primero color 0 y luego color 1, píxeles en orden creciente (los del mismo
// color son condicionalmente independientes). Devuelve una copia (no modifica x).
//' @rdname barrido_gmrf
//' @export
// [[Rcpp::export]]
NumericVector barrido_gmrf(NumericVector x, IntegerVector Ap, IntegerVector Ai,
                           IntegerVector colores, NumericVector y, NumericVector d,
                           double sigma2, double mu, double tau, double lambda,
                           int n_barridos = 1) {
     NumericVector z = clone(x);
     const int P = z.size();
     const double ps = 1.0 / sigma2, tm = tau * mu;
     for (int b = 0; b < n_barridos; b++) {
          Rcpp::checkUserInterrupt();   // Ctrl+C (no consume RNG)
          for (int c = 0; c < 2; c++) {
               for (int i = 0; i < P; i++) {
                    if (colores[i] != c) continue;
                    double s = 0.0;
                    for (int k = Ap[i]; k < Ap[i + 1]; k++) s += z[Ai[k]];
                    double v = 1.0 / (ps + tau + lambda * d[i]);
                    double m = v * (y[i] * ps + tm + lambda * s);
                    z[i] = R::rnorm(m, std::sqrt(v));
               }
          }
     }
     return z;
}

// Forma cuadrática x' L x = sum_{i~j} (x_i - x_j)^2 (cada arista una vez) ----------
//' @rdname barrido_gmrf
//' @export
// [[Rcpp::export]]
double suma_dif2(NumericVector x, IntegerVector Ap, IntegerVector Ai) {
     const int P = x.size();
     double s = 0.0;
     for (int i = 0; i < P; i++)
          for (int k = Ap[i]; k < Ap[i + 1]; k++)
               if (Ai[k] > i) { double dd = x[i] - x[Ai[k]]; s += dd * dd; }
     return s;
}
