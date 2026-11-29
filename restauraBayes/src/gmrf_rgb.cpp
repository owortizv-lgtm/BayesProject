// Barrido de Gibbs para el GMRF RGB (teoria.tex, \section{Imagen RGB)
// X_i | . ~ N_3(mu_i*, Sigma_i*),  Sigma_i* = [Sigma^{-1} + (1 + lambda d_i) Omega]^{-1},
//   mu_i* = Sigma_i* [Sigma^{-1} y_i + Omega (mu + lambda sum_{j in N_i} x_j)].
// X, Y: matrices P x 3 (orden de píxeles por columnas, columnas R, G, B).
// Vecinos en formato CSC de A (simétrica), base 0. RNG de R (R::rnorm).
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// Cholesky inferior 3 x 3: A = C C' (A simétrica definida positiva) ----------
static bool chol3(const double A[9], double C[9]) {
     // A y C en orden por columnas: A[r + 3 c]
     for (int k = 0; k < 9; k++) C[k] = 0.0;
     for (int j = 0; j < 3; j++) {
          double s = A[j + 3 * j];
          for (int k = 0; k < j; k++) s -= C[j + 3 * k] * C[j + 3 * k];
          if (!(s > 0.0)) return false;
          C[j + 3 * j] = std::sqrt(s);
          for (int i = j + 1; i < 3; i++) {
               double t = A[i + 3 * j];
               for (int k = 0; k < j; k++) t -= C[i + 3 * k] * C[j + 3 * k];
               C[i + 3 * j] = t / C[j + 3 * j];
          }
     }
     return true;
}

// Barrido por tablero de ajedrez ----------
// Color 0 y luego color 1, píxeles en orden creciente; en cada píxel se generan
// z_1, z_2, z_3 ~ N(0, 1) en ese orden y X_i = mu_i* + C^{-T} z, con C C' la
// precisión condicional (Cov = (C C')^{-1} = C^{-T} C^{-1}). Devuelve una copia.
//' @rdname barrido_gmrf_rgb
//' @export
// [[Rcpp::export]]
NumericMatrix barrido_gmrf_rgb(NumericMatrix X, IntegerVector Ap, IntegerVector Ai,
                               IntegerVector colores, NumericMatrix Y, NumericVector d,
                               NumericMatrix Sigma_inv, NumericMatrix Omega,
                               NumericVector mu, double lambda, int n_barridos = 1) {
     NumericMatrix Z = clone(X);
     const int P = Z.nrow();
     // Cholesky de la precisión para d = 0..4 (solo se usan 2, 3, 4)
     double C[5][9];
     for (int dd = 2; dd <= 4; dd++) {
          double A[9];
          for (int r = 0; r < 3; r++)
               for (int c = 0; c < 3; c++)
                    A[r + 3 * c] = Sigma_inv(r, c) + (1.0 + lambda * dd) * Omega(r, c);
          if (!chol3(A, C[dd])) stop("Precision condicional no definida positiva.");
     }
     // Omega mu (constante en el barrido)
     double Om[3];
     for (int r = 0; r < 3; r++)
          Om[r] = Omega(r, 0) * mu[0] + Omega(r, 1) * mu[1] + Omega(r, 2) * mu[2];
     for (int b = 0; b < n_barridos; b++) {
          Rcpp::checkUserInterrupt();   // Ctrl+C (no consume RNG)
          for (int col = 0; col < 2; col++) {
               for (int i = 0; i < P; i++) {
                    if (colores[i] != col) continue;
                    // suma de vecinos por canal
                    double s[3] = {0.0, 0.0, 0.0};
                    for (int k = Ap[i]; k < Ap[i + 1]; k++)
                         for (int c = 0; c < 3; c++) s[c] += Z(Ai[k], c);
                    // b = Sigma^{-1} y_i + Omega mu + lambda Omega s
                    double bb[3];
                    for (int r = 0; r < 3; r++) {
                         bb[r] = Om[r];
                         for (int c = 0; c < 3; c++)
                              bb[r] += Sigma_inv(r, c) * Y(i, c) + lambda * Omega(r, c) * s[c];
                    }
                    const double *Ci = C[(int) d[i]];
                    // w = C^{-1} b (sustitución hacia adelante)
                    double w[3];
                    for (int r = 0; r < 3; r++) {
                         double t = bb[r];
                         for (int k = 0; k < r; k++) t -= Ci[r + 3 * k] * w[k];
                         w[r] = t / Ci[r + 3 * r];
                    }
                    // X_i = C^{-T} (w + z) (sustitución hacia atrás)
                    for (int r = 0; r < 3; r++) w[r] += R::rnorm(0.0, 1.0);
                    double x[3];
                    for (int r = 2; r >= 0; r--) {
                         double t = w[r];
                         for (int k = r + 1; k < 3; k++) t -= Ci[k + 3 * r] * x[k];
                         x[r] = t / Ci[r + 3 * r];
                    }
                    for (int c = 0; c < 3; c++) Z(i, c) = x[c];
               }
          }
     }
     return Z;
}

// X' L X = sum_{i~j} (x_i - x_j)(x_i - x_j)' (3 x 3, cada arista una vez) ----------
//' @rdname barrido_gmrf_rgb
//' @export
// [[Rcpp::export]]
NumericMatrix cruz_dif_rgb(NumericMatrix X, IntegerVector Ap, IntegerVector Ai) {
     const int P = X.nrow();
     NumericMatrix S(3, 3);
     for (int i = 0; i < P; i++)
          for (int k = Ap[i]; k < Ap[i + 1]; k++) {
               int j = Ai[k];
               if (j <= i) continue;
               double e[3];
               for (int c = 0; c < 3; c++) e[c] = X(i, c) - X(j, c);
               for (int r = 0; r < 3; r++)
                    for (int c = 0; c < 3; c++) S(r, c) += e[r] * e[c];
          }
     return S;
}
