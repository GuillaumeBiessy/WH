#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix create_P_compact_cpp(int p, int q) {

  std::vector<double> b(q + 1);
  b[0] = 1.0;
  for (int k = 1; k <= q; ++k)
    b[k] = - b[k - 1] * (q + 1 - k) / k;

  NumericMatrix C(q + 1, p);
  for (int i = 0; i < p - q; ++i) {
    int k_max = std::min(q, p - 1 - i);
    for (int k = 0; k <= k_max; ++k) {
      double bk = b[k];
      for (int l = k; l <= k_max; ++l) {
        C(q + k - l, i + l) += bk * b[l];
      }
    }
  }
  return C;
}

// In-place solve of R x = b (transpose = false) or R'x = b (transpose = true), R upper triangular with
// band q in compact storage, R(i, j) = C(q + i - j, j). x holds b on entry.
static void solve_upper_compact(const NumericMatrix& C, double* x, bool transpose) {

  const int p = C.ncol();
  const int q = C.nrow() - 1;

  if (transpose) {
    for (int i = 0; i < p; ++i) {
      double sum = 0.0;
      for (int j = std::max(i - q, 0); j < i; ++j) sum += C(q + j - i, i) * x[j];
      x[i] = (x[i] - sum) / C(q, i);
    }
  } else {
    for (int i = p - 1; i >= 0; --i) {
      double sum = 0.0;
      const int j_max = std::min(i + q, p - 1);
      for (int j = i + 1; j <= j_max; ++j) sum += C(q + i - j, j) * x[j];
      x[i] = (x[i] - sum) / C(q, i);
    }
  }
}

// [[Rcpp::export]]
NumericVector backsolve_compact_cpp(const NumericMatrix& C, const NumericVector& b, bool transpose = false) {

  // the solve writes ncol(C) values: a shorter b would be overrun, a longer one left partly unsolved
  if (b.size() != C.ncol()) stop("Length of b and dimension of the triangular factor do not match");
  NumericVector x(b.begin(), b.end()); // values only, no attributes (as in 2.0.0)
  solve_upper_compact(C, x.begin(), transpose);
  return x;
}

// Selected inverse (Takahashi et al., 1973; Hutchinson and de Hoog, 1985). C holds the upper Cholesky
// factor R of A = R'R in compact band storage, R(i, j) = C(q + i - j, j) for i <= j <= i + q. The band of
// Sigma = A^{-1} is computed from the last row upwards, using Sigma = R^{-1} R^{-T}:
//   Sigma(i, j) = - sum_{k = i+1}^{i+q} R(i, k) Sigma(k, j) / R(i, i)          for i < j <= i + q
//   Sigma(i, i) = (1 / R(i, i) - sum_{k = i+1}^{i+q} R(i, k) Sigma(k, i)) / R(i, i)
// Every Sigma(k, j) needed lies in the band, so the cost is O(p q^2) and the memory O(p q).
// The result uses the same compact storage as C.

// [[Rcpp::export]]
NumericMatrix band_inverse_compact_cpp(const NumericMatrix& C) {

  const int p = C.ncol();
  const int q = C.nrow() - 1;
  NumericMatrix S(q + 1, p);

  for (int i = p - 1; i >= 0; --i) {
    const double rii = C(q, i);
    const int k_max = std::min(i + q, p - 1);

    for (int j = k_max; j > i; --j) {
      double sum = 0.0;
      for (int k = i + 1; k <= k_max; ++k) {
        const double skj = (k <= j) ? S(q + k - j, j) : S(q + j - k, k);
        sum += C(q + i - k, k) * skj;
      }
      S(q + i - j, j) = - sum / rii;
    }

    double sum = 0.0;
    for (int k = i + 1; k <= k_max; ++k) sum += C(q + i - k, k) * S(q + i - k, k);
    S(q, i) = (1.0 / rii - sum) / rii;
  }
  return S;
}

// Diagonal of A^{-1} on selected rows only (1-based indices), Sigma_ii = |R^{-T} e_i|^2: forward substitution
// of R^T x = e_i from row i to the last row, x_k = 0 above i. O((p - i) q) time and O(q) memory per row (the q
// last values of x in a ring buffer). Unlike the selected inverse, the error does not build up along the
// recursion: used for the rows of a far 1D extrapolation, where the selected inverse loses accuracy.

// [[Rcpp::export]]
NumericVector diag_V_rows_compact_cpp(const NumericMatrix& C, const IntegerVector& rows) {

  const int p = C.ncol();
  const int q = C.nrow() - 1;
  const int n_rows = rows.size();
  NumericVector out(n_rows);
  std::vector<double> x(q + 1);

  for (int r = 0; r < n_rows; ++r) {
    const int i = rows[r] - 1;
    if (i < 0 || i >= p) Rcpp::stop("row index out of range");
    double s = 0.0;
    for (int k = i; k < p; ++k) {
      double sum = (k == i) ? 1.0 : 0.0;
      for (int l = std::max(i, k - q); l < k; ++l) sum -= C(q + l - k, k) * x[l % (q + 1)];
      const double xk = sum / C(q, k);
      x[k % (q + 1)] = xk;
      s += xk * xk;
    }
    out[r] = s;
  }
  return out;
}

// Diagonal of A^{-1} from its Cholesky factor, through the selected inverse above.

// [[Rcpp::export]]
NumericVector diag_V_compact_cpp(const NumericMatrix& C) {

  const NumericMatrix S = band_inverse_compact_cpp(C);
  return S(S.nrow() - 1, _);
}

// z += (lambda_1 P_1 (x) I + I (x) lambda_2 P_2) y on the p x n_blocs grid, y and z stored column-major,
// with p = ncol(C1) and n_blocs = ncol(C2).
static void add_prod_P_y(const double* yv, double* z, const NumericMatrix& C1, const NumericMatrix& C2) {

  const int p = C1.ncol();
  const int q1 = C1.nrow() - 1;
  const int q2 = C2.nrow() - 1;
  const int n_blocs = C2.ncol();
  auto y = [yv, p](int i, int j) { return yv[j * p + i]; };

  // Bloc 1 : ligne i fixe
  for (int i = 0; i < p; ++i) {
    const double Pii = C1(q1, i);
    for (int j = 0; j < n_blocs; ++j)
      z[j * p + i] += Pii * y(i, j);

    const int d_left  = std::min(q1, p - 1 - i);
    const int d_right = std::min(q1, i);
    const int d_sym   = std::min(d_left, d_right);

    for (int d = 1; d <= d_sym; ++d) {
      const int k_inf = i - d;
      const int k_sup = i + d;
      const double Pki = C1(q1 - d, i);
      const double Pik = C1(q1 - d, k_sup);
      for (int j = 0; j < n_blocs; ++j)
        z[j * p + i] += Pki * y(k_inf, j) + Pik * y(k_sup, j);
    }

    for (int d = d_sym + 1; d <= d_left; ++d) {
      const int k_sup = i + d;
      const double Pik = C1(q1 - d, k_sup);
      for (int j = 0; j < n_blocs; ++j)
        z[j * p + i] += Pik * y(k_sup, j);
    }

    for (int d = d_sym + 1; d <= d_right; ++d) {
      const int k_inf = i - d;
      const double Pki = C1(q1 - d, i);
      for (int j = 0; j < n_blocs; ++j)
        z[j * p + i] += Pki * y(k_inf, j);
    }
  }

  // Bloc 2 : colonne j fixe
  for (int j = 0; j < n_blocs; ++j) {
    const int offset = j * p;
    const double Pjj = C2(q2, j);

    for (int i = 0; i < p; ++i)
      z[offset + i] += Pjj * y(i, j);

    const int d_left  = std::min(q2, n_blocs - 1 - j);
    const int d_right = std::min(q2, j);
    const int d_sym   = std::min(d_left, d_right);

    for (int d = 1; d <= d_sym; ++d) {
      const int k_inf = j - d;
      const int k_sup = j + d;
      const double Pkj = C2(q2 - d, j);
      const double Pjk = C2(q2 - d, k_sup);
      for (int i = 0; i < p; ++i)
        z[offset + i] += Pkj * y(i, k_inf) + Pjk * y(i, k_sup);
    }

    for (int d = d_sym + 1; d <= d_left; ++d) {
      const int k_sup = j + d;
      const double Pjk = C2(q2 - d, k_sup);
      for (int i = 0; i < p; ++i)
        z[offset + i] += Pjk * y(i, k_sup);
    }

    for (int d = d_sym + 1; d <= d_right; ++d) {
      const int k_inf = j - d;
      const double Pkj = C2(q2 - d, j);
      for (int i = 0; i < p; ++i)
        z[offset + i] += Pkj * y(i, k_inf);
    }
  }
}

// [[Rcpp::export]]
NumericVector get_prod_P_y_compact_cpp(const NumericMatrix& y, const List& C_list) {

  const NumericMatrix& C1 = C_list[0];
  const NumericMatrix& C2 = C_list[1];
  if (y.nrow() != C1.ncol() || y.ncol() != C2.ncol()) stop("Dimensions of y and of the penalty do not match");
  NumericVector z(y.nrow() * y.ncol(), 0.0);
  add_prod_P_y(y.begin(), z.begin(), C1, C2);
  return z;
}

// Extrapolation variance of the new cells of a 2D prediction (Carballo et al., 2021), without the
// innovation term: diag(A V A') with A = - P22^{-1} P21 and V = (R'R)^{-1} the variance of the fit.
// With M = P22^{-1} P21 R^{-1} (m new cells x p observed cells), A V A' = M M' and its diagonal is the
// vector of the squared norms of the rows of M. M is never formed: it is read either
//   - row by row, one pass per new cell k: x = P22^{-1} e_k (two solves with R_22, Cholesky factor of
//     P22), w = P12 x, then (A V A')_kk = |R^{-T} w|^2;
//   - column by column, one pass per observed cell j: u = R^{-1} e_j, x = P22^{-1} P21 u, whose squares
//     are added to the m results.
// Each pass costs two solves with R_22, one with R and one product by the penalty: the loop runs over
// the smaller of the two sets (WH 2.0.0 always looped over the observed cells). Vectors of the size of the
// grid only: O(min(m, p) (m q_22 + N q)) time, O(N) memory beyond the band factors.

// [[Rcpp::export]]
NumericVector diag_V_pred_compact_cpp(const NumericMatrix& R, const List& lambda_P, const NumericMatrix& R_22,
                                      const IntegerVector& ind_fit) {

  const NumericMatrix& C1 = lambda_P[0];
  const NumericMatrix& C2 = lambda_P[1];
  const int N = C1.ncol() * C2.ncol();
  const int p = R.ncol();
  const int m = R_22.ncol();
  if (ind_fit.size() != p || p + m != N) stop("Inconsistent dimensions for the extrapolation variance");

  std::vector<int> fit_pos(p), new_pos;
  std::vector<char> is_fit(N, 0);
  for (int j = 0; j < p; ++j) {
    fit_pos[j] = ind_fit[j] - 1;
    is_fit[fit_pos[j]] = 1;
  }
  new_pos.reserve(m);
  for (int i = 0; i < N; ++i) if (!is_fit[i]) new_pos.push_back(i);

  std::vector<double> x(m), z(N), Pz(N), w(p);
  NumericVector out(m);

  if (m <= p) {
    for (int k = 0; k < m; ++k) {
      std::fill(x.begin(), x.end(), 0.0);
      x[k] = 1.0;
      solve_upper_compact(R_22, x.data(), true);
      solve_upper_compact(R_22, x.data(), false);

      std::fill(z.begin(), z.end(), 0.0);
      for (int l = 0; l < m; ++l) z[new_pos[l]] = x[l];
      std::fill(Pz.begin(), Pz.end(), 0.0);
      add_prod_P_y(z.data(), Pz.data(), C1, C2);

      for (int j = 0; j < p; ++j) w[j] = Pz[fit_pos[j]];
      solve_upper_compact(R, w.data(), true);

      double sum = 0.0;
      for (int j = 0; j < p; ++j) sum += w[j] * w[j];
      out[k] = sum;
    }
  } else {
    for (int j = 0; j < p; ++j) {
      std::fill(w.begin(), w.end(), 0.0);
      w[j] = 1.0;
      solve_upper_compact(R, w.data(), false);

      std::fill(z.begin(), z.end(), 0.0);
      for (int l = 0; l < p; ++l) z[fit_pos[l]] = w[l];
      std::fill(Pz.begin(), Pz.end(), 0.0);
      add_prod_P_y(z.data(), Pz.data(), C1, C2);

      for (int k = 0; k < m; ++k) x[k] = Pz[new_pos[k]];
      solve_upper_compact(R_22, x.data(), true);
      solve_upper_compact(R_22, x.data(), false);

      for (int k = 0; k < m; ++k) out[k] += x[k] * x[k];
    }
  }
  return out;
}

// [[Rcpp::export]]
NumericMatrix get_prod_P_K_compact_cpp(const NumericMatrix& K, const List& C_list) {

  const NumericMatrix& C1 = C_list[0];  // bloc 1
  const NumericMatrix& C2 = C_list[1];  // bloc 2

  const int n = K.nrow();

  // ----- Bloc 1 -----
  const int q1 = C1.nrow() - 1;
  const int p1 = C1.ncol();
  const int n_blocs1 = n / p1;

  // ----- Bloc 2 -----
  const int q2 = C2.nrow() - 1;
  const int n_blocs2 = C2.ncol();
  const int p2 = n / n_blocs2;

  NumericMatrix R(n, n);

  // ---------- Bloc 1 ----------
  for (int i_bloc = 0; i_bloc < n_blocs1; ++i_bloc) {
    int offset_i = i_bloc * p1;

    // Diagonal block
    {
      int offset_j = offset_i;

      for (int i = 0; i < p1; ++i) {
        int global_i = offset_i + i;
        double Pii = C1(q1, i);

        for (int j = 0; j < p1; ++j) {
          int global_j = offset_j + j;
          if (global_i <= global_j)
            R(global_i, global_j) += Pii * K(global_i, global_j);
        }

        int d_left  = std::min(q1, i);
        int d_right = std::min(q1, p1 - 1 - i);
        int d_sym   = std::min(d_left, d_right);

        for (int d = 1; d <= d_sym; ++d) {
          int gi_km = offset_i + (i - d);
          int gi_kp = offset_i + (i + d);
          double Pki = C1(q1 - d, i);
          double Pik = C1(q1 - d, i + d);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            if (gi_km <= global_j)
              R(global_i, global_j) += Pki * K(gi_km, global_j);
            if (gi_kp <= global_j)
              R(global_i, global_j) += Pik * K(gi_kp, global_j);
          }
        }

        for (int d = d_sym + 1; d <= d_left; ++d) {
          int gi_km = offset_i + (i - d);
          double Pki = C1(q1 - d, i);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            if (gi_km <= global_j)
              R(global_i, global_j) += Pki * K(gi_km, global_j);
          }
        }

        for (int d = d_sym + 1; d <= d_right; ++d) {
          int gi_kp = offset_i + (i + d);
          double Pik = C1(q1 - d, i + d);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            if (gi_kp <= global_j)
              R(global_i, global_j) += Pik * K(gi_kp, global_j);
          }
        }
      }
    }

    // Off-diagonal blocks
    for (int j_bloc = i_bloc + 1; j_bloc < n_blocs1; ++j_bloc) {
      int offset_j = j_bloc * p1;

      for (int i = 0; i < p1; ++i) {
        int global_i = offset_i + i;
        double Pii = C1(q1, i);

        for (int j = 0; j < p1; ++j) {
          int global_j = offset_j + j;
          R(global_i, global_j) += Pii * K(global_i, global_j);
        }

        int d_left  = std::min(q1, i);
        int d_right = std::min(q1, p1 - 1 - i);
        int d_sym   = std::min(d_left, d_right);

        for (int d = 1; d <= d_sym; ++d) {
          int gi_km = offset_i + (i - d);
          int gi_kp = offset_i + (i + d);
          double Pki = C1(q1 - d, i);
          double Pik = C1(q1 - d, i + d);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            R(global_i, global_j) += Pki * K(gi_km, global_j) + Pik * K(gi_kp, global_j);
          }
        }

        for (int d = d_sym + 1; d <= d_left; ++d) {
          int gi_km = offset_i + (i - d);
          double Pki = C1(q1 - d, i);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            R(global_i, global_j) += Pki * K(gi_km, global_j);
          }
        }

        for (int d = d_sym + 1; d <= d_right; ++d) {
          int gi_kp = offset_i + (i + d);
          double Pik = C1(q1 - d, i + d);

          for (int j = 0; j < p1; ++j) {
            int global_j = offset_j + j;
            R(global_i, global_j) += Pik * K(gi_kp, global_j);
          }
        }
      }
    }
  }

  // ---------- Bloc 2 ----------
  for (int i = 0; i < n_blocs2; ++i) {
    int offset_i = i * p2;

    int d_left  = std::min(q2, i);
    int d_right = std::min(q2, n_blocs2 - 1 - i);
    int d_sym   = std::min(d_left, d_right);

    double coeff_diag = C2(q2, i);
    for (int row = 0; row < p2; ++row) {
      int row_i = offset_i + row;
      for (int col = row_i; col < n; ++col) {
        R(row_i, col) += coeff_diag * K(row_i, col);
      }
    }

    for (int d = 1; d <= d_sym; ++d) {
      int k1 = i - d;
      int k2 = i + d;
      int offset_k1 = k1 * p2;
      int offset_k2 = k2 * p2;
      double coeff_k1 = C2(q2 - d, i);
      double coeff_k2 = C2(q2 - d, k2);

      for (int row = 0; row < p2; ++row) {
        int row_i = offset_i + row;
        int row_k1 = offset_k1 + row;
        int row_k2 = offset_k2 + row;

        for (int col = row_k1; col < n; ++col)
          R(row_i, col) += coeff_k1 * K(row_k1, col);

        for (int col = row_k2; col < n; ++col)
          R(row_i, col) += coeff_k2 * K(row_k2, col);
      }
    }

    for (int d = d_sym + 1; d <= d_left; ++d) {
      int k1 = i - d;
      int offset_k1 = k1 * p2;
      double coeff = C2(q2 - d, i);

      for (int row = 0; row < p2; ++row) {
        int row_i = offset_i + row;
        int row_k1 = offset_k1 + row;

        for (int col = row_k1; col < n; ++col)
          R(row_i, col) += coeff * K(row_k1, col);
      }
    }

    for (int d = d_sym + 1; d <= d_right; ++d) {
      int k2 = i + d;
      int offset_k2 = k2 * p2;
      double coeff = C2(q2 - d, k2);

      for (int row = 0; row < p2; ++row) {
        int row_i = offset_i + row;
        int row_k2 = offset_k2 + row;

        for (int col = row_k2; col < n; ++col)
          R(row_i, col) += coeff * K(row_k2, col);
      }
    }
  }
  return R;
}

// [[Rcpp::export]]
NumericMatrix submatrix_compact_cpp(const NumericMatrix& C, const IntegerVector& drop_indices) {

  int q = C.nrow() - 1;
  int n = C.ncol();

  LogicalVector drop_flags(n, false);
  for (int idx : drop_indices) {
    drop_flags[idx - 1] = true;  // 1-based → 0-based
  }

  std::vector<int> keep_cols;
  for (int j = 0; j < n; ++j) {
    if (!drop_flags[j]) keep_cols.push_back(j);
  }

  int n_new = keep_cols.size();
  NumericMatrix C_new(q + 1, n_new);

  // Pré-calcul de i_shift
  std::vector<int> i_shift(n + 1, 0);
  int pos = 0;
  for (int i = 0; i <= n; ++i) {
    while (pos < drop_indices.size() && drop_indices[pos] <= i)
      ++pos;
    i_shift[i] = pos;
  }

  for (int jj = 0; jj < n_new; ++jj) {
    int j = keep_cols[jj];
    for (int r = 0; r <= q; ++r) {

      int i = j - (q - r);
      if (i < 0 || drop_flags[i]) continue;

      int i_new = i + 1 - i_shift[i + 1];
      int r_new = q - (jj + 1 - i_new);

      if (r_new >= 0 && r_new <= q) {
        C_new(r_new, jj) = C(r, j);
      }
    }
  }
  return C_new;
}


