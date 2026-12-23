## Fast single-cell LMM eGene scan with subject random intercept
##
## Model for one gene:
##   y = X beta + z_k gamma_k + S b + e
##   b ~ N(0, sigma_b^2 I), e ~ N(0, sigma_e^2 I)
##
## The heavy SNP scan is implemented in Rcpp. Genotypes are subject-level
## m x q, not expanded to cells.

suppressPackageStartupMessages({
  library(Rcpp)
})

sourceCpp(code = '
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

static std::vector<double> chol_decomp(const NumericMatrix& A) {
  int p = A.nrow();
  std::vector<double> L(p * p, 0.0);
  for (int i = 0; i < p; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A(i, j);
      for (int k = 0; k < j; ++k) s -= L[i + k * p] * L[j + k * p];
      if (i == j) {
        if (s <= 1e-12) s = 1e-12;
        L[i + j * p] = std::sqrt(s);
      } else {
        L[i + j * p] = s / L[j + j * p];
      }
    }
  }
  return L;
}

static std::vector<double> chol_solve_vec(const std::vector<double>& L,
                                          const std::vector<double>& b,
                                          int p) {
  std::vector<double> y(p), x(p);
  for (int i = 0; i < p; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= L[i + k * p] * y[k];
    y[i] = s / L[i + i * p];
  }
  for (int i = p - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < p; ++k) s -= L[k + i * p] * x[k];
    x[i] = s / L[i + i * p];
  }
  return x;
}

// [[Rcpp::export]]
List lmm_scan_subject_ri_cpp(const NumericVector& y,
                             const NumericMatrix& X,
                             const NumericMatrix& G_subj,
                             const IntegerVector& subject,
                             const double lambda,
                             const bool return_p = true) {
  int n = y.size();
  int p = X.ncol();
  int m = G_subj.nrow();
  int q = G_subj.ncol();

  if (X.nrow() != n) stop("X must have nrow equal to length(y)");
  if (subject.size() != n) stop("subject must have length(y)");
  if (lambda < 0.0) stop("lambda must be non-negative");

  std::vector<int> ni(m, 0);
  std::vector<double> sum_y(m, 0.0), sum_y2(m, 0.0);
  std::vector<double> sum_X(m * p, 0.0);
  std::vector<double> sum_Xy(m * p, 0.0);
  std::vector<double> sum_XX(m * p * p, 0.0);

  for (int c = 0; c < n; ++c) {
    int i = subject[c] - 1;
    if (i < 0 || i >= m) stop("subject must be 1-based integers in 1..nrow(G_subj)");
    double yc = y[c];
    ni[i] += 1;
    sum_y[i] += yc;
    sum_y2[i] += yc * yc;
    for (int a = 0; a < p; ++a) {
      double xa = X(c, a);
      sum_X[i + a * m] += xa;
      sum_Xy[i + a * m] += xa * yc;
      for (int b = 0; b < p; ++b) {
        sum_XX[i + (a + b * p) * m] += xa * X(c, b);
      }
    }
  }

  std::vector<double> w(m);
  for (int i = 0; i < m; ++i) {
    if (ni[i] <= 0) stop("every row of G_subj must have at least one cell");
    w[i] = 1.0 / (1.0 + lambda * ni[i]);
  }

  NumericMatrix XHX(p, p);
  std::vector<double> XHy(p, 0.0);
  double yHy = 0.0;

  for (int i = 0; i < m; ++i) {
    yHy += sum_y2[i] - lambda * sum_y[i] * sum_y[i] * w[i];
    for (int a = 0; a < p; ++a) {
      XHy[a] += sum_Xy[i + a * m] -
        lambda * sum_X[i + a * m] * sum_y[i] * w[i];
      for (int b = 0; b < p; ++b) {
        XHX(a, b) += sum_XX[i + (a + b * p) * m] -
          lambda * sum_X[i + a * m] * sum_X[i + b * m] * w[i];
      }
    }
  }

  std::vector<double> L = chol_decomp(XHX);
  std::vector<double> beta = chol_solve_vec(L, XHy, p);

  double yPy = yHy;
  for (int a = 0; a < p; ++a) yPy -= XHy[a] * beta[a];
  if (yPy < 0.0 && yPy > -1e-8) yPy = 0.0;

  NumericVector r(q), tstat(q), pval(q);
  int df = n - p - 1;

  for (int k = 0; k < q; ++k) {
    double zHy = 0.0;
    double zHz = 0.0;
    std::vector<double> zHX(p, 0.0);

    for (int i = 0; i < m; ++i) {
      double g = G_subj(i, k);
      if (!R_finite(g)) continue;
      zHy += g * sum_y[i] * w[i];
      zHz += ni[i] * g * g * w[i];
      for (int a = 0; a < p; ++a) {
        zHX[a] += g * sum_X[i + a * m] * w[i];
      }
    }

    double zPy = zHy;
    for (int a = 0; a < p; ++a) zPy -= zHX[a] * beta[a];

    std::vector<double> v = chol_solve_vec(L, zHX, p);
    double zPz = zHz;
    for (int a = 0; a < p; ++a) zPz -= zHX[a] * v[a];
    if (zPz < 0.0 && zPz > -1e-8) zPz = 0.0;

    double denom = std::sqrt(std::max(0.0, zPz) * std::max(0.0, yPy));
    if (denom <= 0.0 || !R_finite(denom)) {
      r[k] = NA_REAL;
      tstat[k] = NA_REAL;
      pval[k] = NA_REAL;
      continue;
    }

    double rr = zPy / denom;
    if (rr >  1.0) rr =  1.0;
    if (rr < -1.0) rr = -1.0;
    r[k] = rr;

    if (return_p && df > 0) {
      double abs_r = std::fabs(rr);
      double den_t = std::max(1e-15, 1.0 - abs_r * abs_r);
      double tt = rr * std::sqrt((double)df / den_t);
      tstat[k] = tt;
      pval[k] = 2.0 * R::pt(-std::fabs(tt), (double)df, true, false);
    } else {
      tstat[k] = NA_REAL;
      pval[k] = NA_REAL;
    }
  }

  double T_gene = NA_REAL;
  for (int k = 0; k < q; ++k) {
    if (R_finite(r[k])) {
      double ar = std::fabs(r[k]);
      if (!R_finite(T_gene) || ar > T_gene) T_gene = ar;
    }
  }

  return List::create(
    _["r"] = r,
    _["t"] = tstat,
    _["p"] = pval,
    _["T_gene"] = T_gene,
    _["lambda"] = lambda,
    _["yPy"] = yPy,
    _["df"] = df,
    _["method"] = "cpp_loop"
  );
}

// [[Rcpp::export]]
List lmm_subject_ri_precompute_cpp(const NumericVector& y,
                                   const NumericMatrix& X,
                                   const IntegerVector& subject,
                                   const int m,
                                   const double lambda) {
  int n = y.size();
  int p = X.ncol();

  if (X.nrow() != n) stop("X must have nrow equal to length(y)");
  if (subject.size() != n) stop("subject must have length(y)");
  if (m <= 0) stop("m must be positive");
  if (lambda < 0.0) stop("lambda must be non-negative");

  std::vector<int> ni_int(m, 0);
  std::vector<double> sum_y(m, 0.0), sum_y2(m, 0.0);
  NumericMatrix sum_X(m, p);
  std::vector<double> sum_Xy(m * p, 0.0);
  std::vector<double> sum_XX(m * p * p, 0.0);

  for (int c = 0; c < n; ++c) {
    int i = subject[c] - 1;
    if (i < 0 || i >= m) stop("subject must be 1-based integers in 1..m");
    double yc = y[c];
    ni_int[i] += 1;
    sum_y[i] += yc;
    sum_y2[i] += yc * yc;
    for (int a = 0; a < p; ++a) {
      double xa = X(c, a);
      sum_X(i, a) += xa;
      sum_Xy[i + a * m] += xa * yc;
      for (int b = 0; b < p; ++b) {
        sum_XX[i + (a + b * p) * m] += xa * X(c, b);
      }
    }
  }

  NumericVector ni(m), w(m), wy(m), wz(m);
  NumericMatrix WX(m, p);
  for (int i = 0; i < m; ++i) {
    if (ni_int[i] <= 0) stop("every subject row must have at least one cell");
    ni[i] = ni_int[i];
    w[i] = 1.0 / (1.0 + lambda * ni_int[i]);
    wy[i] = sum_y[i] * w[i];
    wz[i] = ni_int[i] * w[i];
    for (int a = 0; a < p; ++a) {
      WX(i, a) = sum_X(i, a) * w[i];
    }
  }

  NumericMatrix XHX(p, p);
  NumericVector XHy(p);
  double yHy = 0.0;

  for (int i = 0; i < m; ++i) {
    yHy += sum_y2[i] - lambda * sum_y[i] * sum_y[i] * w[i];
    for (int a = 0; a < p; ++a) {
      XHy[a] += sum_Xy[i + a * m] -
        lambda * sum_X(i, a) * sum_y[i] * w[i];
      for (int b = 0; b < p; ++b) {
        XHX(a, b) += sum_XX[i + (a + b * p) * m] -
          lambda * sum_X(i, a) * sum_X(i, b) * w[i];
      }
    }
  }

  return List::create(
    _["ni"] = ni,
    _["w"] = w,
    _["wy"] = wy,
    _["WX"] = WX,
    _["wz"] = wz,
    _["XHX"] = XHX,
    _["XHy"] = XHy,
    _["yHy"] = yHy,
    _["df"] = n - p - 1
  );
}
')

estimate_lambda_anova <- function(y, X, subject) {
  subject <- as.integer(factor(subject))
  fit <- lm.fit(x = X, y = y)
  r <- as.numeric(fit$residuals)

  n <- length(r)
  m <- max(subject)
  ni <- tabulate(subject, nbins = m)
  sum_r <- rowsum(r, subject, reorder = FALSE)[, 1]
  mean_r <- sum_r / ni

  ssw <- sum((r - mean_r[subject])^2)
  sst <- sum(r^2)
  ssb <- max(0, sst - ssw)

  dfw <- n - m
  dfb <- m - 1
  if (dfw <= 0 || dfb <= 0) return(0)

  msw <- ssw / dfw
  msb <- ssb / dfb

  n0 <- (sum(ni) - sum(ni^2) / sum(ni)) / (m - 1)
  sigma_e2 <- msw
  sigma_b2 <- (msb - msw) / n0
  if (!is.finite(sigma_b2) || sigma_b2 < 0 || sigma_e2 <= 0) return(0)

  sigma_b2 / sigma_e2
}

chol_solve_matrix <- function(A, B) {
  R <- tryCatch(chol(A), error = function(e) NULL)
  if (is.null(R)) {
    return(qr.solve(A, B))
  }
  backsolve(R, forwardsolve(t(R), B))
}

residualize_matrix <- function(A, X) {
  A <- as.matrix(A)
  X <- as.matrix(X)
  A - X %*% chol_solve_matrix(crossprod(X), crossprod(X, A))
}

residualize_vector <- function(y, X) {
  as.numeric(residualize_matrix(matrix(y, ncol = 1), X))
}

estimate_lambda_rehe_kinship <- function(y, X, K) {
  ## Restricted Haseman-Elston / REHE moment estimator for
  ## Var(y) = sigma_g^2 K + sigma_e^2 I after removing fixed effects X.
  y <- as.numeric(y)
  X <- as.matrix(X)
  K <- as.matrix(K)
  stopifnot(nrow(K) == length(y), ncol(K) == length(y), nrow(X) == length(y))

  r <- residualize_vector(y, X)
  MK <- residualize_matrix(K, X)
  df <- length(y) - qr(X)$rank

  q1 <- as.numeric(crossprod(r, K %*% r))
  q2 <- as.numeric(crossprod(r))
  tr_KM <- sum(diag(MK))
  tr_KMKM <- sum(t(MK) * MK)

  A <- matrix(c(tr_KMKM, tr_KM, tr_KM, df), 2, 2)
  b <- c(q1, q2)
  vc <- tryCatch(as.numeric(solve(A, b)), error = function(e) c(0, q2 / max(1, df)))
  sigma_g2 <- max(0, vc[1])
  sigma_e2 <- max(.Machine$double.eps, vc[2])
  sigma_g2 / sigma_e2
}

estimate_lambda_rehe_lowrank <- function(y, X, Z_re) {
  ## REHE moment estimator for Var(y) = sigma_u^2 Z_re Z_re^T + sigma_e^2 I.
  ## This avoids constructing the dense n x n covariance matrix.
  y <- as.numeric(y)
  X <- as.matrix(X)
  Z_re <- as.matrix(Z_re)
  stopifnot(nrow(Z_re) == length(y), nrow(X) == length(y))

  r <- residualize_vector(y, X)
  Zr <- residualize_matrix(Z_re, X)
  df <- length(y) - qr(X)$rank

  ztr <- crossprod(Z_re, r)
  q1 <- as.numeric(crossprod(ztr))
  q2 <- as.numeric(crossprod(r))
  B <- crossprod(Zr)
  tr_KM <- sum(Zr * Zr)
  tr_KMKM <- sum(B * B)

  A <- matrix(c(tr_KMKM, tr_KM, tr_KM, df), 2, 2)
  b <- c(q1, q2)
  vc <- tryCatch(as.numeric(solve(A, b)), error = function(e) c(0, q2 / max(1, df)))
  sigma_u2 <- max(0, vc[1])
  sigma_e2 <- max(.Machine$double.eps, vc[2])
  sigma_u2 / sigma_e2
}

lmm_partial_scan_from_inner <- function(XHX, XHy, yHy, GHX, GHy, GHG,
                                        df, lambda, method, return_p = TRUE,
                                        snp_names = NULL) {
  XHX <- as.matrix(XHX)
  XHy <- as.numeric(XHy)
  GHX <- as.matrix(GHX)
  GHy <- as.numeric(GHy)
  GHG <- as.numeric(GHG)

  beta <- as.numeric(chol_solve_matrix(XHX, XHy))
  yPy <- as.numeric(yHy - crossprod(XHy, beta))
  if (yPy < 0 && yPy > -1e-8) yPy <- 0

  GPy <- GHy - as.numeric(GHX %*% beta)
  v <- chol_solve_matrix(XHX, t(GHX))
  GPG <- GHG - colSums(t(GHX) * v)
  GPG[GPG < 0 & GPG > -1e-8] <- 0

  denom <- sqrt(pmax(0, GPG) * max(0, yPy))
  r <- GPy / denom
  r[!is.finite(r) | denom <= 0] <- NA_real_
  r <- pmax(-1, pmin(1, r))

  if (return_p && df > 0) {
    den_t <- pmax(1e-15, 1 - r^2)
    tstat <- r * sqrt(df / den_t)
    pval <- 2 * pt(-abs(tstat), df = df)
  } else {
    tstat <- rep(NA_real_, length(r))
    pval <- rep(NA_real_, length(r))
  }

  if (!is.null(snp_names)) {
    names(r) <- names(tstat) <- names(pval) <- snp_names
  }

  T_gene <- suppressWarnings(max(abs(r), na.rm = TRUE))
  if (!is.finite(T_gene)) T_gene <- NA_real_

  list(
    r = r,
    t = tstat,
    p = pval,
    T_gene = T_gene,
    lambda = lambda,
    yPy = yPy,
    df = df,
    beta = beta,
    method = method
  )
}

scan_one_gene_lmm_kinship <- function(y, X, G, K, lambda = NULL,
                                      eig = NULL, return_p = TRUE) {
  ## Kinship LMM:
  ## y = X beta + SNP gamma + u + e, u ~ N(0, sigma_g^2 K).
  ## Acceleration: K = U diag(d) U^T, then all H^-1 inner products are
  ## weighted sums in the eigenspace with weights 1 / (1 + lambda d).
  y <- as.numeric(y)
  X <- as.matrix(X)
  G <- as.matrix(G)
  K <- as.matrix(K)
  stopifnot(nrow(X) == length(y), nrow(G) == length(y),
            nrow(K) == length(y), ncol(K) == length(y))
  if (anyNA(G)) stop("G contains missing values; impute or filter genotypes first.")

  if (is.null(lambda)) {
    lambda <- estimate_lambda_rehe_kinship(y, X, K)
  }
  if (is.null(eig)) {
    eig <- eigen(K, symmetric = TRUE)
  }
  d <- pmax(as.numeric(eig$values), 0)
  U <- eig$vectors
  w <- 1 / (1 + lambda * d)

  yt <- as.numeric(crossprod(U, y))
  Xt <- crossprod(U, X)
  Gt <- crossprod(U, G)

  XHX <- crossprod(Xt, Xt * w)
  XHy <- as.numeric(crossprod(Xt, yt * w))
  yHy <- sum(w * yt * yt)
  GHX <- crossprod(Gt, Xt * w)
  GHy <- as.numeric(crossprod(Gt, yt * w))
  GHG <- colSums((Gt * Gt) * w)
  df <- length(y) - qr(X)$rank - 1

  lmm_partial_scan_from_inner(
    XHX = XHX, XHy = XHy, yHy = yHy,
    GHX = GHX, GHy = GHy, GHG = GHG,
    df = df, lambda = lambda, method = "kinship_rehe_eigen",
    return_p = return_p, snp_names = colnames(G)
  )
}

scan_one_gene_lmm_lowrank <- function(y, X, G, Z_re, lambda = NULL,
                                      return_p = TRUE) {
  ## Low-rank random effect LMM:
  ## y = X beta + SNP gamma + Z_re b + e, b ~ N(0, sigma_u^2 I).
  ## Acceleration: H^-1 = I - lambda Z_re (I + lambda Z_re^T Z_re)^-1 Z_re^T.
  y <- as.numeric(y)
  X <- as.matrix(X)
  G <- as.matrix(G)
  Z_re <- as.matrix(Z_re)
  stopifnot(nrow(X) == length(y), nrow(G) == length(y),
            nrow(Z_re) == length(y))
  if (anyNA(G)) stop("G contains missing values; impute or filter genotypes first.")

  if (is.null(lambda)) {
    lambda <- estimate_lambda_rehe_lowrank(y, X, Z_re)
  }

  A <- diag(ncol(Z_re)) + lambda * crossprod(Z_re)
  Zy <- as.numeric(crossprod(Z_re, y))
  ZX <- crossprod(Z_re, X)
  ZG <- crossprod(Z_re, G)

  Ainv_Zy <- as.numeric(chol_solve_matrix(A, Zy))
  Ainv_ZX <- chol_solve_matrix(A, ZX)
  Ainv_ZG <- chol_solve_matrix(A, ZG)

  XHX <- crossprod(X) - lambda * crossprod(ZX, Ainv_ZX)
  XHy <- as.numeric(crossprod(X, y) - lambda * crossprod(ZX, Ainv_Zy))
  yHy <- as.numeric(crossprod(y) - lambda * crossprod(Zy, Ainv_Zy))
  GHX <- crossprod(G, X) - lambda * crossprod(ZG, Ainv_ZX)
  GHy <- as.numeric(crossprod(G, y) - lambda * crossprod(ZG, Ainv_Zy))
  GHG <- colSums(G * G) - lambda * colSums(ZG * Ainv_ZG)
  df <- length(y) - qr(X)$rank - 1

  lmm_partial_scan_from_inner(
    XHX = XHX, XHy = XHy, yHy = yHy,
    GHX = GHX, GHy = GHy, GHG = GHG,
    df = df, lambda = lambda, method = "lowrank_rehe_woodbury",
    return_p = return_p, snp_names = colnames(G)
  )
}

scan_one_gene_lmm_loop <- function(y, X, G_subj, subject, lambda = NULL) {
  stopifnot(is.matrix(X), is.matrix(G_subj))
  subject <- as.integer(factor(subject))
  if (is.null(lambda)) {
    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)
  }
  lmm_scan_subject_ri_cpp(
    y = as.numeric(y),
    X = X,
    G_subj = G_subj,
    subject = subject,
    lambda = lambda,
    return_p = TRUE
  )
}

scan_one_gene_lmm_matrixized <- function(y, X, G_subj, subject, lambda = NULL,
                                         return_p = TRUE) {
  stopifnot(is.matrix(X), is.matrix(G_subj))
  if (anyNA(G_subj)) {
    stop("G_subj contains missing values; impute or filter genotypes before matrixized scan.")
  }

  y <- as.numeric(y)
  X <- as.matrix(X)
  G_subj <- as.matrix(G_subj)
  subject <- as.integer(factor(subject))
  m <- nrow(G_subj)
  q <- ncol(G_subj)
  p <- ncol(X)

  if (is.null(lambda)) {
    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)
  }

  pre <- lmm_subject_ri_precompute_cpp(
    y = y,
    X = X,
    subject = subject,
    m = m,
    lambda = lambda
  )

  XHX <- pre$XHX
  XHy <- as.numeric(pre$XHy)
  beta <- as.numeric(chol_solve_matrix(XHX, XHy))
  yPy <- as.numeric(pre$yHy - crossprod(XHy, beta))
  if (yPy < 0 && yPy > -1e-8) yPy <- 0

  ## Fully vectorized cis-SNP block:
  ## zHy_all = t(G) %*% (sum_y_i / (1 + lambda n_i))
  ## zHX_all = t(G) %*% (sum_X_i / (1 + lambda n_i))
  ## zHz_all = t(G^2) %*% (n_i / (1 + lambda n_i))
  zHy <- as.numeric(crossprod(G_subj, pre$wy))
  zHX <- crossprod(G_subj, pre$WX)
  zHz <- as.numeric(crossprod(G_subj * G_subj, pre$wz))

  zPy <- zHy - as.numeric(zHX %*% beta)
  v <- chol_solve_matrix(XHX, t(zHX))
  zPz <- zHz - colSums(t(zHX) * v)
  zPz[zPz < 0 & zPz > -1e-8] <- 0

  denom <- sqrt(pmax(0, zPz) * max(0, yPy))
  r <- zPy / denom
  r[!is.finite(r) | denom <= 0] <- NA_real_
  r <- pmax(-1, pmin(1, r))

  df <- pre$df
  if (return_p && df > 0) {
    den_t <- pmax(1e-15, 1 - r^2)
    tstat <- r * sqrt(df / den_t)
    pval <- 2 * pt(-abs(tstat), df = df)
  } else {
    tstat <- rep(NA_real_, q)
    pval <- rep(NA_real_, q)
  }

  if (!is.null(colnames(G_subj))) {
    names(r) <- names(tstat) <- names(pval) <- colnames(G_subj)
  }

  T_gene <- suppressWarnings(max(abs(r), na.rm = TRUE))
  if (!is.finite(T_gene)) T_gene <- NA_real_

  list(
    r = r,
    t = tstat,
    p = pval,
    T_gene = T_gene,
    lambda = lambda,
    yPy = yPy,
    df = df,
    beta = beta,
    method = "matrixized_crossprod"
  )
}

scan_one_gene_lmm <- function(y, X, G_subj, subject, lambda = NULL,
                              engine = c("matrixized", "cpp_loop")) {
  engine <- match.arg(engine)
  if (engine == "matrixized") {
    return(scan_one_gene_lmm_matrixized(
      y = y, X = X, G_subj = G_subj, subject = subject, lambda = lambda
    ))
  }
  scan_one_gene_lmm_loop(
    y = y, X = X, G_subj = G_subj, subject = subject, lambda = lambda
  )
}

scan_one_gene_lmm_unified <- function(y, X, G,
                                      random = c("subject_ri", "kinship", "lowrank"),
                                      subject = NULL, K = NULL, Z_re = NULL,
                                      lambda = NULL,
                                      subject_engine = c("matrixized", "cpp_loop"),
                                      eig = NULL) {
  random <- match.arg(random)
  subject_engine <- match.arg(subject_engine)
  if (random == "subject_ri") {
    if (is.null(subject)) stop("subject is required for random = 'subject_ri'.")
    return(scan_one_gene_lmm(
      y = y, X = X, G_subj = G, subject = subject,
      lambda = lambda, engine = subject_engine
    ))
  }
  if (random == "kinship") {
    if (is.null(K)) stop("K is required for random = 'kinship'.")
    return(scan_one_gene_lmm_kinship(
      y = y, X = X, G = G, K = K, lambda = lambda, eig = eig
    ))
  }
  if (is.null(Z_re)) stop("Z_re is required for random = 'lowrank'.")
  scan_one_gene_lmm_lowrank(
    y = y, X = X, G = G, Z_re = Z_re, lambda = lambda
  )
}

validate_matrixized_vs_loop <- function(y, X, G_subj, subject, lambda = NULL,
                                        tol = 1e-8) {
  subject <- as.integer(factor(subject))
  if (is.null(lambda)) {
    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)
  }
  fit_mat <- scan_one_gene_lmm_matrixized(y, X, G_subj, subject, lambda = lambda)
  fit_loop <- scan_one_gene_lmm_loop(y, X, G_subj, subject, lambda = lambda)

  data.frame(
    lambda = lambda,
    max_abs_r_diff = max(abs(fit_mat$r - fit_loop$r), na.rm = TRUE),
    max_abs_p_diff = max(abs(fit_mat$p - fit_loop$p), na.rm = TRUE),
    T_gene_matrixized = fit_mat$T_gene,
    T_gene_loop = fit_loop$T_gene,
    top_snp_matrixized = which.max(abs(fit_mat$r)),
    top_snp_loop = which.max(abs(fit_loop$r)),
    top_match = which.max(abs(fit_mat$r)) == which.max(abs(fit_loop$r)),
    pass = max(abs(fit_mat$r - fit_loop$r), na.rm = TRUE) < tol
  )
}

scan_many_genes_lmm <- function(Y, X, G_list, subject, lambda = NULL,
                                engine = c("matrixized", "cpp_loop")) {
  ## Y: n_cells x n_genes expression matrix
  ## G_list: list of subject-level cis-genotype matrices, one m x q_j per gene
  engine <- match.arg(engine)
  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))
  out <- vector("list", ncol(Y))
  for (j in seq_len(ncol(Y))) {
    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL
    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]
    out[[j]] <- scan_one_gene_lmm(
      y = Y[, j],
      X = X,
      G_subj = G_list[[j]],
      subject = subject,
      lambda = lam_j,
      engine = engine
    )
  }
  names(out) <- colnames(Y)
  out
}

scan_many_genes_lmm_kinship <- function(Y, X, G_list, K, lambda = NULL,
                                        eig = NULL) {
  ## Y: n_samples x n_genes expression matrix
  ## G_list: list of n_samples x q_j cis-genotype matrices
  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))
  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)
  out <- vector("list", ncol(Y))
  for (j in seq_len(ncol(Y))) {
    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL
    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]
    out[[j]] <- scan_one_gene_lmm_kinship(
      y = Y[, j], X = X, G = G_list[[j]], K = K,
      lambda = lam_j, eig = eig
    )
  }
  names(out) <- colnames(Y)
  out
}

scan_many_genes_lmm_lowrank <- function(Y, X, G_list, Z_re, lambda = NULL) {
  ## Y: n_samples x n_genes expression matrix
  ## G_list: list of n_samples x q_j cis-genotype matrices
  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))
  out <- vector("list", ncol(Y))
  for (j in seq_len(ncol(Y))) {
    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL
    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]
    out[[j]] <- scan_one_gene_lmm_lowrank(
      y = Y[, j], X = X, G = G_list[[j]], Z_re = Z_re,
      lambda = lam_j
    )
  }
  names(out) <- colnames(Y)
  out
}

contrastive_fdr <- function(T_obs, T_perm, alpha = 0.05, conservative = TRUE) {
  T_obs <- as.numeric(T_obs)
  T_perm <- as.matrix(T_perm)
  T_obs <- T_obs[is.finite(T_obs)]
  T_perm[!is.finite(T_perm)] <- NA_real_
  thresholds <- sort(unique(T_obs), decreasing = TRUE)

  tab <- data.frame(
    threshold = thresholds,
    observed = NA_integer_,
    background = NA_real_,
    fdr = NA_real_
  )

  for (i in seq_along(thresholds)) {
    t <- thresholds[i]
    obs <- sum(T_obs >= t)
    bg <- mean(colSums(T_perm >= t, na.rm = TRUE))
    if (conservative) {
      tab$fdr[i] <- (1 + bg) / max(1, obs)
    } else {
      tab$fdr[i] <- bg / max(1, obs)
    }
    tab$observed[i] <- obs
    tab$background[i] <- bg
  }

  ok <- which(tab$fdr <= alpha)
  cutoff <- if (length(ok)) min(tab$threshold[ok]) else Inf
  list(
    table = tab,
    cutoff = cutoff,
    significant = T_obs >= cutoff,
    qvalue = vapply(T_obs, function(x) {
      min(tab$fdr[tab$threshold <= x], na.rm = TRUE)
    }, numeric(1))
  )
}

subject_level_permute_G <- function(G_subj) {
  G_subj[sample.int(nrow(G_subj)), , drop = FALSE]
}

permute_rows_within_blocks <- function(G, blocks = NULL) {
  G <- as.matrix(G)
  if (is.null(blocks)) {
    return(G[sample.int(nrow(G)), , drop = FALSE])
  }
  if (length(blocks) != nrow(G)) {
    stop("blocks must have length equal to nrow(G).")
  }
  idx <- seq_len(nrow(G))
  split_idx <- split(idx, blocks)
  perm <- idx
  for (s in split_idx) {
    perm[s] <- sample(s, length(s), replace = FALSE)
  }
  G[perm, , drop = FALSE]
}

permutation_T_for_many_genes <- function(Y, X, G_list, subject, B = 20,
                                         lambda = NULL, seed = 1,
                                         engine = c("matrixized", "cpp_loop")) {
  engine <- match.arg(engine)
  set.seed(seed)
  p <- ncol(Y)
  T_perm <- matrix(NA_real_, nrow = p, ncol = B)
  rownames(T_perm) <- colnames(Y)

  for (b in seq_len(B)) {
    for (j in seq_len(p)) {
      Gp <- subject_level_permute_G(G_list[[j]])
      lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL
      if (!is.null(lambda) && length(lambda) == p) lam_j <- lambda[j]
      T_perm[j, b] <- scan_one_gene_lmm(
        y = Y[, j], X = X, G_subj = Gp, subject = subject, lambda = lam_j,
        engine = engine
      )$T_gene
    }
  }
  T_perm
}

permutation_T_for_many_genes_kinship <- function(Y, X, G_list, K, B = 20,
                                                 lambda = NULL, eig = NULL,
                                                 seed = 1, blocks = NULL) {
  ## Gene-level background for kinship LMM.
  ## Permutes sample-level genotypes relative to expression/covariates/K.
  ## Use blocks for ancestry/family/known exchangeability strata when needed.
  set.seed(seed)
  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))
  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)
  p <- ncol(Y)
  T_perm <- matrix(NA_real_, nrow = p, ncol = B)
  rownames(T_perm) <- colnames(Y)

  lambda_vec <- lambda
  if (is.null(lambda_vec)) {
    lambda_vec <- vapply(seq_len(p), function(j) {
      estimate_lambda_rehe_kinship(Y[, j], X, K)
    }, numeric(1))
  }

  for (b in seq_len(B)) {
    for (j in seq_len(p)) {
      Gp <- permute_rows_within_blocks(G_list[[j]], blocks = blocks)
      lam_j <- if (length(lambda_vec) == 1L) lambda_vec else lambda_vec[j]
      T_perm[j, b] <- scan_one_gene_lmm_kinship(
        y = Y[, j], X = X, G = Gp, K = K,
        lambda = lam_j, eig = eig
      )$T_gene
    }
  }
  T_perm
}

permutation_T_for_many_genes_lowrank <- function(Y, X, G_list, Z_re, B = 20,
                                                 lambda = NULL, seed = 1,
                                                 blocks = NULL) {
  ## Gene-level background for general low-rank random-effect LMM.
  ## Permutes sample-level genotypes relative to expression/covariates/Z_re.
  ## Use blocks to preserve exchangeability strata such as batch or ancestry.
  set.seed(seed)
  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))
  p <- ncol(Y)
  T_perm <- matrix(NA_real_, nrow = p, ncol = B)
  rownames(T_perm) <- colnames(Y)

  lambda_vec <- lambda
  if (is.null(lambda_vec)) {
    lambda_vec <- vapply(seq_len(p), function(j) {
      estimate_lambda_rehe_lowrank(Y[, j], X, Z_re)
    }, numeric(1))
  }

  for (b in seq_len(B)) {
    for (j in seq_len(p)) {
      Gp <- permute_rows_within_blocks(G_list[[j]], blocks = blocks)
      lam_j <- if (length(lambda_vec) == 1L) lambda_vec else lambda_vec[j]
      T_perm[j, b] <- scan_one_gene_lmm_lowrank(
        y = Y[, j], X = X, G = Gp, Z_re = Z_re,
        lambda = lam_j
      )$T_gene
    }
  }
  T_perm
}

egene_fdr_kinship <- function(Y, X, G_list, K, B = 20, alpha = 0.05,
                              lambda = NULL, eig = NULL, seed = 1,
                              blocks = NULL, conservative = TRUE) {
  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)
  obs <- scan_many_genes_lmm_kinship(Y, X, G_list, K, lambda = lambda, eig = eig)
  T_obs <- vapply(obs, function(z) z$T_gene, numeric(1))
  lambda_obs <- vapply(obs, function(z) z$lambda, numeric(1))
  T_perm <- permutation_T_for_many_genes_kinship(
    Y = Y, X = X, G_list = G_list, K = K, B = B,
    lambda = lambda_obs, eig = eig, seed = seed, blocks = blocks
  )
  fdr <- contrastive_fdr(T_obs, T_perm, alpha = alpha, conservative = conservative)
  list(obs = obs, T_obs = T_obs, T_perm = T_perm, fdr = fdr)
}

egene_fdr_lowrank <- function(Y, X, G_list, Z_re, B = 20, alpha = 0.05,
                              lambda = NULL, seed = 1, blocks = NULL,
                              conservative = TRUE) {
  obs <- scan_many_genes_lmm_lowrank(Y, X, G_list, Z_re, lambda = lambda)
  T_obs <- vapply(obs, function(z) z$T_gene, numeric(1))
  lambda_obs <- vapply(obs, function(z) z$lambda, numeric(1))
  T_perm <- permutation_T_for_many_genes_lowrank(
    Y = Y, X = X, G_list = G_list, Z_re = Z_re, B = B,
    lambda = lambda_obs, seed = seed, blocks = blocks
  )
  fdr <- contrastive_fdr(T_obs, T_perm, alpha = alpha, conservative = conservative)
  list(obs = obs, T_obs = T_obs, T_perm = T_perm, fdr = fdr)
}

simulate_three_lmm_cases <- function(seed = 20260612,
                                     n = 300,
                                     n_cells = 6000,
                                     q = 500,
                                     r_lowrank = 20) {
  set.seed(seed)

  ## Case 1: single-cell subject random intercept.
  m <- n
  subject <- rep(seq_len(m), length.out = n_cells)
  X_sc <- cbind(intercept = 1, batch = rbinom(n_cells, 1, 0.5))
  G_subj <- matrix(rbinom(m * q, 2, 0.3), m, q)
  colnames(G_subj) <- paste0("snp", seq_len(q))
  b <- rnorm(m, 0, 0.8)
  y_sc <- 0.4 * X_sc[, "batch"] + 0.7 * G_subj[subject, 17] +
    b[subject] + rnorm(n_cells)

  fit_sc <- scan_one_gene_lmm_unified(
    y = y_sc, X = X_sc, G = G_subj,
    random = "subject_ri", subject = subject
  )

  ## Case 2: kinship LMM.
  X_k <- cbind(intercept = 1, cov1 = rnorm(n))
  M <- matrix(rnorm(n * 800), n, 800)
  M <- scale(M, center = TRUE, scale = TRUE)
  K <- tcrossprod(M) / ncol(M)
  K <- K / mean(diag(K))
  eig <- eigen(K, symmetric = TRUE)
  G_k <- matrix(rbinom(n * q, 2, 0.3), n, q)
  colnames(G_k) <- paste0("snp", seq_len(q))
  u <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * rnorm(n, 0, 0.7))
  y_k <- 0.3 * X_k[, "cov1"] + 0.7 * G_k[, 23] + as.numeric(u) + rnorm(n)

  fit_k <- scan_one_gene_lmm_unified(
    y = y_k, X = X_k, G = G_k,
    random = "kinship", K = K, eig = eig
  )

  ## Case 3: general low-rank random effect.
  X_lr <- cbind(intercept = 1, cov1 = rnorm(n))
  Z_re <- matrix(rnorm(n * r_lowrank), n, r_lowrank)
  Z_re <- scale(Z_re, center = TRUE, scale = TRUE) / sqrt(r_lowrank)
  G_lr <- matrix(rbinom(n * q, 2, 0.3), n, q)
  colnames(G_lr) <- paste0("snp", seq_len(q))
  u_lr <- as.numeric(Z_re %*% rnorm(r_lowrank, 0, 0.8))
  y_lr <- 0.3 * X_lr[, "cov1"] + 0.7 * G_lr[, 31] + u_lr + rnorm(n)

  fit_lr <- scan_one_gene_lmm_unified(
    y = y_lr, X = X_lr, G = G_lr,
    random = "lowrank", Z_re = Z_re
  )

  data.frame(
    case = c("subject_ri", "kinship", "lowrank"),
    method = c(fit_sc$method, fit_k$method, fit_lr$method),
    lambda = c(fit_sc$lambda, fit_k$lambda, fit_lr$lambda),
    true_snp = c(17, 23, 31),
    top_snp = c(which.max(abs(fit_sc$r)),
                which.max(abs(fit_k$r)),
                which.max(abs(fit_lr$r))),
    T_gene = c(fit_sc$T_gene, fit_k$T_gene, fit_lr$T_gene),
    top_match = c(which.max(abs(fit_sc$r)) == 17,
                  which.max(abs(fit_k$r)) == 23,
                  which.max(abs(fit_lr$r)) == 31)
  )
}


