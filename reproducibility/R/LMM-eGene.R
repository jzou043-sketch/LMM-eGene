# LMM-eGene cached single-file interface, v3.1: stable boundary kinship scan.
# Original core is embedded unchanged; cached R/Eigen backend and original FDR are private.
# source() is lightweight; first association call compiles the embedded C++ kernels.
.lmm_egene_internal <- local({
  core_source <-
"## Fast single-cell LMM eGene scan with subject random intercept\r\n##\r\n## Model for one gene:\r\n##   y = X beta + z_k gamma_k + S b + e\r\n##   b ~ N(0, sigma_b^2 I), e ~ N(0, sigma_e^2 I)\r\n##\r\n## The heavy SNP scan is implemented in Rcpp. Genotypes are subject-level\r\n## m x q, not expanded to cells.\r\n\r\nsuppressPackageStartupMessages({\r\n  library(Rcpp)\r\n})\r\n\r\nsourceCpp(code = '\n#include <Rcpp.h>\r\n#include <cmath>\r\n#include <algorithm>\r\nusing namespace Rcpp;\r\n\r\nstatic std::vector<double> chol_decomp(const NumericMatrix& A) {\r\n  int p = A.nrow();\r\n  std::vector<double> L(p * p, 0.0);\r\n  for (int i = 0; i < p; ++i) {\r\n    for (int j = 0; j <= i; ++j) {\r\n      double s = A(i, j);\r\n      for (int k = 0; k < j; ++k) s -= L[i + k * p] * L[j + k * p];\r\n      if (i == j) {\r\n        if (s <= 1e-12) s = 1e-12;\r\n        L[i + j * p] = std::sqrt(s);\r\n      } else {\r\n        L[i + j * p] = s / L[j + j * p];\r\n      }\r\n    }\r\n  }\r\n  return L;\r\n}\r\n\r\nstatic std::vector<double> chol_solve_vec(const std::vector<double>& L,\r\n                                          const std::vector<double>& b,\r\n                                          int p) {\r\n  std::vector<double> y(p), x(p);\r\n  for (int i = 0; i < p; ++i) {\r\n    double s = b[i];\r\n    for (int k = 0; k < i; ++k) s -= L[i + k * p] * y[k];\r\n    y[i] = s / L[i + i * p];\r\n  }\r\n  for (int i = p - 1; i >= 0; --i) {\r\n    double s = y[i];\r\n    for (int k = i + 1; k < p; ++k) s -= L[k + i * p] * x[k];\r\n    x[i] = s / L[i + i * p];\r\n  }\r\n  return x;\r\n}\r\n\r\n// [[Rcpp::export]]\r\nList lmm_scan_subject_ri_cpp(const NumericVector& y,\r\n                             const NumericMatrix& X,\r\n                             const NumericMatrix& G_subj,\r\n                             const IntegerVector& subject,\r\n                             const double lambda,\r\n                             const bool return_p = true) {\r\n  int n = y.size();\r\n  int p = X.ncol();\r\n  int m = G_subj.nrow();\r\n  int q = G_subj.ncol();\r\n\r\n  if (X.nrow() != n) stop(\"X must have nrow equal to length(y)\");\r\n  if (subject.size() != n) stop(\"subject must have length(y)\");\r\n  if (lambda < 0.0) stop(\"lambda must be non-negative\");\r\n\r\n  std::vector<int> ni(m, 0);\r\n  std::vector<double> sum_y(m, 0.0), sum_y2(m, 0.0);\r\n  std::vector<double> sum_X(m * p, 0.0);\r\n  std::vector<double> sum_Xy(m * p, 0.0);\r\n  std::vector<double> sum_XX(m * p * p, 0.0);\r\n\r\n  for (int c = 0; c < n; ++c) {\r\n    int i = subject[c] - 1;\r\n    if (i < 0 || i >= m) stop(\"subject must be 1-based integers in 1..nrow(G_subj)\");\r\n    double yc = y[c];\r\n    ni[i] += 1;\r\n    sum_y[i] += yc;\r\n    sum_y2[i] += yc * yc;\r\n    for (int a = 0; a < p; ++a) {\r\n      double xa = X(c, a);\r\n      sum_X[i + a * m] += xa;\r\n      sum_Xy[i + a * m] += xa * yc;\r\n      for (int b = 0; b < p; ++b) {\r\n        sum_XX[i + (a + b * p) * m] += xa * X(c, b);\r\n      }\r\n    }\r\n  }\r\n\r\n  std::vector<double> w(m);\r\n  for (int i = 0; i < m; ++i) {\r\n    if (ni[i] <= 0) stop(\"every row of G_subj must have at least one cell\");\r\n    w[i] = 1.0 / (1.0 + lambda * ni[i]);\r\n  }\r\n\r\n  NumericMatrix XHX(p, p);\r\n  std::vector<double> XHy(p, 0.0);\r\n  double yHy = 0.0;\r\n\r\n  for (int i = 0; i < m; ++i) {\r\n    yHy += sum_y2[i] - lambda * sum_y[i] * sum_y[i] * w[i];\r\n    for (int a = 0; a < p; ++a) {\r\n      XHy[a] += sum_Xy[i + a * m] -\r\n        lambda * sum_X[i + a * m] * sum_y[i] * w[i];\r\n      for (int b = 0; b < p; ++b) {\r\n        XHX(a, b) += sum_XX[i + (a + b * p) * m] -\r\n          lambda * sum_X[i + a * m] * sum_X[i + b * m] * w[i];\r\n      }\r\n    }\r\n  }\r\n\r\n  std::vector<double> L = chol_decomp(XHX);\r\n  std::vector<double> beta = chol_solve_vec(L, XHy, p);\r\n\r\n  double yPy = yHy;\r\n  for (int a = 0; a < p; ++a) yPy -= XHy[a] * beta[a];\r\n  if (yPy < 0.0 && yPy > -1e-8) yPy = 0.0;\r\n\r\n  NumericVector r(q), tstat(q), pval(q);\r\n  int df = n - p - 1;\r\n\r\n  for (int k = 0; k < q; ++k) {\r\n    double zHy = 0.0;\r\n    double zHz = 0.0;\r\n    std::vector<double> zHX(p, 0.0);\r\n\r\n    for (int i = 0; i < m; ++i) {\r\n      double g = G_subj(i, k);\r\n      if (!R_finite(g)) continue;\r\n      zHy += g * sum_y[i] * w[i];\r\n      zHz += ni[i] * g * g * w[i];\r\n      for (int a = 0; a < p; ++a) {\r\n        zHX[a] += g * sum_X[i + a * m] * w[i];\r\n      }\r\n    }\r\n\r\n    double zPy = zHy;\r\n    for (int a = 0; a < p; ++a) zPy -= zHX[a] * beta[a];\r\n\r\n    std::vector<double> v = chol_solve_vec(L, zHX, p);\r\n    double zPz = zHz;\r\n    for (int a = 0; a < p; ++a) zPz -= zHX[a] * v[a];\r\n    if (zPz < 0.0 && zPz > -1e-8) zPz = 0.0;\r\n\r\n    double denom = std::sqrt(std::max(0.0, zPz) * std::max(0.0, yPy));\r\n    if (denom <= 0.0 || !R_finite(denom)) {\r\n      r[k] = NA_REAL;\r\n      tstat[k] = NA_REAL;\r\n      pval[k] = NA_REAL;\r\n      continue;\r\n    }\r\n\r\n    double rr = zPy / denom;\r\n    if (rr >  1.0) rr =  1.0;\r\n    if (rr < -1.0) rr = -1.0;\r\n    r[k] = rr;\r\n\r\n    if (return_p && df > 0) {\r\n      double abs_r = std::fabs(rr);\r\n      double den_t = std::max(1e-15, 1.0 - abs_r * abs_r);\r\n      double tt = rr * std::sqrt((double)df / den_t);\r\n      tstat[k] = tt;\r\n      pval[k] = 2.0 * R::pt(-std::fabs(tt), (double)df, true, false);\r\n    } else {\r\n      tstat[k] = NA_REAL;\r\n      pval[k] = NA_REAL;\r\n    }\r\n  }\r\n\r\n  double T_gene = NA_REAL;\r\n  for (int k = 0; k < q; ++k) {\r\n    if (R_finite(r[k])) {\r\n      double ar = std::fabs(r[k]);\r\n      if (!R_finite(T_gene) || ar > T_gene) T_gene = ar;\r\n    }\r\n  }\r\n\r\n  return List::create(\n    _[\"r\"] = r,\n    _[\"t\"] = tstat,\n    _[\"p\"] = pval,\n    _[\"T_gene\"] = T_gene,\n    _[\"lambda\"] = lambda,\n    _[\"yPy\"] = yPy,\n    _[\"df\"] = df,\n    _[\"method\"] = \"cpp_loop\"\n  );\n}\n\n// [[Rcpp::export]]\nList lmm_subject_ri_precompute_cpp(const NumericVector& y,\n                                   const NumericMatrix& X,\n                                   const IntegerVector& subject,\n                                   const int m,\n                                   const double lambda) {\n  int n = y.size();\n  int p = X.ncol();\n\n  if (X.nrow() != n) stop(\"X must have nrow equal to length(y)\");\n  if (subject.size() != n) stop(\"subject must have length(y)\");\n  if (m <= 0) stop(\"m must be positive\");\n  if (lambda < 0.0) stop(\"lambda must be non-negative\");\n\n  std::vector<int> ni_int(m, 0);\n  std::vector<double> sum_y(m, 0.0), sum_y2(m, 0.0);\n  NumericMatrix sum_X(m, p);\n  std::vector<double> sum_Xy(m * p, 0.0);\n  std::vector<double> sum_XX(m * p * p, 0.0);\n\n  for (int c = 0; c < n; ++c) {\n    int i = subject[c] - 1;\n    if (i < 0 || i >= m) stop(\"subject must be 1-based integers in 1..m\");\n    double yc = y[c];\n    ni_int[i] += 1;\n    sum_y[i] += yc;\n    sum_y2[i] += yc * yc;\n    for (int a = 0; a < p; ++a) {\n      double xa = X(c, a);\n      sum_X(i, a) += xa;\n      sum_Xy[i + a * m] += xa * yc;\n      for (int b = 0; b < p; ++b) {\n        sum_XX[i + (a + b * p) * m] += xa * X(c, b);\n      }\n    }\n  }\n\n  NumericVector ni(m), w(m), wy(m), wz(m);\n  NumericMatrix WX(m, p);\n  for (int i = 0; i < m; ++i) {\n    if (ni_int[i] <= 0) stop(\"every subject row must have at least one cell\");\n    ni[i] = ni_int[i];\n    w[i] = 1.0 / (1.0 + lambda * ni_int[i]);\n    wy[i] = sum_y[i] * w[i];\n    wz[i] = ni_int[i] * w[i];\n    for (int a = 0; a < p; ++a) {\n      WX(i, a) = sum_X(i, a) * w[i];\n    }\n  }\n\n  NumericMatrix XHX(p, p);\n  NumericVector XHy(p);\n  double yHy = 0.0;\n\n  for (int i = 0; i < m; ++i) {\n    yHy += sum_y2[i] - lambda * sum_y[i] * sum_y[i] * w[i];\n    for (int a = 0; a < p; ++a) {\n      XHy[a] += sum_Xy[i + a * m] -\n        lambda * sum_X(i, a) * sum_y[i] * w[i];\n      for (int b = 0; b < p; ++b) {\n        XHX(a, b) += sum_XX[i + (a + b * p) * m] -\n          lambda * sum_X(i, a) * sum_X(i, b) * w[i];\n      }\n    }\n  }\n\n  return List::create(\n    _[\"ni\"] = ni,\n    _[\"w\"] = w,\n    _[\"wy\"] = wy,\n    _[\"WX\"] = WX,\n    _[\"wz\"] = wz,\n    _[\"XHX\"] = XHX,\n    _[\"XHy\"] = XHy,\n    _[\"yHy\"] = yHy,\n    _[\"df\"] = n - p - 1\n  );\n}\n')\n\r\nestimate_lambda_anova <- function(y, X, subject) {\r\n  subject <- as.integer(factor(subject))\r\n  fit <- lm.fit(x = X, y = y)\r\n  r <- as.numeric(fit$residuals)\r\n\r\n  n <- length(r)\r\n  m <- max(subject)\r\n  ni <- tabulate(subject, nbins = m)\r\n  sum_r <- rowsum(r, subject, reorder = FALSE)[, 1]\r\n  mean_r <- sum_r / ni\r\n\r\n  ssw <- sum((r - mean_r[subject])^2)\r\n  sst <- sum(r^2)\r\n  ssb <- max(0, sst - ssw)\r\n\r\n  dfw <- n - m\r\n  dfb <- m - 1\r\n  if (dfw <= 0 || dfb <= 0) return(0)\r\n\r\n  msw <- ssw / dfw\r\n  msb <- ssb / dfb\r\n\r\n  n0 <- (sum(ni) - sum(ni^2) / sum(ni)) / (m - 1)\r\n  sigma_e2 <- msw\r\n  sigma_b2 <- (msb - msw) / n0\r\n  if (!is.finite(sigma_b2) || sigma_b2 < 0 || sigma_e2 <= 0) return(0)\r\n\r\n  sigma_b2 / sigma_e2\r\n}\r\n\r\nchol_solve_matrix <- function(A, B) {\n  R <- tryCatch(chol(A), error = function(e) NULL)\n  if (is.null(R)) {\n    return(qr.solve(A, B))\n  }\n  backsolve(R, forwardsolve(t(R), B))\n}\n\nresidualize_matrix <- function(A, X) {\n  A <- as.matrix(A)\n  X <- as.matrix(X)\n  A - X %*% chol_solve_matrix(crossprod(X), crossprod(X, A))\n}\n\nresidualize_vector <- function(y, X) {\n  as.numeric(residualize_matrix(matrix(y, ncol = 1), X))\n}\n\nestimate_lambda_rehe_kinship <- function(y, X, K) {\n  ## Restricted Haseman-Elston / REHE moment estimator for\n  ## Var(y) = sigma_g^2 K + sigma_e^2 I after removing fixed effects X.\n  y <- as.numeric(y)\n  X <- as.matrix(X)\n  K <- as.matrix(K)\n  stopifnot(nrow(K) == length(y), ncol(K) == length(y), nrow(X) == length(y))\n\n  r <- residualize_vector(y, X)\n  MK <- residualize_matrix(K, X)\n  df <- length(y) - qr(X)$rank\n\n  q1 <- as.numeric(crossprod(r, K %*% r))\n  q2 <- as.numeric(crossprod(r))\n  tr_KM <- sum(diag(MK))\n  tr_KMKM <- sum(t(MK) * MK)\n\n  A <- matrix(c(tr_KMKM, tr_KM, tr_KM, df), 2, 2)\n  b <- c(q1, q2)\n  vc <- tryCatch(as.numeric(solve(A, b)), error = function(e) c(0, q2 / max(1, df)))\n  sigma_g2 <- max(0, vc[1])\n  sigma_e2 <- max(.Machine$double.eps, vc[2])\n  sigma_g2 / sigma_e2\n}\n\nestimate_lambda_rehe_lowrank <- function(y, X, Z_re) {\n  ## REHE moment estimator for Var(y) = sigma_u^2 Z_re Z_re^T + sigma_e^2 I.\n  ## This avoids constructing the dense n x n covariance matrix.\n  y <- as.numeric(y)\n  X <- as.matrix(X)\n  Z_re <- as.matrix(Z_re)\n  stopifnot(nrow(Z_re) == length(y), nrow(X) == length(y))\n\n  r <- residualize_vector(y, X)\n  Zr <- residualize_matrix(Z_re, X)\n  df <- length(y) - qr(X)$rank\n\n  ztr <- crossprod(Z_re, r)\n  q1 <- as.numeric(crossprod(ztr))\n  q2 <- as.numeric(crossprod(r))\n  B <- crossprod(Zr)\n  tr_KM <- sum(Zr * Zr)\n  tr_KMKM <- sum(B * B)\n\n  A <- matrix(c(tr_KMKM, tr_KM, tr_KM, df), 2, 2)\n  b <- c(q1, q2)\n  vc <- tryCatch(as.numeric(solve(A, b)), error = function(e) c(0, q2 / max(1, df)))\n  sigma_u2 <- max(0, vc[1])\n  sigma_e2 <- max(.Machine$double.eps, vc[2])\n  sigma_u2 / sigma_e2\n}\n\nlmm_partial_scan_from_inner <- function(XHX, XHy, yHy, GHX, GHy, GHG,\n                                        df, lambda, method, return_p = TRUE,\n                                        snp_names = NULL) {\n  XHX <- as.matrix(XHX)\n  XHy <- as.numeric(XHy)\n  GHX <- as.matrix(GHX)\n  GHy <- as.numeric(GHy)\n  GHG <- as.numeric(GHG)\n\n  beta <- as.numeric(chol_solve_matrix(XHX, XHy))\n  yPy <- as.numeric(yHy - crossprod(XHy, beta))\n  if (yPy < 0 && yPy > -1e-8) yPy <- 0\n\n  GPy <- GHy - as.numeric(GHX %*% beta)\n  v <- chol_solve_matrix(XHX, t(GHX))\n  GPG <- GHG - colSums(t(GHX) * v)\n  GPG[GPG < 0 & GPG > -1e-8] <- 0\n\n  denom <- sqrt(pmax(0, GPG) * max(0, yPy))\n  r <- GPy / denom\n  r[!is.finite(r) | denom <= 0] <- NA_real_\n  r <- pmax(-1, pmin(1, r))\n\n  if (return_p && df > 0) {\n    den_t <- pmax(1e-15, 1 - r^2)\n    tstat <- r * sqrt(df / den_t)\n    pval <- 2 * pt(-abs(tstat), df = df)\n  } else {\n    tstat <- rep(NA_real_, length(r))\n    pval <- rep(NA_real_, length(r))\n  }\n\n  if (!is.null(snp_names)) {\n    names(r) <- names(tstat) <- names(pval) <- snp_names\n  }\n\n  T_gene <- suppressWarnings(max(abs(r), na.rm = TRUE))\n  if (!is.finite(T_gene)) T_gene <- NA_real_\n\n  list(\n    r = r,\n    t = tstat,\n    p = pval,\n    T_gene = T_gene,\n    lambda = lambda,\n    yPy = yPy,\n    df = df,\n    beta = beta,\n    method = method\n  )\n}\n\nscan_one_gene_lmm_kinship <- function(y, X, G, K, lambda = NULL,\n                                      eig = NULL, return_p = TRUE) {\n  ## Kinship LMM:\n  ## y = X beta + SNP gamma + u + e, u ~ N(0, sigma_g^2 K).\n  ## Acceleration: K = U diag(d) U^T, then all H^-1 inner products are\n  ## weighted sums in the eigenspace with weights 1 / (1 + lambda d).\n  y <- as.numeric(y)\n  X <- as.matrix(X)\n  G <- as.matrix(G)\n  K <- as.matrix(K)\n  stopifnot(nrow(X) == length(y), nrow(G) == length(y),\n            nrow(K) == length(y), ncol(K) == length(y))\n  if (anyNA(G)) stop(\"G contains missing values; impute or filter genotypes first.\")\n\n  if (is.null(lambda)) {\n    lambda <- estimate_lambda_rehe_kinship(y, X, K)\n  }\n  if (is.null(eig)) {\n    eig <- eigen(K, symmetric = TRUE)\n  }\n  d <- pmax(as.numeric(eig$values), 0)\n  U <- eig$vectors\n  w <- 1 / (1 + lambda * d)\n\n  yt <- as.numeric(crossprod(U, y))\n  Xt <- crossprod(U, X)\n  Gt <- crossprod(U, G)\n\n  XHX <- crossprod(Xt, Xt * w)\n  XHy <- as.numeric(crossprod(Xt, yt * w))\n  yHy <- sum(w * yt * yt)\n  GHX <- crossprod(Gt, Xt * w)\n  GHy <- as.numeric(crossprod(Gt, yt * w))\n  GHG <- colSums((Gt * Gt) * w)\n  df <- length(y) - qr(X)$rank - 1\n\n  lmm_partial_scan_from_inner(\n    XHX = XHX, XHy = XHy, yHy = yHy,\n    GHX = GHX, GHy = GHy, GHG = GHG,\n    df = df, lambda = lambda, method = \"kinship_rehe_eigen\",\n    return_p = return_p, snp_names = colnames(G)\n  )\n}\n\nscan_one_gene_lmm_lowrank <- function(y, X, G, Z_re, lambda = NULL,\n                                      return_p = TRUE) {\n  ## Low-rank random effect LMM:\n  ## y = X beta + SNP gamma + Z_re b + e, b ~ N(0, sigma_u^2 I).\n  ## Acceleration: H^-1 = I - lambda Z_re (I + lambda Z_re^T Z_re)^-1 Z_re^T.\n  y <- as.numeric(y)\n  X <- as.matrix(X)\n  G <- as.matrix(G)\n  Z_re <- as.matrix(Z_re)\n  stopifnot(nrow(X) == length(y), nrow(G) == length(y),\n            nrow(Z_re) == length(y))\n  if (anyNA(G)) stop(\"G contains missing values; impute or filter genotypes first.\")\n\n  if (is.null(lambda)) {\n    lambda <- estimate_lambda_rehe_lowrank(y, X, Z_re)\n  }\n\n  A <- diag(ncol(Z_re)) + lambda * crossprod(Z_re)\n  Zy <- as.numeric(crossprod(Z_re, y))\n  ZX <- crossprod(Z_re, X)\n  ZG <- crossprod(Z_re, G)\n\n  Ainv_Zy <- as.numeric(chol_solve_matrix(A, Zy))\n  Ainv_ZX <- chol_solve_matrix(A, ZX)\n  Ainv_ZG <- chol_solve_matrix(A, ZG)\n\n  XHX <- crossprod(X) - lambda * crossprod(ZX, Ainv_ZX)\n  XHy <- as.numeric(crossprod(X, y) - lambda * crossprod(ZX, Ainv_Zy))\n  yHy <- as.numeric(crossprod(y) - lambda * crossprod(Zy, Ainv_Zy))\n  GHX <- crossprod(G, X) - lambda * crossprod(ZG, Ainv_ZX)\n  GHy <- as.numeric(crossprod(G, y) - lambda * crossprod(ZG, Ainv_Zy))\n  GHG <- colSums(G * G) - lambda * colSums(ZG * Ainv_ZG)\n  df <- length(y) - qr(X)$rank - 1\n\n  lmm_partial_scan_from_inner(\n    XHX = XHX, XHy = XHy, yHy = yHy,\n    GHX = GHX, GHy = GHy, GHG = GHG,\n    df = df, lambda = lambda, method = \"lowrank_rehe_woodbury\",\n    return_p = return_p, snp_names = colnames(G)\n  )\n}\n\nscan_one_gene_lmm_loop <- function(y, X, G_subj, subject, lambda = NULL) {\n  stopifnot(is.matrix(X), is.matrix(G_subj))\n  subject <- as.integer(factor(subject))\n  if (is.null(lambda)) {\n    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)\n  }\r\n  lmm_scan_subject_ri_cpp(\r\n    y = as.numeric(y),\r\n    X = X,\r\n    G_subj = G_subj,\r\n    subject = subject,\r\n    lambda = lambda,\n    return_p = TRUE\n  )\n}\n\nscan_one_gene_lmm_matrixized <- function(y, X, G_subj, subject, lambda = NULL,\n                                         return_p = TRUE) {\n  stopifnot(is.matrix(X), is.matrix(G_subj))\n  if (anyNA(G_subj)) {\n    stop(\"G_subj contains missing values; impute or filter genotypes before matrixized scan.\")\n  }\n\n  y <- as.numeric(y)\n  X <- as.matrix(X)\n  G_subj <- as.matrix(G_subj)\n  subject <- as.integer(factor(subject))\n  m <- nrow(G_subj)\n  q <- ncol(G_subj)\n  p <- ncol(X)\n\n  if (is.null(lambda)) {\n    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)\n  }\n\n  pre <- lmm_subject_ri_precompute_cpp(\n    y = y,\n    X = X,\n    subject = subject,\n    m = m,\n    lambda = lambda\n  )\n\n  XHX <- pre$XHX\n  XHy <- as.numeric(pre$XHy)\n  beta <- as.numeric(chol_solve_matrix(XHX, XHy))\n  yPy <- as.numeric(pre$yHy - crossprod(XHy, beta))\n  if (yPy < 0 && yPy > -1e-8) yPy <- 0\n\n  ## Fully vectorized cis-SNP block:\n  ## zHy_all = t(G) %*% (sum_y_i / (1 + lambda n_i))\n  ## zHX_all = t(G) %*% (sum_X_i / (1 + lambda n_i))\n  ## zHz_all = t(G^2) %*% (n_i / (1 + lambda n_i))\n  zHy <- as.numeric(crossprod(G_subj, pre$wy))\n  zHX <- crossprod(G_subj, pre$WX)\n  zHz <- as.numeric(crossprod(G_subj * G_subj, pre$wz))\n\n  zPy <- zHy - as.numeric(zHX %*% beta)\n  v <- chol_solve_matrix(XHX, t(zHX))\n  zPz <- zHz - colSums(t(zHX) * v)\n  zPz[zPz < 0 & zPz > -1e-8] <- 0\n\n  denom <- sqrt(pmax(0, zPz) * max(0, yPy))\n  r <- zPy / denom\n  r[!is.finite(r) | denom <= 0] <- NA_real_\n  r <- pmax(-1, pmin(1, r))\n\n  df <- pre$df\n  if (return_p && df > 0) {\n    den_t <- pmax(1e-15, 1 - r^2)\n    tstat <- r * sqrt(df / den_t)\n    pval <- 2 * pt(-abs(tstat), df = df)\n  } else {\n    tstat <- rep(NA_real_, q)\n    pval <- rep(NA_real_, q)\n  }\n\n  if (!is.null(colnames(G_subj))) {\n    names(r) <- names(tstat) <- names(pval) <- colnames(G_subj)\n  }\n\n  T_gene <- suppressWarnings(max(abs(r), na.rm = TRUE))\n  if (!is.finite(T_gene)) T_gene <- NA_real_\n\n  list(\n    r = r,\n    t = tstat,\n    p = pval,\n    T_gene = T_gene,\n    lambda = lambda,\n    yPy = yPy,\n    df = df,\n    beta = beta,\n    method = \"matrixized_crossprod\"\n  )\n}\n\nscan_one_gene_lmm <- function(y, X, G_subj, subject, lambda = NULL,\n                              engine = c(\"matrixized\", \"cpp_loop\")) {\n  engine <- match.arg(engine)\n  if (engine == \"matrixized\") {\n    return(scan_one_gene_lmm_matrixized(\n      y = y, X = X, G_subj = G_subj, subject = subject, lambda = lambda\n    ))\n  }\n  scan_one_gene_lmm_loop(\n    y = y, X = X, G_subj = G_subj, subject = subject, lambda = lambda\n  )\n}\n\nscan_one_gene_lmm_unified <- function(y, X, G,\n                                      random = c(\"subject_ri\", \"kinship\", \"lowrank\"),\n                                      subject = NULL, K = NULL, Z_re = NULL,\n                                      lambda = NULL,\n                                      subject_engine = c(\"matrixized\", \"cpp_loop\"),\n                                      eig = NULL) {\n  random <- match.arg(random)\n  subject_engine <- match.arg(subject_engine)\n  if (random == \"subject_ri\") {\n    if (is.null(subject)) stop(\"subject is required for random = 'subject_ri'.\")\n    return(scan_one_gene_lmm(\n      y = y, X = X, G_subj = G, subject = subject,\n      lambda = lambda, engine = subject_engine\n    ))\n  }\n  if (random == \"kinship\") {\n    if (is.null(K)) stop(\"K is required for random = 'kinship'.\")\n    return(scan_one_gene_lmm_kinship(\n      y = y, X = X, G = G, K = K, lambda = lambda, eig = eig\n    ))\n  }\n  if (is.null(Z_re)) stop(\"Z_re is required for random = 'lowrank'.\")\n  scan_one_gene_lmm_lowrank(\n    y = y, X = X, G = G, Z_re = Z_re, lambda = lambda\n  )\n}\n\nvalidate_matrixized_vs_loop <- function(y, X, G_subj, subject, lambda = NULL,\n                                        tol = 1e-8) {\n  subject <- as.integer(factor(subject))\n  if (is.null(lambda)) {\n    lambda <- estimate_lambda_anova(y = y, X = X, subject = subject)\n  }\n  fit_mat <- scan_one_gene_lmm_matrixized(y, X, G_subj, subject, lambda = lambda)\n  fit_loop <- scan_one_gene_lmm_loop(y, X, G_subj, subject, lambda = lambda)\n\n  data.frame(\n    lambda = lambda,\n    max_abs_r_diff = max(abs(fit_mat$r - fit_loop$r), na.rm = TRUE),\n    max_abs_p_diff = max(abs(fit_mat$p - fit_loop$p), na.rm = TRUE),\n    T_gene_matrixized = fit_mat$T_gene,\n    T_gene_loop = fit_loop$T_gene,\n    top_snp_matrixized = which.max(abs(fit_mat$r)),\n    top_snp_loop = which.max(abs(fit_loop$r)),\n    top_match = which.max(abs(fit_mat$r)) == which.max(abs(fit_loop$r)),\n    pass = max(abs(fit_mat$r - fit_loop$r), na.rm = TRUE) < tol\n  )\n}\n\nscan_many_genes_lmm <- function(Y, X, G_list, subject, lambda = NULL,\n                                engine = c(\"matrixized\", \"cpp_loop\")) {\n  ## Y: n_cells x n_genes expression matrix\n  ## G_list: list of subject-level cis-genotype matrices, one m x q_j per gene\n  engine <- match.arg(engine)\n  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))\n  out <- vector(\"list\", ncol(Y))\n  for (j in seq_len(ncol(Y))) {\n    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL\r\n    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]\r\n    out[[j]] <- scan_one_gene_lmm(\r\n      y = Y[, j],\r\n      X = X,\n      G_subj = G_list[[j]],\n      subject = subject,\n      lambda = lam_j,\n      engine = engine\n    )\n  }\n  names(out) <- colnames(Y)\n  out\n}\n\nscan_many_genes_lmm_kinship <- function(Y, X, G_list, K, lambda = NULL,\n                                        eig = NULL) {\n  ## Y: n_samples x n_genes expression matrix\n  ## G_list: list of n_samples x q_j cis-genotype matrices\n  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))\n  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)\n  out <- vector(\"list\", ncol(Y))\n  for (j in seq_len(ncol(Y))) {\n    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL\n    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]\n    out[[j]] <- scan_one_gene_lmm_kinship(\n      y = Y[, j], X = X, G = G_list[[j]], K = K,\n      lambda = lam_j, eig = eig\n    )\n  }\n  names(out) <- colnames(Y)\n  out\n}\n\nscan_many_genes_lmm_lowrank <- function(Y, X, G_list, Z_re, lambda = NULL) {\n  ## Y: n_samples x n_genes expression matrix\n  ## G_list: list of n_samples x q_j cis-genotype matrices\n  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))\n  out <- vector(\"list\", ncol(Y))\n  for (j in seq_len(ncol(Y))) {\n    lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL\n    if (!is.null(lambda) && length(lambda) == ncol(Y)) lam_j <- lambda[j]\n    out[[j]] <- scan_one_gene_lmm_lowrank(\n      y = Y[, j], X = X, G = G_list[[j]], Z_re = Z_re,\n      lambda = lam_j\n    )\n  }\n  names(out) <- colnames(Y)\n  out\n}\n\r\ncontrastive_fdr <- function(T_obs, T_perm, alpha = 0.05, conservative = TRUE) {\r\n  T_obs <- as.numeric(T_obs)\r\n  T_perm <- as.matrix(T_perm)\r\n  T_obs <- T_obs[is.finite(T_obs)]\r\n  T_perm[!is.finite(T_perm)] <- NA_real_\r\n  thresholds <- sort(unique(T_obs), decreasing = TRUE)\r\n\r\n  tab <- data.frame(\r\n    threshold = thresholds,\r\n    observed = NA_integer_,\r\n    background = NA_real_,\r\n    fdr = NA_real_\r\n  )\r\n\r\n  for (i in seq_along(thresholds)) {\r\n    t <- thresholds[i]\r\n    obs <- sum(T_obs >= t)\r\n    bg <- mean(colSums(T_perm >= t, na.rm = TRUE))\r\n    if (conservative) {\r\n      tab$fdr[i] <- (1 + bg) / max(1, obs)\r\n    } else {\r\n      tab$fdr[i] <- bg / max(1, obs)\r\n    }\r\n    tab$observed[i] <- obs\r\n    tab$background[i] <- bg\r\n  }\r\n\r\n  ok <- which(tab$fdr <= alpha)\r\n  cutoff <- if (length(ok)) min(tab$threshold[ok]) else Inf\r\n  list(\r\n    table = tab,\r\n    cutoff = cutoff,\r\n    significant = T_obs >= cutoff,\r\n    qvalue = vapply(T_obs, function(x) {\r\n      min(tab$fdr[tab$threshold <= x], na.rm = TRUE)\r\n    }, numeric(1))\r\n  )\r\n}\r\n\r\nsubject_level_permute_G <- function(G_subj) {\n  G_subj[sample.int(nrow(G_subj)), , drop = FALSE]\n}\n\npermute_rows_within_blocks <- function(G, blocks = NULL) {\n  G <- as.matrix(G)\n  if (is.null(blocks)) {\n    return(G[sample.int(nrow(G)), , drop = FALSE])\n  }\n  if (length(blocks) != nrow(G)) {\n    stop(\"blocks must have length equal to nrow(G).\")\n  }\n  idx <- seq_len(nrow(G))\n  split_idx <- split(idx, blocks)\n  perm <- idx\n  for (s in split_idx) {\n    perm[s] <- sample(s, length(s), replace = FALSE)\n  }\n  G[perm, , drop = FALSE]\n}\n\npermutation_T_for_many_genes <- function(Y, X, G_list, subject, B = 20,\n                                         lambda = NULL, seed = 1,\n                                         engine = c(\"matrixized\", \"cpp_loop\")) {\n  engine <- match.arg(engine)\n  set.seed(seed)\n  p <- ncol(Y)\n  T_perm <- matrix(NA_real_, nrow = p, ncol = B)\r\n  rownames(T_perm) <- colnames(Y)\r\n\r\n  for (b in seq_len(B)) {\r\n    for (j in seq_len(p)) {\r\n      Gp <- subject_level_permute_G(G_list[[j]])\r\n      lam_j <- if (length(lambda) == 1L && !is.null(lambda)) lambda else NULL\r\n      if (!is.null(lambda) && length(lambda) == p) lam_j <- lambda[j]\n      T_perm[j, b] <- scan_one_gene_lmm(\n        y = Y[, j], X = X, G_subj = Gp, subject = subject, lambda = lam_j,\n        engine = engine\n      )$T_gene\n    }\r\n  }\n  T_perm\n}\n\npermutation_T_for_many_genes_kinship <- function(Y, X, G_list, K, B = 20,\n                                                 lambda = NULL, eig = NULL,\n                                                 seed = 1, blocks = NULL) {\n  ## Gene-level background for kinship LMM.\n  ## Permutes sample-level genotypes relative to expression/covariates/K.\n  ## Use blocks for ancestry/family/known exchangeability strata when needed.\n  set.seed(seed)\n  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))\n  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)\n  p <- ncol(Y)\n  T_perm <- matrix(NA_real_, nrow = p, ncol = B)\n  rownames(T_perm) <- colnames(Y)\n\n  lambda_vec <- lambda\n  if (is.null(lambda_vec)) {\n    lambda_vec <- vapply(seq_len(p), function(j) {\n      estimate_lambda_rehe_kinship(Y[, j], X, K)\n    }, numeric(1))\n  }\n\n  for (b in seq_len(B)) {\n    for (j in seq_len(p)) {\n      Gp <- permute_rows_within_blocks(G_list[[j]], blocks = blocks)\n      lam_j <- if (length(lambda_vec) == 1L) lambda_vec else lambda_vec[j]\n      T_perm[j, b] <- scan_one_gene_lmm_kinship(\n        y = Y[, j], X = X, G = Gp, K = K,\n        lambda = lam_j, eig = eig\n      )$T_gene\n    }\n  }\n  T_perm\n}\n\npermutation_T_for_many_genes_lowrank <- function(Y, X, G_list, Z_re, B = 20,\n                                                 lambda = NULL, seed = 1,\n                                                 blocks = NULL) {\n  ## Gene-level background for general low-rank random-effect LMM.\n  ## Permutes sample-level genotypes relative to expression/covariates/Z_re.\n  ## Use blocks to preserve exchangeability strata such as batch or ancestry.\n  set.seed(seed)\n  stopifnot(is.matrix(Y), is.matrix(X), length(G_list) == ncol(Y))\n  p <- ncol(Y)\n  T_perm <- matrix(NA_real_, nrow = p, ncol = B)\n  rownames(T_perm) <- colnames(Y)\n\n  lambda_vec <- lambda\n  if (is.null(lambda_vec)) {\n    lambda_vec <- vapply(seq_len(p), function(j) {\n      estimate_lambda_rehe_lowrank(Y[, j], X, Z_re)\n    }, numeric(1))\n  }\n\n  for (b in seq_len(B)) {\n    for (j in seq_len(p)) {\n      Gp <- permute_rows_within_blocks(G_list[[j]], blocks = blocks)\n      lam_j <- if (length(lambda_vec) == 1L) lambda_vec else lambda_vec[j]\n      T_perm[j, b] <- scan_one_gene_lmm_lowrank(\n        y = Y[, j], X = X, G = Gp, Z_re = Z_re,\n        lambda = lam_j\n      )$T_gene\n    }\n  }\n  T_perm\n}\n\negene_fdr_kinship <- function(Y, X, G_list, K, B = 20, alpha = 0.05,\n                              lambda = NULL, eig = NULL, seed = 1,\n                              blocks = NULL, conservative = TRUE) {\n  if (is.null(eig)) eig <- eigen(as.matrix(K), symmetric = TRUE)\n  obs <- scan_many_genes_lmm_kinship(Y, X, G_list, K, lambda = lambda, eig = eig)\n  T_obs <- vapply(obs, function(z) z$T_gene, numeric(1))\n  lambda_obs <- vapply(obs, function(z) z$lambda, numeric(1))\n  T_perm <- permutation_T_for_many_genes_kinship(\n    Y = Y, X = X, G_list = G_list, K = K, B = B,\n    lambda = lambda_obs, eig = eig, seed = seed, blocks = blocks\n  )\n  fdr <- contrastive_fdr(T_obs, T_perm, alpha = alpha, conservative = conservative)\n  list(obs = obs, T_obs = T_obs, T_perm = T_perm, fdr = fdr)\n}\n\negene_fdr_lowrank <- function(Y, X, G_list, Z_re, B = 20, alpha = 0.05,\n                              lambda = NULL, seed = 1, blocks = NULL,\n                              conservative = TRUE) {\n  obs <- scan_many_genes_lmm_lowrank(Y, X, G_list, Z_re, lambda = lambda)\n  T_obs <- vapply(obs, function(z) z$T_gene, numeric(1))\n  lambda_obs <- vapply(obs, function(z) z$lambda, numeric(1))\n  T_perm <- permutation_T_for_many_genes_lowrank(\n    Y = Y, X = X, G_list = G_list, Z_re = Z_re, B = B,\n    lambda = lambda_obs, seed = seed, blocks = blocks\n  )\n  fdr <- contrastive_fdr(T_obs, T_perm, alpha = alpha, conservative = conservative)\n  list(obs = obs, T_obs = T_obs, T_perm = T_perm, fdr = fdr)\n}\n\nsimulate_three_lmm_cases <- function(seed = 20260612,\n                                     n = 300,\n                                     n_cells = 6000,\n                                     q = 500,\n                                     r_lowrank = 20) {\n  set.seed(seed)\n\n  ## Case 1: single-cell subject random intercept.\n  m <- n\n  subject <- rep(seq_len(m), length.out = n_cells)\n  X_sc <- cbind(intercept = 1, batch = rbinom(n_cells, 1, 0.5))\n  G_subj <- matrix(rbinom(m * q, 2, 0.3), m, q)\n  colnames(G_subj) <- paste0(\"snp\", seq_len(q))\n  b <- rnorm(m, 0, 0.8)\n  y_sc <- 0.4 * X_sc[, \"batch\"] + 0.7 * G_subj[subject, 17] +\n    b[subject] + rnorm(n_cells)\n\n  fit_sc <- scan_one_gene_lmm_unified(\n    y = y_sc, X = X_sc, G = G_subj,\n    random = \"subject_ri\", subject = subject\n  )\n\n  ## Case 2: kinship LMM.\n  X_k <- cbind(intercept = 1, cov1 = rnorm(n))\n  M <- matrix(rnorm(n * 800), n, 800)\n  M <- scale(M, center = TRUE, scale = TRUE)\n  K <- tcrossprod(M) / ncol(M)\n  K <- K / mean(diag(K))\n  eig <- eigen(K, symmetric = TRUE)\n  G_k <- matrix(rbinom(n * q, 2, 0.3), n, q)\n  colnames(G_k) <- paste0(\"snp\", seq_len(q))\n  u <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * rnorm(n, 0, 0.7))\n  y_k <- 0.3 * X_k[, \"cov1\"] + 0.7 * G_k[, 23] + as.numeric(u) + rnorm(n)\n\n  fit_k <- scan_one_gene_lmm_unified(\n    y = y_k, X = X_k, G = G_k,\n    random = \"kinship\", K = K, eig = eig\n  )\n\n  ## Case 3: general low-rank random effect.\n  X_lr <- cbind(intercept = 1, cov1 = rnorm(n))\n  Z_re <- matrix(rnorm(n * r_lowrank), n, r_lowrank)\n  Z_re <- scale(Z_re, center = TRUE, scale = TRUE) / sqrt(r_lowrank)\n  G_lr <- matrix(rbinom(n * q, 2, 0.3), n, q)\n  colnames(G_lr) <- paste0(\"snp\", seq_len(q))\n  u_lr <- as.numeric(Z_re %*% rnorm(r_lowrank, 0, 0.8))\n  y_lr <- 0.3 * X_lr[, \"cov1\"] + 0.7 * G_lr[, 31] + u_lr + rnorm(n)\n\n  fit_lr <- scan_one_gene_lmm_unified(\n    y = y_lr, X = X_lr, G = G_lr,\n    random = \"lowrank\", Z_re = Z_re\n  )\n\n  data.frame(\n    case = c(\"subject_ri\", \"kinship\", \"lowrank\"),\n    method = c(fit_sc$method, fit_k$method, fit_lr$method),\n    lambda = c(fit_sc$lambda, fit_k$lambda, fit_lr$lambda),\n    true_snp = c(17, 23, 31),\n    top_snp = c(which.max(abs(fit_sc$r)),\n                which.max(abs(fit_k$r)),\n                which.max(abs(fit_lr$r))),\n    T_gene = c(fit_sc$T_gene, fit_k$T_gene, fit_lr$T_gene),\n    top_match = c(which.max(abs(fit_sc$r)) == 17,\n                  which.max(abs(fit_k$r)) == 23,\n                  which.max(abs(fit_lr$r)) == 31)\n  )\n}\n\r\n\r\n"
  cpp_source <-
  r"---(// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(cpp11)]]
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
using Rcpp::NumericMatrix;
using Rcpp::NumericVector;
using Rcpp::IntegerMatrix;
using Rcpp::IntegerVector;
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Optional SciPy/NumPy ILP64 OpenBLAS; use Eigen when not configured.
using I64 = long long;
using Gemm = void(*)(int,int,int,I64,I64,I64,double,const double*,I64,const double*,I64,double,double*,I64);
// [[Rcpp::export]]
NumericMatrix cached_product_cpp(NumericMatrix A, NumericMatrix B, SEXP blas) {
  if(A.ncol()!=B.nrow())Rcpp::stop("Invalid matrix product");
  auto fn=reinterpret_cast<Gemm>(R_ExternalPtrAddrFn(blas));
  if(!fn) Rcpp::stop("Invalid OpenBLAS address");
  NumericMatrix C(A.nrow(),B.ncol());
  fn(102,111,111,A.nrow(),B.ncol(),A.ncol(),1,A.begin(),A.nrow(),B.begin(),B.nrow(),0,C.begin(),C.nrow());
  return C;
}

// [[Rcpp::export]]
bool cached_bijection_cpp(const IntegerMatrix& orders) {
  int n=orders.nrow();
  std::vector<int> used(n,-1);
  for(int j=0;j<orders.ncol();++j)for(int i=0;i<n;++i){
    int v=orders(i,j);
    if(v<1 || v>n || used[v-1]==j)return false;
    used[v-1]=j;
  }
  return true;
}

// [[Rcpp::export]]
Rcpp::List cached_ri_static_cpp(const NumericMatrix& X, const IntegerVector& subject, int m) {
  int n=X.nrow(),p=X.ncol();
  if(subject.size()!=n||m<1)Rcpp::stop("Invalid subject membership");
  NumericMatrix sx(m,p);NumericVector sxx(m*p*p),ni(m);
  for(int c=0;c<n;++c) {
    int i=subject[c]-1;if(i<0||i>=m)Rcpp::stop("Invalid subject index");ni[i]+=1;
    for(int a=0;a<p;++a) {
      sx(i,a)+=X(c,a);
      for(int b=0;b<p;++b)sxx[i+(a+b*p)*m]+=X(c,a)*X(c,b);
    }
  }
  for(int i=0;i<m;++i)if(ni[i]<=0)Rcpp::stop("Empty subject");
  return Rcpp::List::create(Rcpp::_["SX"]=sx,Rcpp::_["SXX"]=sxx,Rcpp::_["counts"]=ni);
}

// [[Rcpp::export]]
Rcpp::List cached_ri_gene_cpp(const NumericMatrix& X,const NumericVector& y,
  const IntegerVector& subject,const NumericMatrix& sx,const NumericVector& sxx,
  const NumericVector& ni,double lambda) {
  int n=X.nrow(),p=X.ncol(),m=ni.size();
  if(y.size()!=n||subject.size()!=n||sx.nrow()!=m||sx.ncol()!=p||sxx.size()!=m*p*p||lambda<0)
    Rcpp::stop("Incompatible RI cache");
  NumericVector sy(m),sy2(m),sxy(m*p);
  for(int c=0;c<n;++c) {
    int i=subject[c]-1;sy[i]+=y[c];sy2[i]+=y[c]*y[c];
    for(int a=0;a<p;++a)sxy[i+a*m]+=X(c,a)*y[c];
  }
  NumericVector wy(m),wz(m),xhy(p);NumericMatrix wx(m,p),xhx(p,p);double yhy=0;
  for(int i=0;i<m;++i) {
    double w=1/(1+lambda*ni[i]);wy[i]=sy[i]*w;wz[i]=ni[i]*w;
    yhy+=sy2[i]-lambda*sy[i]*sy[i]*w;
    for(int a=0;a<p;++a) {
      wx(i,a)=sx(i,a)*w;xhy[a]+=sxy[i+a*m]-lambda*sx(i,a)*sy[i]*w;
      for(int b=0;b<p;++b)xhx(a,b)+=sxx[i+(a+b*p)*m]-lambda*sx(i,a)*sx(i,b)*w;
    }
  }
  return Rcpp::List::create(Rcpp::_["HIX"]=wx,Rcpp::_["HIy"]=wy,Rcpp::_["diagonal"]=wz,
    Rcpp::_["C"]=xhx,Rcpp::_["h"]=xhy,Rcpp::_["yy"]=yhy);
}

// The only permutation-dependent work is genotype packing and weighted inner products.
// [[Rcpp::export]]
Rcpp::List cached_block_scan_cpp(const NumericMatrix& genotype,const IntegerMatrix& orders,
  const NumericVector& score,const NumericMatrix& positive,const NumericMatrix& negative,
  const NumericVector& diagonal,const NumericVector& genotype_norm,double ypy,int kind,
  int block_size=4,bool include_observed=true,bool return_all_r=false,SEXP blas=R_NilValue) {
  auto gemm=Rf_isNull(blas)?nullptr:reinterpret_cast<Gemm>(R_ExternalPtrAddrFn(blas));
  int n=genotype.nrow(),q=genotype.ncol(),B=orders.ncol(),first=include_observed?1:0,total=B+first;
  if(score.size()!=n||orders.nrow()!=n||positive.ncol()!=n||negative.ncol()!=n||
     genotype_norm.size()!=q||block_size<1||q<1||total<1||!std::isfinite(ypy)||ypy<0)
    Rcpp::stop("Incompatible gene cache or scan inputs");
  if(kind==0&&diagonal.size()!=n)Rcpp::stop("Missing diagonal weights");
  Eigen::Map<const MatrixXd> G(genotype.begin(),n,q);
  Eigen::Map<const VectorXd> a(score.begin(),n);
  Eigen::Map<const MatrixXd> F(positive.begin(),positive.nrow(),n);
  Eigen::Map<const MatrixXd> D(negative.begin(),negative.nrow(),n);
  NumericVector observed(q,NA_REAL),maxima(total);
  NumericMatrix allr(return_all_r?q:0,return_all_r?total:0);
  for(int start=0;start<total;start+=block_size) {
    Rcpp::checkUserInterrupt();int count=std::min(block_size,total-start),width=count*q;
    MatrixXd Z(n,width);
    for(int t=0;t<count;++t) {
      int column=start+t-first;
      for(int k=0;k<q;++k)for(int i=0;i<n;++i) {
        int row=column<0?i:orders(i,column)-1;
        if(row<0||row>=n)Rcpp::stop("Invalid permutation row");
        Z(i,t*q+k)=G(row,k);
      }
    }
    VectorXd numerator=Z.transpose()*a,denominator(width);
    if(kind==0) {
      for(int k=0;k<width;++k) {
        double value=0;for(int i=0;i<n;++i)value+=diagonal[i]*Z(i,k)*Z(i,k);
        denominator[k]=value;
      }
    }else if(kind==1) {
      // F holds Q. Weight squared projections after multiplication instead of copying Q per gene.
      if(diagonal.size()!=n || F.rows()!=n)Rcpp::stop("Invalid kinship inputs");
      MatrixXd V(n,width);
      if(gemm)gemm(102,112,111,n,width,n,1,F.data(),n,Z.data(),n,0,V.data(),n);
      else V.noalias()=F.transpose()*Z;
      Eigen::Map<const VectorXd> w(diagonal.begin(),n);
      denominator=V.array().square().matrix().transpose()*w;
    }else if(kind==2) {
      for(int k=0;k<width;++k)denominator[k]=genotype_norm[k%q];
    }else Rcpp::stop("Unknown covariance type");
    if(D.rows()) {
      MatrixXd V(D.rows(),width);
      if(gemm)gemm(102,111,111,D.rows(),width,n,1,D.data(),D.rows(),Z.data(),n,0,V.data(),V.rows());
      else V.noalias()=D*Z;
      denominator-=V.array().square().colwise().sum().transpose().matrix();
    }
    for(int t=0;t<count;++t) {
      double maximum=R_NegInf;
      for(int k=0;k<q;++k) {
        int j=t*q+k;double d=denominator[j];if(d<0&&d> -1e-8)d=0;
        double denom=std::sqrt(std::max(0.0,d)*std::max(0.0,ypy));
        double r=denom>0?numerator[j]/denom:NA_REAL;
        if(std::isfinite(r)) {r=std::max(-1.0,std::min(1.0,r));maximum=std::max(maximum,std::abs(r));}
        else r=NA_REAL;
        if(return_all_r)allr(k,start+t)=r;
        if(include_observed&&start+t==0)observed[k]=r;
      }
      maxima[start+t]=std::isfinite(maximum)?maximum:NA_REAL;
    }
  }
  NumericVector bg(B);for(int b=0;b<B;++b)bg[b]=maxima[b+first];
  return Rcpp::List::create(Rcpp::_["r"]=observed,
    Rcpp::_["T_obs"]=include_observed?maxima[0]:NA_REAL,Rcpp::_["T_perm"]=bg,Rcpp::_["all_r"]=allr);
}
)---"
  cache_source <-
  r"---(cached_prepare <- function(dat, backend) {
    qrx <- qr(dat$X)
    if (any(!is.finite(dat$X)) || qrx$rank != ncol(dat$X))
        stop("Finite full-rank X is required")
    z <- list(scenario = dat$scenario, X = dat$X, df = nrow(dat$X) - qrx$rank - 1L, backend = backend)
    z$genotype_norm <- numeric(ncol(dat$G))
    for (first in seq.int(1L, ncol(dat$G), by = 256L)) {
        index <- first:min(first + 255L, ncol(dat$G))
        z$genotype_norm[index] <- colSums(dat$G[, index, drop = FALSE]^2)
    }
    if (dat$scenario == "subject_ri") {
        z$subject <- as.integer(factor(dat$subject))
        z$m <- nrow(dat$G)
        z$qrx <- qrx
        z$static <- backend$cached_ri_static_cpp(dat$X, z$subject, z$m)
        ni <- z$static$counts
        z$n0 <- if(z$m>1L)(sum(ni)-sum(ni^2)/sum(ni))/(z$m-1L) else 0
    }
    else if (dat$scenario == "kinship") {
        z$eig <- dat$eig
        z$d <- pmax(as.numeric(dat$eig$values), 0)
        z$Q <- dat$eig$vectors
        z$Xt <- crossprod(z$Q, dat$X)
        z$boundary <- new.env(parent=emptyenv())
        z$K <- dat$K
    }
    else if (dat$scenario == "lowrank") {
        z$U <- dat$U
        z$UU <- crossprod(dat$U)
        z$Ut <- t(dat$U)
        z$UX <- crossprod(dat$U, dat$X)
        z$XX <- crossprod(dat$X)
    }
    else stop("Unknown random-effect structure")
    class(z) <- "lmm_static_cache"
    z
}

cached_gene <- function(cache, y, lambda) {
    if (length(y) != nrow(cache$X) || any(!is.finite(y)) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0) 
        stop("Invalid phenotype/lambda")
    X <- cache$X
    n <- length(y)
    empty <- matrix(numeric(), 0L, if (cache$scenario == "subject_ri") 
        cache$m
    else n)
    positive <- empty
    extra_negative <- empty
    diagonal <- numeric()
    if (cache$scenario == "subject_ri") {
        s <- cache$static
        a <- cache$backend$cached_ri_gene_cpp(X, y, cache$subject, s$SX, s$SXX, s$counts, lambda)
        HIX <- a$HIX
        HIy <- as.numeric(a$HIy)
        C <- a$C
        h <- as.numeric(a$h)
        yy <- a$yy
        diagonal <- a$diagonal
        kind <- 0L
    }
    else if (cache$scenario == "kinship" && lambda >= 1e6) {
        # B spans the orthogonal complement of X. Avoid subtracting the
        # near-null intercept direction from H^-1 at a variance boundary.
        # W'W = lambda * P; the common multiplier cancels in correlations.
        e <- cache$boundary
        if (is.null(e$B)) {
            B <- qr.Q(qr(X),complete=TRUE)[,seq.int(ncol(X)+1L,n),drop=FALSE]
            e$B <- B
            e$K <- crossprod(B,cache$backend$prod(cache$K,B))
        }
        A <- (e$K + t(e$K))/2
        diag(A) <- diag(A) + 1/lambda
        W <- forwardsolve(t(chol(A)),t(e$B))
        wy <- as.numeric(W %*% y)
        # Pad with zero columns to reuse the square weighted GEMM kernel.
        F <- cbind(t(W),matrix(0,n,ncol(X)))
        return(list(score=as.numeric(crossprod(W,wy)),positive=F,negative=empty,
            diagonal=rep(1,n),ypy=sum(wy^2),kind=1L,lambda=lambda,
            df=cache$df,backend=cache$backend,n=n,W=W,wy=wy))
    }
    else if (cache$scenario == "kinship") {
        w <- 1/(1 + lambda * cache$d)
        yt <- as.numeric(crossprod(cache$Q, y))
        WX <- cache$Xt * w
        C <- crossprod(cache$Xt, WX)
        h <- as.numeric(crossprod(cache$Xt, yt * w))
        yy <- sum(w * yt * yt)
        HIX <- cache$backend$prod(cache$Q,WX)
        HIy <- as.numeric(cache$Q %*% (yt * w))
        positive <- cache$Q
        diagonal <- w
        kind <- 1L
    }
    else {
        A <- diag(ncol(cache$U)) + lambda * cache$UU
        RA <- chol(A)
        Uy <- as.numeric(crossprod(cache$U, y))
        AinvUX <- backsolve(RA, forwardsolve(t(RA), cache$UX))
        AinvUy <- as.numeric(backsolve(RA, forwardsolve(t(RA), Uy)))
        C <- cache$XX - lambda * crossprod(cache$UX, AinvUX)
        h <- as.numeric(crossprod(X, y) - lambda * crossprod(cache$UX, AinvUy))
        yy <- as.numeric(crossprod(y) - lambda * crossprod(Uy, AinvUy))
        HIX <- X - lambda * cache$backend$prod(cache$U,AinvUX)
        HIy <- as.numeric(y - lambda * cache$U %*% AinvUy)
        extra_negative <- sqrt(lambda) * forwardsolve(t(RA), cache$Ut)
        kind <- 2L
    }
    R <- chol(C)
    beta <- as.numeric(backsolve(R, forwardsolve(t(R), h)))
    ypy <- as.numeric(yy - crossprod(h, beta))
    if (ypy < 0 && ypy > -1e-08) 
        ypy <- 0
    score <- as.numeric(HIy - HIX %*% beta)
    negative <- rbind(extra_negative, forwardsolve(t(R), t(HIX)))
    list(score = score, positive = positive, negative = negative, diagonal = diagonal, ypy = ypy, kind = kind, lambda = lambda, 
        df = cache$df, backend = cache$backend, n = length(score))
}

cached_orders <- function(n, B, seed, blocks = NULL) {
    if (length(n) != 1L || n < 1 || B < 0 || B != as.integer(B)) 
        stop("Invalid permutation dimensions")
    if (!is.null(blocks) && length(blocks) != n) 
        stop("Invalid exchangeability blocks")
    set.seed(seed)
    out <- matrix(0L, n, as.integer(B))
    if (B) 
        for (b in seq_len(B)) {
            if (is.null(blocks)) 
                out[, b] <- sample.int(n)
            else {
                order <- seq_len(n)
                for (s in split(seq_len(n), blocks)) order[s] <- sample(s, length(s), replace = FALSE)
                out[, b] <- order
            }
        }
    out
}

cached_scan <- function(gene, G, orders = NULL, block_size = 4L, include_observed = TRUE, return_all_r = FALSE, genotype_norm = NULL, 
    observed_reference = NULL) {
    if (nrow(G) != gene$n || any(!is.finite(G))) 
        stop("Incompatible or nonfinite genotypes")
    storage.mode(G) <- "double"
    if (is.null(orders)) 
        orders <- matrix(integer(), nrow(G), 0L)
    if (nrow(orders) != nrow(G)) 
        stop("Permutation dimensions disagree")
    if (ncol(orders) && !gene$backend$cached_bijection_cpp(orders)) 
        stop("Permutation is not a bijection")
    if (is.null(genotype_norm)) 
        genotype_norm <- colSums(G * G)
    if (length(genotype_norm) != ncol(G) || any(!is.finite(genotype_norm))) 
        stop("Invalid genotype norm cache")
    ans <- gene$backend$cached_block_scan_cpp(G, orders, gene$score, gene$positive, gene$negative, gene$diagonal, genotype_norm, 
        gene$ypy, gene$kind, as.integer(block_size), include_observed, return_all_r, gene$backend$blas)
    if (include_observed) {
        ans$t <- ans$r * sqrt(gene$df/pmax(1e-15, 1 - ans$r^2))
        ans$p <- 2 * pt(-abs(ans$t), df = gene$df)
    }
    ans$observed_tie_fallback <- FALSE
    if (include_observed && !is.null(observed_reference) && any(is.finite(ans$r))) {
        best <- max(abs(ans$r), na.rm = TRUE)
        if (sum(abs(abs(ans$r) - best) <= 1e-10, na.rm = TRUE) > 1L) {
            if (!is.null(gene$W)) {
                # Resolve ties directly in whitened coordinates, not via H^-1.
                Z <- gene$W %*% G
                r <- as.numeric(crossprod(Z,gene$wy))/sqrt(colSums(Z^2)*gene$ypy)
                r <- pmin(1,pmax(-1,r))
                stat <- r*sqrt(gene$df/pmax(1e-15,1-r^2))
                reference <- list(r=r,t=stat,p=2*pt(-abs(stat),gene$df),T_gene=max(abs(r)))
            } else reference <- observed_reference()
            if (length(reference$r) != length(ans$r) || any(is.na(reference$r) != is.na(ans$r)) || max(abs(as.numeric(reference$r) - 
                ans$r), na.rm = TRUE) > 1e-08) 
                stop("Observed tie fallback disagrees beyond numerical tolerance")
            ans$r <- as.numeric(reference$r)
            ans$t <- as.numeric(reference$t)
            ans$p <- as.numeric(reference$p)
            ans$T_obs <- reference$T_gene
            ans$observed_tie_fallback <- TRUE
            if (return_all_r) 
                ans$all_r[, 1L] <- ans$r
        }
    }
    ans$lambda <- gene$lambda
    ans$df <- gene$df
    ans
})---"
  state <- new.env(parent=emptyenv())
  state$ready <- FALSE
  expected_md5 <- "232a369f23dc5e1af0d0cd500ef8e3d2"
  core_expressions<-function() {
    # parse(text=) does not normalize Windows line endings as source(file=) does.
    text<-gsub("\r\n","\n",core_source,fixed=TRUE)
    parse(text=gsub("\r","\n",text,fixed=TRUE))
  }
  check_embedded <- function() {
    path<-tempfile();on.exit(unlink(path),add=TRUE)
    writeBin(charToRaw(core_source),path)
    if(unname(tools::md5sum(path))!=expected_md5)stop("Embedded original source integrity check failed")
    invisible(TRUE)
  }
  info <- function() list(version="cached-v3.1-kinfix",backend=if(state$ready&&!is.null(state$backend$blas))"OpenBLAS ILP64" else "Eigen",compiled=state$ready,
    embedded_original_core_md5=expected_md5,cpp_embedded=TRUE,
    cache_directory=if(state$ready)state$cache_dir else NULL,
    discovery_rule="Original pooled genotype-permutation background FDR, additive 1 correction; no BH")
  initialize <- function(cache_dir=getOption("lmm_egene.cache_dir",file.path(tempdir(),"LMM-eGene-cached")),
                         verbose=FALSE) {
    if(state$ready)return(invisible(info()))
    check_embedded()
    for(package in c("Rcpp","RcppEigen"))if(!requireNamespace(package,quietly=TRUE))
      stop("Install dependencies first: install.packages(c('Rcpp','RcppEigen'))")
    dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
    cache_dir<-normalizePath(cache_dir,winslash="/",mustWork=TRUE)
    core<-new.env(parent=environment())
    # Direct the unchanged embedded source into private environments and the chosen build cache.
    core$sourceCpp<-function(...) {
      args<-list(...);args$env<-core;args$cacheDir<-cache_dir
      args$showOutput<-isTRUE(verbose);args$verbose<-FALSE
      do.call(Rcpp::sourceCpp,args)
    }
    backend<-new.env(parent=environment());cached<-new.env(parent=environment())
    if(verbose)message("Preparing embedded C++ kernels; first use may compile them.")
    tryCatch({
      eval(core_expressions(),envir=core)
      Rcpp::sourceCpp(code=cpp_source,env=backend,cacheDir=cache_dir,rebuild=FALSE,
        showOutput=isTRUE(verbose),verbose=FALSE)
      lib<-Sys.getenv("KIN_BLAS","")
      backend$blas<-NULL
      if(nzchar(lib)) {
        backend$dll<-dyn.load(lib)
        backend$blas<-getNativeSymbolInfo("scipy_cblas_dgemm64_",backend$dll)$address
      }
      backend$prod<-if(is.null(backend$blas))`%*%` else
        function(A,B)backend$cached_product_cpp(A,B,backend$blas)
      eval(parse(text=cache_source),envir=cached)
    },error=function(e)stop("LMM-eGene initialization failed: ",conditionMessage(e),
      "\nCompilation requires Rtools matching R on Windows, or an available C++ compiler/make on Linux.",call.=FALSE))
    state$core<-core;state$backend<-backend;state$cached<-cached;state$cache_dir<-cache_dir;state$ready<-TRUE
    invisible(info())
  }
  scalar_integer<-function(x,name,minimum=0L) {
    if(length(x)!=1L||!is.numeric(x)||!is.finite(x)||x!=floor(x)||x<minimum||x>.Machine$integer.max)
      stop("Invalid ",name)
    as.integer(x)
  }
  matrix_numeric<-function(x,name) {
    x<-as.matrix(x)
    if(!is.numeric(x)||length(dim(x))!=2L||!nrow(x)||!ncol(x)||any(!is.finite(x)))
      stop(name," must be a nonempty finite numeric matrix; use model.matrix() for categorical covariates")
    x
  }
  inputs<-function(Y,X,G,G_list,cis,random,subject,K,Z_re,eig,n_genes,gene_ids) {
    reader<-is.function(Y)
    if(reader) {
      if(is.null(X))stop("X is required when Y is a gene-reader function")
      n<-nrow(as.matrix(X))
      if(is.null(n_genes))n_genes<-if(!is.null(G_list))length(G_list)else length(cis)
      ng<-scalar_integer(n_genes,"n_genes",1L);get_y<-Y
    }else {
      if(is.null(dim(Y)))Y<-matrix(Y,ncol=1L)
      Y<-matrix_numeric(Y,"Y");n<-nrow(Y);ng<-ncol(Y);get_y<-function(j)Y[,j]
      if(!is.null(n_genes)&&n_genes!=ng)stop("n_genes disagrees with Y")
      if(is.null(gene_ids))gene_ids<-colnames(Y)
    }
    if(is.null(X))X<-matrix(1,n,1L,dimnames=list(NULL,"Intercept"))
    X<-matrix_numeric(X,"X")
    if(nrow(X)!=n||qr(X)$rank!=ncol(X)||n<=ncol(X)+1L)stop("X rows/rank or residual degrees of freedom are invalid")
    if(!reader&&!is.null(rownames(Y))&&!is.null(rownames(X))&&!identical(rownames(Y),rownames(X)))
      stop("Y and X sample row names/order disagree")
    if(!is.null(G)&&!is.null(G_list))stop("Supply G + cis OR G_list, not both")
    if(is.null(G)&&is.null(G_list))stop("Supply G + cis OR G_list")
    if(is.null(gene_ids)&&!is.null(names(G_list)))gene_ids<-names(G_list)
    if(is.null(gene_ids))gene_ids<-paste0("gene",seq_len(ng))
    gene_ids<-as.character(gene_ids)
    if(length(gene_ids)!=ng||anyNA(gene_ids)||any(!nzchar(gene_ids))||anyDuplicated(gene_ids))stop("Invalid gene IDs")
    if(random=="subject_ri") {
      if(length(subject)!=n||anyNA(subject))stop("Provide one subject ID per expression row")
      subject_factor<-factor(subject);subject<-as.integer(subject_factor);units<-nlevels(subject_factor)
      if(units<2L)stop("At least two subjects are required")
      required_rows<-levels(subject_factor)
    }else {units<-n;required_rows<-rownames(X)}
    validate_g<-function(g) {
      g<-matrix_numeric(g,"Genotypes")
      if(nrow(g)!=units)stop("Genotype rows must match subjects for RI, or expression rows for Kinship/Low rank")
      if(!is.null(rownames(g))&&!is.null(required_rows)&&!identical(rownames(g),required_rows))
        stop("Genotype row names/order disagree with subject levels or expression samples")
      g
    }
    catalog<-!is.null(G)
    if(catalog) {
      G<-validate_g(G)
      if(is.null(cis)&&ng==1L)cis<-list(seq_len(ncol(G)))
      if(!is.list(cis)||length(cis)!=ng)stop("cis must contain one SNP-index vector per gene")
      if(!is.null(names(cis))&&!identical(as.character(names(cis)),gene_ids))stop("cis gene names/order disagree with Y")
      cis<-lapply(cis,function(index) {
        if(is.character(index)) {
          if(is.null(colnames(G))||anyDuplicated(colnames(G)))stop("Unique SNP column names required for character cis indices")
          index<-match(index,colnames(G))
        }
        if(!is.numeric(index)||!length(index)||anyNA(index)||any(index!=floor(index)|index<1|index>ncol(G))||anyDuplicated(index))
          stop("Invalid or duplicate cis SNP indices")
        as.integer(index)
      })
      get_g<-function(j)G[,cis[[j]],drop=FALSE];static_G<-G
    }else {
      if(!is.null(cis)||!is.list(G_list)||length(G_list)!=ng)stop("G_list must contain one genotype matrix per gene; omit cis")
      if(!is.null(names(G_list))&&!identical(as.character(names(G_list)),gene_ids))stop("G_list gene names/order disagree with Y")
      G_list<-lapply(G_list,validate_g);get_g<-function(j)G_list[[j]]
      static_G<-matrix(0,units,1L)
    }
    dat<-list(scenario=random,X=X,G=static_G,subject=subject)
    if(random=="kinship") {
      K<-matrix_numeric(K,"K")
      if(!identical(dim(K),c(n,n))||max(abs(K-t(K)))>1e-8*max(1,max(abs(K))))stop("K must be a symmetric observation-level matrix")
      if(!is.null(rownames(K))&&!is.null(rownames(X))&&!identical(rownames(K),rownames(X)))stop("K sample order disagrees with X")
      if(is.null(eig))eig<-eigen(K,symmetric=TRUE)
      if(length(eig$values)!=n||!identical(dim(eig$vectors),c(n,n))||any(!is.finite(c(eig$values,eig$vectors))))stop("Invalid eig")
      if(min(eig$values)< -1e-8*max(1,max(abs(eig$values))))stop("K is not positive semidefinite")
      dat$K<-K;dat$eig<-eig
    }else if(random=="lowrank") {
      Z_re<-matrix_numeric(Z_re,"Z_re/U")
      if(nrow(Z_re)!=n)stop("Z_re must have one row per expression observation")
      if(!is.null(rownames(Z_re))&&!is.null(rownames(X))&&!identical(rownames(Z_re),rownames(X)))stop("Z_re sample order disagrees with X")
      dat$U<-Z_re
    }
    list(dat=dat,n=n,ng=ng,units=units,get_y=get_y,get_g=get_g,ids=gene_ids,catalog=catalog,cis=cis)
  }
  reference_scan<-function(dat,y,G,lambda) switch(dat$scenario,
    subject_ri=state$core$scan_one_gene_lmm_matrixized(y,dat$X,G,dat$subject,lambda),
    kinship=state$core$scan_one_gene_lmm_kinship(y,dat$X,G,dat$K,lambda,dat$eig),
    lowrank=state$core$scan_one_gene_lmm_lowrank(y,dat$X,G,dat$U,lambda))
  # Only X and K or U enter the REHE left-hand side. Build once per call.
  prepare<-function(dat,estimate_ratio) {
    z<-state$cached$cached_prepare(dat,state$backend)
    if(!estimate_ratio||dat$scenario=="subject_ri")return(z)
    if(dat$scenario=="kinship") {
      MK<-state$core$residualize_matrix(dat$K,dat$X)
      tr<-sum(diag(MK));tr2<-sum(t(MK)*MK)
    } else {
      Ur<-state$core$residualize_matrix(dat$U,dat$X)
      gram<-crossprod(Ur)
      tr<-sum(Ur*Ur);tr2<-sum(gram*gram)
    }
    z$moment<-matrix(c(tr2,tr,tr,z$df+1L),2L,2L)
    z
  }
  estimate<-function(dat,y,cache) {
    if(dat$scenario=="subject_ri") {
      m<-cache$m;dw<-length(y)-m;db<-m-1L
      if(dw<=0||db<=0)return(0)
      r<-as.numeric(qr.resid(cache$qrx,y))
      # Match the original ANOVA's order of subject groups and arithmetic.
      means<-rowsum(r,cache$subject,reorder=FALSE)[,1]/cache$static$counts
      ssw<-sum((r-means[cache$subject])^2)
      msw<-ssw/dw
      msb<-max(0,sum(r^2)-ssw)/db
      b2<-(msb-msw)/cache$n0
      if(!is.finite(b2)||b2<0||msw<=0)return(0)
      return(b2/msw)
    }
    r<-state$core$residualize_vector(y,dat$X)
    q1<-if(dat$scenario=="kinship")as.numeric(crossprod(r,dat$K %*% r)) else
      as.numeric(crossprod(crossprod(dat$U,r)))
    q2<-as.numeric(crossprod(r))
    vc<-tryCatch(as.numeric(solve(cache$moment,c(q1,q2))),
      error=function(e)c(0,q2/max(1,cache$df+1L)))
    max(0,vc[1])/max(.Machine$double.eps,vc[2])
  }
  one_order<-function(dat,blocks) {
    identity<-matrix(seq_len(nrow(dat$G)),ncol=1L)
    if(dat$scenario=="subject_ri")state$core$subject_level_permute_G(identity)[,1]else
      state$core$permute_rows_within_blocks(identity,blocks)[,1]
  }
  validate_orders<-function(x,n,B) {
    if(!is.matrix(x)||!identical(dim(x),c(n,B))||anyNA(x)||any(x!=floor(x)))stop("Invalid permutation-order matrix")
    storage.mode(x)<-"integer"
    if(!state$backend$cached_bijection_cpp(x))stop("Permutation must be a bijection")
    x
  }
  make_plan<-function(dat,ng,B,seed,seeds,orders,blocks,memory_mb) {
    n<-nrow(dat$G)
    if(!is.null(orders)) {
      if(!is.null(seeds)||!is.list(orders)||length(orders)!=ng)stop("Supply orders OR per-gene seeds, not both")
      orders<-lapply(orders,validate_orders,n=n,B=B)
      if(!is.null(blocks)) {
        if(length(blocks)!=n||anyNA(blocks))stop("blocks must match genotype rows")
        if(any(vapply(orders,function(x)any(apply(x,2L,function(z)any(blocks[z]!=blocks))),logical(1))))
          stop("Explicit permutation orders cross the supplied blocks")
      }
      return(list(get=function(j)orders[[j]],finish=function()NULL,policy="explicit orders"))
    }
    if(!is.null(blocks)) {
      if(dat$scenario=="subject_ri")stop("The original RI sampler has no blocks argument; supply validated explicit orders for restricted RI permutations")
      if(length(blocks)!=n||anyNA(blocks))stop("blocks must match genotype rows")
      if(any(lengths(split(seq_len(n),blocks))==1L))
        stop("The original sampler is ambiguous for singleton blocks; supply validated explicit orders rather than silently changing its behavior")
    }
    if(!is.null(seeds)) {
      if(length(seeds)!=ng||any(!is.finite(seeds)|seeds!=floor(seeds)|abs(seeds)>.Machine$integer.max))stop("Invalid permutation_seeds")
      return(list(get=function(j)state$cached$cached_orders(n,B,as.integer(seeds[j]),blocks),
        finish=function()NULL,policy="explicit per-gene seeds"))
    }
    if(length(seed)!=1L||!is.finite(seed)||seed!=floor(seed)||abs(seed)>.Machine$integer.max)stop("Invalid seed")
    if(length(memory_mb)!=1L||!is.finite(memory_mb)||memory_mb<0)stop("Invalid permutation_memory_mb")
    set.seed(as.integer(seed))
    if(as.double(n)*B*ng*4<=memory_mb*1024^2) {
      plan<-replicate(ng,matrix(0L,n,B),simplify=FALSE)
      for(b in seq_len(B))for(j in seq_len(ng))plan[[j]][,b]<-one_order(dat,blocks)
      end_rng<-get(".Random.seed",envir=.GlobalEnv)
      return(list(get=function(j)plan[[j]],finish=function()assign(".Random.seed",end_rng,envir=.GlobalEnv),
        policy="original joint B-outer/gene-inner schedule, in-memory plan"))
    }
    # Keep only B RNG states when an explicit plan would be too large.
    states<-vector("list",B)
    for(b in seq_len(B)) {
      states[[b]]<-get(".Random.seed",envir=.GlobalEnv)
      for(j in seq_len(ng))one_order(dat,blocks)
    }
    end_rng<-get(".Random.seed",envir=.GlobalEnv)
    next_gene<-1L
    get_orders<-function(j) {
      if(j!=next_gene)stop("Streaming RNG plan must be consumed in gene order")
      answer<-matrix(0L,n,B)
      for(b in seq_len(B)) {
        assign(".Random.seed",states[[b]],envir=.GlobalEnv)
        answer[,b]<-one_order(dat,blocks)
        states[[b]]<<-get(".Random.seed",envir=.GlobalEnv)
      }
      next_gene<<-next_gene+1L;answer
    }
    list(get=get_orders,finish=function()assign(".Random.seed",end_rng,envir=.GlobalEnv),
      policy="original joint B-outer/gene-inner schedule, memory-bounded RNG states")
  }
  original_fdr<-function(T_obs,T_perm,alpha=.05) {
    if(length(alpha)!=1L||!is.finite(alpha)||alpha<=0||alpha>=1)stop("alpha must be between 0 and 1")
    T_perm<-as.matrix(T_perm)
    if(!length(T_obs)||nrow(T_perm)!=length(T_obs)||ncol(T_perm)<1L||any(!is.finite(c(T_obs,T_perm))))
      stop("Finite complete observed/background statistics are required; no genes are silently dropped")
    if(is.null(state$fdr)) {
      check_embedded();environment<-new.env(parent=environment())
      for(expression in core_expressions())if(is.call(expression)&&
        identical(expression[[1L]],as.name("<-"))&&identical(expression[[2L]],as.name("contrastive_fdr")))eval(expression,environment)
      state$fdr<-environment$contrastive_fdr
    }
    state$fdr(T_obs,T_perm,alpha=alpha,conservative=TRUE)
  }
  run<-function(Y,X=NULL,G_list=NULL,random=c("subject_ri","kinship","lowrank"),
    subject=NULL,K=NULL,Z_re=NULL,U=NULL,G=NULL,cis=NULL,lambda=NULL,B=20L,alpha=.05,seed=1L,
    permutation_seeds=NULL,permutation_orders=NULL,blocks=NULL,block_size=4L,
    permutation_memory_mb=64,n_genes=NULL,gene_ids=NULL,eig=NULL,return_scans=TRUE,verbose=FALSE) {
    initialize(verbose=verbose);random<-match.arg(random);B<-scalar_integer(B,"B",1L)
    block_size<-scalar_integer(block_size,"block_size",1L)
    if(!is.null(U)){if(!is.null(Z_re))stop("Supply U or Z_re, not both");Z_re<-U}
    input<-inputs(Y,X,G,G_list,cis,random,subject,K,Z_re,eig,n_genes,gene_ids)
    if(!is.null(lambda)) {
      if(!length(lambda)%in%c(1L,input$ng)||any(!is.finite(lambda)|lambda<0))stop("lambda must be nonnegative scalar or one value per gene")
      lambda<-rep(lambda,length.out=input$ng)
    }
    cache<-prepare(input$dat,is.null(lambda))
    plan<-make_plan(input$dat,input$ng,B,seed,permutation_seeds,permutation_orders,blocks,permutation_memory_mb)
    T_obs<-numeric(input$ng);T_perm<-matrix(0,input$ng,B);observed<-if(return_scans)vector("list",input$ng)else NULL
    rows<-vector("list",input$ng)
    for(j in seq_len(input$ng)) {
      y<-as.numeric(input$get_y(j));if(length(y)!=input$n||any(!is.finite(y)))stop("Invalid expression vector for ",input$ids[j])
      genotype<-input$get_g(j);ratio<-if(is.null(lambda))estimate(input$dat,y,cache)else lambda[j]
      gene<-state$cached$cached_gene(cache,y,ratio)
      norm<-if(input$catalog)cache$genotype_norm[input$cis[[j]]]else NULL
      result<-state$cached$cached_scan(gene,genotype,plan$get(j),block_size=block_size,genotype_norm=norm,
        observed_reference=function()reference_scan(input$dat,y,genotype,ratio))
      if(any(!is.finite(c(result$r,result$t,result$p,result$T_obs,result$T_perm))))stop("Invalid association statistics for ",input$ids[j])
      lead<-which.max(abs(result$r));snps<-colnames(genotype)
      if(is.null(snps))snps<-paste0("snp",seq_len(ncol(genotype)))
      T_obs[j]<-result$T_obs;T_perm[j,]<-result$T_perm
      rows[[j]]<-data.frame(gene_id=input$ids[j],n_cis=ncol(genotype),lambda=ratio,df=result$df,
        lead_snp=snps[lead],lead_index=lead,lead_p=result$p[lead],T_obs=result$T_obs,
        observed_tie_fallback=result$observed_tie_fallback,stringsAsFactors=FALSE)
      if(return_scans) {
        fit<-list(r=setNames(result$r,snps),t=setNames(result$t,snps),p=setNames(result$p,snps),
          T_gene=result$T_obs,lambda=ratio,df=result$df,method=paste0("cached_",random))
        observed[[j]]<-fit
      }
      if(verbose&&(j==1L||j%%100L==0L||j==input$ng))message("Scanned ",j," / ",input$ng," genes")
    }
    plan$finish();names(T_obs)<-rownames(T_perm)<-input$ids;colnames(T_perm)<-paste0("perm",seq_len(B))
    if(return_scans)names(observed)<-input$ids
    fdr<-original_fdr(T_obs,T_perm,alpha);genes<-do.call(rbind,rows)
    genes$gene_q<-fdr$qvalue;genes$eGene<-fdr$significant
    structure(list(genes=genes,eGenes=genes$gene_id[genes$eGene],qvalue=setNames(fdr$qvalue,input$ids),
      significant=setNames(fdr$significant,input$ids),T_obs=T_obs,T_perm=T_perm,observed=observed,
      cutoff=fdr$cutoff,fdr_table=fdr$table,obs=observed,fdr=fdr,settings=list(random=random,B=B,alpha=alpha,
        conservative=TRUE,seed=seed,permutation_policy=plan$policy,RNGkind=RNGkind(),block_size=block_size,
        embedded_original_core_md5=expected_md5)),class="lmm_egene_result")
  }
  scan<-function(y,X=NULL,G,random=c("subject_ri","kinship","lowrank"),subject=NULL,K=NULL,
                 Z_re=NULL,U=NULL,lambda=NULL,eig=NULL,verbose=FALSE) {
    initialize(verbose=verbose);random<-match.arg(random)
    if(!is.null(U)){if(!is.null(Z_re))stop("Supply U or Z_re, not both");Z_re<-U}
    input<-inputs(y,X,G,NULL,NULL,random,subject,K,Z_re,eig,NULL,NULL)
    y<-as.numeric(input$get_y(1L));G<-input$get_g(1L)
    cache<-prepare(input$dat,is.null(lambda))
    if(is.null(lambda))lambda<-estimate(input$dat,y,cache)
    result<-state$cached$cached_scan(state$cached$cached_gene(cache,y,lambda),G,
      genotype_norm=cache$genotype_norm,observed_reference=function()reference_scan(input$dat,y,G,lambda))
    if(any(!is.finite(c(result$r,result$t,result$p,result$T_obs))))stop("Invalid association statistics")
    snps<-colnames(G);if(is.null(snps))snps<-paste0("snp",seq_len(ncol(G)))
    list(r=setNames(result$r,snps),t=setNames(result$t,snps),p=setNames(result$p,snps),T_gene=result$T_obs,
      lambda=result$lambda,df=result$df,method=paste0("cached_",random),observed_tie_fallback=result$observed_tie_fallback)
  }
  list(run=run,scan=scan,initialize=initialize,info=info,fdr=original_fdr)
})

# Public source()-style interface. No external R or C++ source files are required.
lmm_egene <- .lmm_egene_internal$run
lmm_egene_scan <- .lmm_egene_internal$scan
lmm_egene_initialize <- .lmm_egene_internal$initialize
lmm_egene_info <- function() .lmm_egene_internal$info()
lmm_egene_fdr <- .lmm_egene_internal$fdr
print.lmm_egene_result <- function(x,...) {
  cat("LMM-eGene cached:",nrow(x$genes),"genes;",length(x$eGenes),"eGenes; B =",x$settings$B,"\n")
  cat("Discovery: unchanged original pooled background FDR with additive 1 correction\n")
  invisible(x)
}
