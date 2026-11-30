# Fast two-trait H-JADE with SNP-specific, diagonal Gaussian errors.
# Fourth-order noise pairings are corrected separately for each SNP.
# This numerical implementation is used exclusively by realdata_hjade.R;
# hjade.R retains the general implementation used for simulation experiments.
# Input x1, x2: LD-score-normalised, genotype-SD-scaled GWAS coefficients.
# Input v1, v2: corresponding SNP-specific sampling variances.

.hjade_powers <- rbind(
  c(1L, 0L), c(0L, 1L),
  c(2L, 0L), c(1L, 1L), c(0L, 2L),
  c(3L, 0L), c(2L, 1L), c(1L, 2L), c(0L, 3L),
  c(4L, 0L), c(3L, 1L), c(2L, 2L), c(1L, 3L), c(0L, 4L)
)
.hjade_names <- c(
  paste0("x", .hjade_powers[, 1L], .hjade_powers[, 2L]),
  "v1", "v2", "v1sq", "v1v2", "v2sq"
)

hjade_check_input <- function(x1, x2, v1, v2) {
  n <- length(x1)
  if (n < 5L || length(x2) != n || length(v1) != n || length(v2) != n)
    stop("x1, x2, v1, and v2 must be equal-length vectors (N >= 5).")
  if (!is.numeric(x1) || !is.numeric(x2) ||
      !is.numeric(v1) || !is.numeric(v2) ||
      any(!is.finite(x1)) || any(!is.finite(x2)) ||
      any(!is.finite(v1)) || any(!is.finite(v2)) ||
      any(v1 < 0) || any(v2 < 0))
    stop("Inputs must be finite numeric vectors with nonnegative noise variances.")
  invisible(n)
}

# Direct sums: convenient for cross-validation and non-bootstrap use.
hjade_sums <- function(x1, x2, v1, v2) {
  hjade_check_input(x1, x2, v1, v2)
  ans <- numeric(length(.hjade_names))
  names(ans) <- .hjade_names
  for (k in seq_len(nrow(.hjade_powers))) {
    p <- .hjade_powers[k, 1L]
    q <- .hjade_powers[k, 2L]
    ans[k] <- sum(x1^p * x2^q)
  }
  ans["v1"] <- sum(v1)
  ans["v2"] <- sum(v2)
  ans["v1sq"] <- sum(v1^2)
  ans["v1v2"] <- sum(v1 * v2)
  ans["v2sq"] <- sum(v2^2)
  ans
}

# Only called once per trait pair. Returns (N+1) x 19 prefix sums.
# Row 1 stores zero, so a SNP block [a,b] sums to prefix[b+1,]-prefix[a,].
hjade_prefix_sums <- function(x1, x2, v1, v2) {
  n <- hjade_check_input(x1, x2, v1, v2)
  pp <- matrix(0, nrow = n + 1L, ncol = length(.hjade_names),
               dimnames = list(NULL, .hjade_names))
  for (k in seq_len(nrow(.hjade_powers))) {
    p <- .hjade_powers[k, 1L]
    q <- .hjade_powers[k, 2L]
    pp[-1L, k] <- cumsum(x1^p * x2^q)
  }
  pp[-1L, "v1"] <- cumsum(v1)
  pp[-1L, "v2"] <- cumsum(v2)
  pp[-1L, "v1sq"] <- cumsum(v1^2)
  pp[-1L, "v1v2"] <- cumsum(v1 * v2)
  pp[-1L, "v2sq"] <- cumsum(v2^2)
  pp
}

.hjade_expect_product <- function(a, b, e) {
  # a0+a1*v1+a2*v2 times b0+b1*v1+b2*v2.
  a[1L]*b[1L] +
    (a[1L]*b[2L] + a[2L]*b[1L])*e[1L] +
    (a[1L]*b[3L] + a[3L]*b[1L])*e[2L] +
    a[2L]*b[2L]*e[3L] +
    (a[2L]*b[3L] + a[3L]*b[2L])*e[4L] +
    a[3L]*b[3L]*e[5L]
}

hjade_fit_from_sums <- function(sums, n, max_iter = 500L, return_diagnostics = FALSE) {
  if (length(n) != 1L || !is.finite(n) || n < 5L)
    stop("n must be the number of SNP observations (at least 5).")
  if (!all(.hjade_names %in% names(sums)))
    stop("Sufficient-statistic vector has missing fields.")
  ss <- as.numeric(sums[.hjade_names]) / n
  names(ss) <- .hjade_names
  if (any(!is.finite(ss))) stop("Invalid input sums.")
  mu1 <- ss["x10"]
  mu2 <- ss["x01"]
  ex11 <- ss["x20"] - mu1^2
  ex12 <- ss["x11"] - mu1*mu2
  ex22 <- ss["x02"] - mu2^2
  cov_x <- matrix(c(ex11, ex12, ex12, ex22), nrow = 2L)
  M0 <- cov_x - diag(c(ss["v1"], ss["v2"]), nrow = 2L)
  M0 <- (M0 + t(M0)) / 2
  if (any(!is.finite(M0))) stop("Nonfinite noise-adjusted covariance.")
  eig <- eigen(M0, symmetric = TRUE)
  unclamped_eig <- eig$values
  d0 <- pmax(eig$values, 1e-12) # regularise the estimated signal covariance
  U0 <- eig$vectors
  W <- U0 %*% diag(1 / sqrt(d0), 2L) %*% t(U0)
  IW <- U0 %*% diag(sqrt(d0), 2L) %*% t(U0)

  # Central fourth-order monomials of x=(x1,x2), indexed by degree of x1.
  raw_moment <- function(p, q) {
    if (p == 0L && q == 0L) return(1)
    ss[paste0("x", p, q)]
  }
  cm4 <- numeric(5L)
  for (r in 0:4) {
    q <- 4L - r
    acc <- 0
    for (a in 0:r) for (b in 0:q) {
      acc <- acc + choose(r, a) * choose(q, b) *
        (-mu1)^(r-a) * (-mu2)^(q-b) * raw_moment(a, b)
    }
    cm4[r + 1L] <- acc
  }
  # Whitened fourth-order monomials, indexed by degree of y2:
  # y1^4, y1^3*y2, y1^2*y2^2, y1*y2^3, y2^4.
  ym4 <- numeric(5L)
  for (n2 in 0:4) {
    n1 <- 4L - n2
    acc <- 0
    for (a in 0:n1) for (b in 0:n2) {
      acc <- acc + choose(n1, a) * choose(n2, b) *
        W[1L, 1L]^a * W[1L, 2L]^(n1-a) *
        W[2L, 1L]^b * W[2L, 2L]^(n2-b) * cm4[a+b+1L]
    }
    ym4[n2 + 1L] <- acc
  }

  # Observation-specific Gaussian pairing corrections.
  em <- unname(ss[c("v1", "v2", "v1sq", "v1v2", "v2sq")])
  a <- c(1, W[1L,1L]^2, W[1L,2L]^2)
  b <- c(0, W[1L,1L]*W[2L,1L], W[1L,2L]*W[2L,2L])
  c0 <- c(1, W[2L,1L]^2, W[2L,2L]^2)
  qv <- c(
    ym4[1L] - 3*.hjade_expect_product(a, a, em),
    ym4[2L] - 3*.hjade_expect_product(a, b, em),
    ym4[3L] - .hjade_expect_product(a, c0, em) -
                 2*.hjade_expect_product(b, b, em),
    ym4[4L] - 3*.hjade_expect_product(c0, b, em),
    ym4[5L] - 3*.hjade_expect_product(c0, c0, em)
  )

  # Original 2x2 JADE tensor ordering: l,k,j,i (i varies fastest),
  # then NumPy/C-order reshape into 4x4 matrix.
  Q <- complex(length = 16L)
  loc <- 1L
  for (l in 1:2) for (k in 1:2) for (j in 1:2) for (i in 1:2) {
    Q[loc] <- qv[(i == 2L) + (j == 2L) + (k == 2L) + (l == 2L) + 1L]
    loc <- loc + 1L
  }
  Qmat <- matrix(Q, nrow = 4L, ncol = 4L, byrow = TRUE)

  # Eigenmatrix selection followed by the two-dimensional JADE rotations.
  eq <- eigen(Qmat)
  kval <- order(Mod(eq$values))
  la <- Mod(eq$values)[kval]
  V <- diag(rep(1+0i, 2L))
  MM <- matrix(0+0i, nrow = 2L, ncol = 4L)
  for (u_start in c(1L, 3L)) {
    h <- if (u_start == 1L) 4L else 3L
    Z <- matrix(eq$vectors[, kval[h]], 2L, 2L, byrow = TRUE)
    MM[, u_start:(u_start+1L)] <- la[h] * Z
  }
  B <- matrix(c(1+0i,0+0i,0+0i, 0+0i,1+0i,1+0i,
                0+0i,-1i,1i), nrow = 3L, byrow = TRUE)
  Bt <- Conj(t(B))
  seuil <- 1/sqrt(n)/100
  encore <- TRUE
  n_iter <- 0L
  while (encore && n_iter < max_iter) {
    encore <- FALSE
    n_iter <- n_iter + 1L
    # Only (p,q)=(1,2) exists in 2D.
    Ip <- c(1L, 3L)
    Iq <- c(2L, 4L)
    g <- rbind(MM[1L, Ip, drop=FALSE] - MM[2L, Iq, drop=FALSE],
               MM[1L, Iq, drop=FALSE], MM[2L, Ip, drop=FALSE])
    E <- Re(B %*% (g %*% Conj(t(g))) %*% Bt)
    E <- (E + t(E))/2
    e2 <- eigen(E, symmetric=TRUE)
    angles <- matrix(e2$vectors[, order(e2$values)[3L]], ncol=1L)
    if (angles[1L, 1L] < 0) angles <- -angles
    cval <- sqrt(0.5 + angles[1L,1L]/2)
    sval <- 0.5*(angles[2L,1L]-1i*angles[3L,1L])/cval
    if (Mod(sval) > seuil) {
      encore <- TRUE
      G <- rbind(c(cval,-Conj(sval)),c(sval,cval))
      V <- V %*% G
      MM <- Conj(t(G)) %*% MM
      Mnew <- cbind(cval*MM[, Ip,drop=FALSE]+sval*MM[, Iq,drop=FALSE],
                    -Conj(sval)*MM[, Ip,drop=FALSE]+cval*MM[, Iq,drop=FALSE])
      MM[, c(Ip,Iq)] <- Mnew
    }
  }
  A <- Re(IW %*% V)
  if (any(!is.finite(A))) stop("H-JADE returned nonfinite mixing matrix.")
  if (!return_diagnostics) return(A)
  list(A = A, whiten_eigen_min = min(unclamped_eig),
       whiten_eigen_max = max(unclamped_eig),
       whiten_clamped = any(unclamped_eig < 1e-12),
       jade_iterations = n_iter, jade_converged = !encore,
       fourth_cumulants = qv,
       cumulant_spectrum = sort(Mod(eq$values), decreasing=TRUE))
}

# Two-trait interface with SNP-specific heteroscedastic correction.
cjade_hetero <- function(X, Sigmas, m = NULL, max_iter = 300L, return_diagnostics = FALSE) {
  X <- as.matrix(X)
  if (nrow(X) != 2L || !(is.numeric(X) && !is.complex(X)) ||
      (!is.null(m) && m != 2L))
    stop("Optimized H-JADE supports real 2xN inputs with m=2 only.")
  n <- ncol(X)
  if (is.list(Sigmas)) {
    if (length(Sigmas) != n) stop("Length of Sigmas must equal N.")
    v1 <- v2 <- numeric(n)
    for (j in seq_len(n)) {
      sj <- Sigmas[[j]]
      if (!identical(dim(sj), c(2L,2L)) ||
          max(abs(sj[1L,2L]), abs(sj[2L,1L])) > 1e-12)
        stop("Only diagonal 2x2 noise covariance is supported.")
      v1[j] <- Re(sj[1L,1L]); v2[j] <- Re(sj[2L,2L])
    }
  } else {
    if (!identical(dim(Sigmas), c(2L, 2L, n)))
      stop("Sigmas must be a 2x2xN array or a length-N list.")
    if (any(abs(Sigmas[1L,2L,]) > 1e-12) ||
        any(abs(Sigmas[2L,1L,]) > 1e-12))
      stop("Only diagonal 2x2 noise covariance is supported.")
    v1 <- Re(Sigmas[1L,1L,]); v2 <- Re(Sigmas[2L,2L,])
  }
  ss <- hjade_sums(X[1L,], X[2L,], v1, v2)
  hjade_fit_from_sums(ss, n, max_iter=max_iter, return_diagnostics=return_diagnostics)
}

# Two-permutation normalization; select the branch with the smaller
# absolute product of the two off-diagonal coefficients.
normalize_A <- function(A_hat) {
  A_hat <- as.matrix(A_hat)
  if (!identical(dim(A_hat), c(2L, 2L))) stop("A_hat must be 2x2.")
  candidates <- list()
  for (perm in list(c(1L,2L), c(2L,1L))) {
    A_perm <- A_hat[, perm, drop=FALSE]
    A_norm <- sweep(A_perm, 2L, diag(A_perm), FUN="/")
    prod_val <- Mod(A_norm[1L,2L]*A_norm[2L,1L])
    candidates[[length(candidates)+1L]] <- list(prod=prod_val, A_norm=A_norm)
  }
  prod_vec <- vapply(candidates, function(z) z$prod, numeric(1L))
  if (any(!is.finite(prod_vec))) stop("Invalid normalization (zero diagonal or NaN).")
  candidates[[which.min(prod_vec)]]$A_norm
}

hjade_beta_from_sums <- function(sums, n, max_iter=500L, return_diagnostics=FALSE) {
  fit <- hjade_fit_from_sums(sums, n, max_iter, return_diagnostics=return_diagnostics)
  if (return_diagnostics) {
    AA <- normalize_A(fit$A)
    fit$normalized_A <- AA
    fit$beta12 <- as.numeric(AA[1L,2L])
    fit$beta21 <- as.numeric(AA[2L,1L])
    fit$stability_product <- abs(fit$beta12 * fit$beta21)
    return(fit)
  }
  AA <- normalize_A(fit)
  vals <- c(beta12=as.numeric(AA[1L,2L]),
            beta21=as.numeric(AA[2L,1L]))
  if (!all(is.finite(vals))) stop("Nonfinite H-JADE causal estimates.")
  vals
}
