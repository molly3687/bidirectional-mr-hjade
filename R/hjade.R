# H-JADE estimator and structural matrix normalization.

cjade_hetero <- function(X, Sigmas, m = NULL, max_iter = 300,
                         whitening_rel_tol = 1e-10,
                         fail_on_nonpositive_whitening = TRUE,
                         return_diagnostics = FALSE) {
  # ============================================================
  # Heteroscedastic-noise-adjusted complex-valued cjade_hetero in R
  #
  # Main difference from ordinary JADE:
  #   After noise-adjusted whitening, the fourth-order cumulant
  #   matrices are computed with observation-specific covariance
  #   corrections.
  #
  # This matches the theoretical proof in which the population
  # cumulant matrices depend only on the average standardized
  # fourth cumulants of the effective sources.
  #
  # Inputs:
  #   X      : n x T matrix, columns are observations
  #   Sigmas : either
  #              (i) list of length T, each an n x n noise covariance matrix
  #             (ii) 3D array of dim c(n, n, T)
  #   m      : number of sources/components to estimate; default = n
  #   max_iter : max number of JD iterations
  #
  # Output:
  #   real part of estimated mixing matrix A
  #
  # Note:
  #   This version is designed for the real-valued bi-MR setting,
  #   although complex arithmetic is retained for compatibility
  #   with the original cJADE code.
  # ============================================================
  
  # -----------------------------
  # Helpers
  # -----------------------------
  H <- function(M) {
    Conj(t(M))
  }
  
  czeros <- function(dim_vec) {
    matrix(complex(real = 0, imaginary = 0, length.out = prod(dim_vec)),
           nrow = dim_vec[1], ncol = dim_vec[2])
  }
  
  ceye <- function(sz) {
    diag(rep(1 + 0i, sz))
  }
  
  to_complex_matrix <- function(M) {
    M <- as.matrix(M)
    storage.mode(M) <- "complex"
    M
  }
  
  get_sigma <- function(Sigmas, tt) {
    if (is.list(Sigmas)) {
      return(to_complex_matrix(Sigmas[[tt]]))
    }
    return(to_complex_matrix(Sigmas[, , tt]))
  }
  
  sigma_average <- function(Sigmas, Tn) {
    if (is.list(Sigmas)) {
      out <- 0 * to_complex_matrix(Sigmas[[1]])
      for (tt in seq_len(Tn)) {
        out <- out + to_complex_matrix(Sigmas[[tt]])
      }
      return(out / Tn)
    }
    
    d <- dim(Sigmas)
    if (length(d) == 3) {
      out <- matrix(0 + 0i, nrow = d[1], ncol = d[2])
      for (tt in seq_len(Tn)) {
        out <- out + to_complex_matrix(Sigmas[, , tt])
      }
      return(out / Tn)
    }
    
    stop("Sigmas must be either a list of matrices or a 3D array.")
  }
  
  # -----------------------------
  # Input checks
  # -----------------------------
  X <- as.matrix(X)
  if (!is.numeric(X) && !is.complex(X)) {
    stop("X must be numeric or complex.")
  }
  
  n <- nrow(X)
  Tn <- ncol(X)
  
  if (is.null(m)) {
    m <- n
  }
  
  if (m > n) {
    stop("m cannot be larger than nrow(X).")
  }
  
  if (m < 1) {
    stop("m must be at least 1.")
  }
  
  if (is.list(Sigmas)) {
    if (length(Sigmas) != Tn) {
      stop("If Sigmas is a list, its length must equal ncol(X).")
    }
    for (tt in seq_len(Tn)) {
      St <- as.matrix(Sigmas[[tt]])
      if (nrow(St) != n || ncol(St) != n) {
        stop("Each Sigma matrix in the list must be n x n.")
      }
    }
  } else {
    d <- dim(Sigmas)
    if (length(d) != 3 || d[1] != n || d[2] != n || d[3] != Tn) {
      stop("If Sigmas is an array, it must have dim c(n, n, T).")
    }
  }
  
  # -----------------------------
  # Centering
  # -----------------------------
  row_means <- rowMeans(X)
  X <- X - matrix(row_means, nrow = n, ncol = Tn, byrow = FALSE)
  X <- to_complex_matrix(X)
  
  # -----------------------------
  # Parameters
  # -----------------------------
  nem <- m
  seuil <- 1 / sqrt(Tn) / 100
  Sigma_avg <- sigma_average(Sigmas, Tn)
  
  # ============================================================
  # Noise-adjusted whitening
  # ============================================================
  M0 <- (X %*% H(X)) / Tn - Sigma_avg
  M0 <- Re(M0)
  M0 <- (M0 + t(M0)) / 2
  
  if (any(!is.finite(M0))) {
    stop("Non-finite entries found in whitening matrix M0.")
  }
  
  if (m < n) {
    eig_res <- eigen(M0, symmetric = TRUE)
    Dvals <- eig_res$values
    Ueig <- eig_res$vectors
    
    k <- order(Dvals)
    puiss <- Dvals[k]
    
    if ((n - m) < 1) {
      stop("Case m < n requires n - m >= 1.")
    }
    
    noise_mean <- mean(puiss[1:(n - m)])
    signal_part <- puiss[(n - m + 1):n] - noise_mean
    signal_part[signal_part < 1e-12] <- 1e-12
    
    ibl <- sqrt(signal_part)
    U_sel <- Ueig[, k[(n - m + 1):n], drop = FALSE]
    
    W_real <- diag(1 / as.vector(ibl), nrow = m, ncol = m) %*% t(U_sel)
    IW_real <- U_sel %*% diag(as.vector(ibl), nrow = m, ncol = m)
    
    W <- to_complex_matrix(W_real)
    IW <- to_complex_matrix(IW_real)
    
  } else {
    eig0 <- eigen(M0, symmetric = TRUE)
    d0 <- eig0$values
    U0 <- eig0$vectors
    
    max_d0 <- max(abs(d0))
    eig_tol <- max(1e-14, whitening_rel_tol * max(1, max_d0))
    if (fail_on_nonpositive_whitening && any(d0 <= eig_tol)) {
      stop(sprintf(
        "Noise-adjusted whitening covariance is not sufficiently positive definite: min eigenvalue = %.6e, tolerance = %.6e.",
        min(d0), eig_tol
      ))
    }
    d0[d0 <= eig_tol] <- eig_tol
    
    whitening_eigenvalues <- d0
    whitening_tolerance <- eig_tol
    
    IW_real <- U0 %*% diag(sqrt(d0), nrow = length(d0)) %*% t(U0)
    W_real  <- U0 %*% diag(1 / sqrt(d0), nrow = length(d0)) %*% t(U0)
    
    IW <- to_complex_matrix(IW_real)
    W  <- to_complex_matrix(W_real)
  }
  
  Y <- W %*% X
  
  # ============================================================
  # Heteroscedastic-noise-adjusted cumulant estimation
  #
  # Whitened model:
  #   Y_t = U T_t + xi_t
  #
  # For each t,
  #   Cov(Y_t) = I_m + W Sigma_t W^H.
  #
  # Since the bi-MR data are real-valued, the pseudo-covariance
  # correction uses
  #   E(Y_t Y_t^T) = I_m + W Sigma_t W^T.
  #
  # The fourth-order cumulant tensor is estimated by subtracting
  # the observation-specific Gaussian pairings, rather than using
  # the global empirical covariance as in ordinary JADE.
  # ============================================================
  
  I_m <- ceye(m)
  
  Rtot_array <- array(0 + 0i, dim = c(m, m, Tn))
  Ctot_array <- array(0 + 0i, dim = c(m, m, Tn))
  
  for (tt in seq_len(Tn)) {
    Sigma_t <- get_sigma(Sigmas, tt)
    
    # Whitened noise covariance: E(xi_t xi_t^H)
    Vt_R <- W %*% Sigma_t %*% H(W)
    
    # Whitened noise pseudo-covariance for real-valued Gaussian noise:
    # E(xi_t xi_t^T)
    Vt_C <- W %*% Sigma_t %*% t(W)
    
    Rtot_array[, , tt] <- I_m + Vt_R
    Ctot_array[, , tt] <- I_m + Vt_C
  }
  
  Yl <- czeros(c(1, Tn))
  Ykl <- czeros(c(1, Tn))
  Yjkl <- czeros(c(1, Tn))
  
  Q <- czeros(c(m * m * m * m, 1))
  index <- 1
  
  for (lx in 1:m) {
    Yl <- Y[lx, , drop = FALSE]
    
    for (kx in 1:m) {
      Ykl <- Yl * Conj(Y[kx, , drop = FALSE])
      
      for (jx in 1:m) {
        Yjkl <- Ykl * Conj(Y[jx, , drop = FALSE])
        
        for (ix in 1:m) {
          fourth_moment <-
            (Yjkl %*% t(Y[ix, , drop = FALSE])) / Tn
          
          # Observation-specific Gaussian pairings:
          # average_t {
          #   R_t[ix,jx] R_t[lx,kx]
          # + R_t[ix,kx] R_t[lx,jx]
          # + C_t[ix,lx] Conj(C_t[jx,kx])
          # }
          correction <- mean(
            Rtot_array[ix, jx, ] * Rtot_array[lx, kx, ] +
              Rtot_array[ix, kx, ] * Rtot_array[lx, jx, ] +
              Ctot_array[ix, lx, ] * Conj(Ctot_array[jx, kx, ])
          )
          
          Q[index, 1] <- fourth_moment - correction
          
          index <- index + 1
        }
      }
    }
  }
  
  # ============================================================
  # Computation and reshaping of the significant eigen-matrices
  # Python: Q.reshape(m*m, m*m) with NumPy default C-order
  # Mimic with byrow = TRUE
  # ============================================================
  Qmat <- matrix(Q[, 1], nrow = m * m, ncol = m * m, byrow = TRUE)
  
  eig_Q <- eigen(Qmat)
  Dvals <- eig_Q$values
  Uq <- eig_Q$vectors
  
  la <- Mod(Dvals)
  K <- order(la)
  la <- la[K]
  
  M <- czeros(c(m, nem * m))
  Z <- czeros(c(m, m))
  h <- m * m
  
  for (u_start in seq(1, nem * m, by = m)) {
    Z[,] <- matrix(Uq[, K[h]], nrow = m, ncol = m, byrow = TRUE)
    M[, u_start:(u_start + m - 1)] <- la[h] * Z
    h <- h - 1
  }
  
  # ============================================================
  # Joint approximate diagonalization
  # ============================================================
  Bmat <- matrix(c(
    1 + 0i,  0 + 0i,  0 + 0i,
    0 + 0i,  1 + 0i,  1 + 0i,
    0 + 0i, -1i,      1i
  ), nrow = 3, byrow = TRUE)
  
  Bt <- H(Bmat)
  V <- ceye(m)
  
  encore <- TRUE
  n_iter <- 0
  
  if (m >= 2) {
    while (encore && n_iter < max_iter) {
      encore <- FALSE
      n_iter <- n_iter + 1
      
      for (p in 1:(m - 1)) {
        for (q in (p + 1):m) {
          Ip_idx <- seq(p, nem * m, by = m)
          Iq_idx <- seq(q, nem * m, by = m)
          
          # Computing the Givens angles
          g <- rbind(
            M[p, Ip_idx, drop = FALSE] - M[q, Iq_idx, drop = FALSE],
            M[p, Iq_idx, drop = FALSE],
            M[q, Ip_idx, drop = FALSE]
          )
          
          E <- Re(Bmat %*% (g %*% H(g)) %*% Bt)
          E <- (E + t(E)) / 2
          
          eig_G <- eigen(E, symmetric = TRUE)
          D2 <- eig_G$values
          vcp <- eig_G$vectors
          
          K2 <- order(D2)
          angles <- matrix(vcp[, K2[3]], ncol = 1)
          
          if (angles[1, 1] < 0) {
            angles <- -angles
          }
          
          cval <- sqrt(0.5 + angles[1, 1] / 2.0)
          sval <- 0.5 * (angles[2, 1] - 1i * angles[3, 1]) / cval
          
          if (Mod(sval) > seuil) {
            encore <- TRUE
            pair_idx <- c(p, q)
            
            G <- rbind(
              c(cval, -Conj(sval)),
              c(sval,  cval)
            )
            
            V[, pair_idx] <- V[, pair_idx, drop = FALSE] %*% G
            M[pair_idx, ] <- H(G) %*% M[pair_idx, , drop = FALSE]
            
            M_new <- cbind(
              cval * M[, Ip_idx, drop = FALSE] + sval * M[, Iq_idx, drop = FALSE],
              -Conj(sval) * M[, Ip_idx, drop = FALSE] + cval * M[, Iq_idx, drop = FALSE]
            )
            
            M[, c(Ip_idx, Iq_idx)] <- M_new
          }
        }
      }
    }
  }
  
  # ============================================================
  # Estimation of the mixing matrix and signal separation
  # ============================================================
  A <- IW %*% V
  S <- H(V) %*% Y
  A_real <- Re(A)
  max_imag_A <- max(abs(Im(A)))
  jd_converged <- !encore
  
  if (return_diagnostics) {
    return(list(
      A = A_real,
      whitening_eigenvalues = if (exists("whitening_eigenvalues")) whitening_eigenvalues else NA_real_,
      whitening_tolerance = if (exists("whitening_tolerance")) whitening_tolerance else NA_real_,
      jd_iterations = n_iter,
      jd_converged = jd_converged,
      max_imaginary_mixing = max_imag_A
    ))
  }
  
  return(A_real)
}

normalize_A <- function(A_hat, diag_rel_tol = 1e-10, stability_tol = 1e-8,
                        require_unique_stable = TRUE, return_diagnostics = FALSE) {
  A_hat <- as.matrix(A_hat)

  if (!is.numeric(A_hat) && !is.complex(A_hat)) {
    stop("A_hat must be a numeric or complex matrix.")
  }
  if (!all(dim(A_hat) == c(2, 2))) {
    stop(sprintf("A_hat must be a 2x2 matrix, but got shape (%d, %d).",
                 nrow(A_hat), ncol(A_hat)))
  }
  if (any(!is.finite(Re(A_hat))) || any(!is.finite(Im(A_hat)))) {
    stop("A_hat contains non-finite entries.")
  }

  scale_A <- max(1, max(Mod(A_hat)))
  diag_tol <- max(1e-14, diag_rel_tol * scale_A)

  perms <- list(c(1L, 2L), c(2L, 1L))
  candidates <- list()

  for (ii in seq_along(perms)) {
    perm <- perms[[ii]]
    A_perm <- A_hat[, perm, drop = FALSE]
    diag_vals <- diag(A_perm)

    # A column cannot be normalised if its designated diagonal entry is
    # numerically zero. This matters in particular for the swapped ordering
    # when a true causal coefficient is zero.
    if (any(Mod(diag_vals) <= diag_tol)) next

    A_norm <- sweep(A_perm, 2, diag_vals, FUN = "/")
    if (any(!is.finite(Re(A_norm))) || any(!is.finite(Im(A_norm)))) next

    beta12_hat <- Re(A_norm[1, 2])
    beta21_hat <- Re(A_norm[2, 1])
    stability_product <- abs(beta12_hat * beta21_hat)
    stable <- is.finite(stability_product) &&
      (stability_product < (1 - stability_tol))

    candidates[[length(candidates) + 1L]] <- list(
      permutation = perm,
      A_norm = Re(A_norm),
      beta12 = beta12_hat,
      beta21 = beta21_hat,
      stability_product = stability_product,
      stable = stable
    )
  }

  if (length(candidates) == 0L) {
    stop("No numerically valid column normalisation candidate was available.")
  }

  stable_idx <- which(vapply(candidates, `[[`, logical(1), "stable"))

  if (require_unique_stable) {
    if (length(stable_idx) != 1L) {
      products <- vapply(candidates, `[[`, numeric(1), "stability_product")
      stop(sprintf(
        "Causal recovery did not yield a unique stable ordering; candidate |beta12*beta21| values: %s.",
        paste(format(products, digits = 6), collapse = ", ")
      ))
    }
    best_idx <- stable_idx
  } else {
    products <- vapply(candidates, `[[`, numeric(1), "stability_product")
    best_idx <- which.min(products)
  }

  best <- candidates[[best_idx]]

  if (return_diagnostics) {
    return(list(
      A_normalized = best$A_norm,
      beta12 = best$beta12,
      beta21 = best$beta21,
      stability_product = best$stability_product,
      permutation = best$permutation,
      n_valid_candidates = length(candidates),
      n_stable_candidates = length(stable_idx),
      diagonal_tolerance = diag_tol
    ))
  }

  best$A_norm
}
