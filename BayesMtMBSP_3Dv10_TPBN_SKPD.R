# BayesMtMBSP_3Dv10_TPBN_SKPD.R
library(MASS)
library(Matrix)
library(BayesLogit)

init_tucker_3d <- function(d, rank_vec = c(3, 3, 3), scale = 0.01) {
  r1 <- rank_vec[1]; r2 <- rank_vec[2]; r3 <- rank_vec[3]
  U1 <- matrix(rnorm(d * r1, 0, scale), d, r1); U1 <- qr.Q(qr(U1))
  U2 <- matrix(rnorm(d * r2, 0, scale), d, r2); U2 <- qr.Q(qr(U2))
  U3 <- matrix(rnorm(d * r3, 0, scale), d, r3); U3 <- qr.Q(qr(U3))
  core_array <- array(rnorm(r1 * r2 * r3, 0, scale), dim = c(r1, r2, r3))
  list(core = core_array, U = list(U1, U2, U3))
}

init_skpd_tucker_pair <- function(d, R = 3, rank_vec = c(3, 3, 3), scale = 0.1) {
  list(
    A = lapply(seq_len(R), function(r) init_tucker_3d(d, rank_vec, scale)),
    B = lapply(seq_len(R), function(r) init_tucker_3d(d, rank_vec, scale))
  )
}

reconstruct_tucker_3d <- function(core, U_list) {
  if (is.null(core) || any(is.na(core))) stop("core is NULL or contains NA")
  d <- nrow(U_list[[1]])
  r_dims <- dim(core)
  stopifnot(length(U_list) == 3, 
            ncol(U_list[[1]]) == r_dims[1],
            ncol(U_list[[2]]) == r_dims[2], 
            ncol(U_list[[3]]) == r_dims[3],
            nrow(U_list[[2]]) == d, 
            nrow(U_list[[3]]) == d)
  
  core_mat <- matrix(core, r_dims[1], r_dims[2] * r_dims[3])
  temp <- U_list[[1]] %*% core_mat
  temp <- array(temp, c(d, r_dims[2], r_dims[3]))
  temp <- aperm(temp, c(2, 1, 3))
  temp_mat <- matrix(temp, r_dims[2], d * r_dims[3])
  temp <- U_list[[2]] %*% temp_mat
  temp <- matrix(temp, d * d, r_dims[3])
  out <- temp %*% t(U_list[[3]])
  array(out, c(d, d, d))
}

reconstruct_sum_of_tuckers <- function(A_list, B_list, X = NULL) {
  R <- length(A_list)
  stopifnot(R == length(B_list))
  d <- nrow(A_list[[1]]$U[[1]])
  
  if (is.null(X)) {
    out <- array(0, c(d, d, d))
    for (r in seq_len(R)) {
      A_r <- reconstruct_tucker_3d(A_list[[r]]$core, A_list[[r]]$U)
      B_r <- reconstruct_tucker_3d(B_list[[r]]$core, B_list[[r]]$U)
      out <- out + (A_r * B_r)
    }
    return(out)
  } else {
    n <- dim(X)[4]
    out <- numeric(n)
    for (r in seq_len(R)) {
      A_r <- reconstruct_tucker_3d(A_list[[r]]$core, A_list[[r]]$U)
      B_r <- reconstruct_tucker_3d(B_list[[r]]$core, B_list[[r]]$U)
      C_r <- as.vector(A_r * B_r)
      for (i in 1:n) {
        out[i] <- out[i] + sum(X[,,,i] * C_r)
      }
    }
    return(out)
  }
}

build_design_mat_core <- function(X, A_list, B_list, r_index, side = "A") {
  n <- dim(X)[4]
  d <- dim(X)[1]
  core_dims <- if (side == "A") dim(A_list[[r_index]]$core) else dim(B_list[[r_index]]$core)
  m <- prod(core_dims)
  XA_mat <- matrix(0, n, m)
  
  C_other <- if (side == "A") {
    reconstruct_tucker_3d(B_list[[r_index]]$core, B_list[[r_index]]$U)
  } else {
    reconstruct_tucker_3d(A_list[[r_index]]$core, A_list[[r_index]]$U)
  }
  
  X_mat <- apply(X, 4, function(x) as.vector(x))
  C_vec <- as.vector(C_other)
  proj <- t(X_mat) %*% C_vec
  XA_mat <- matrix(rep(proj, m), nrow = n, ncol = m)
  XA_mat
}

sample_tpbn_params <- function(core, Y, tau2, XA_mat, w1n, lambda, active_dims) {
  n_elem <- prod(active_dims)
  tau2 <- pmax(pmin(tau2, 1e2), 1e-6)
  phi <- pmax(pmin(rbeta(n_elem, 0.5, 0.5) * 0.5, 1 - 1e-3), 1e-3)
  
  XA_mat[is.na(XA_mat) | !is.finite(XA_mat)] <- 0
  w1n <- pmax(w1n, 1e-6)
  
  prior_prec <- ((1 - phi) / (tau2 * phi)) / (lambda^2)
  prior_prec[!is.finite(prior_prec)] <- 1e6
  
  XtWX <- crossprod(XA_mat * sqrt(w1n))
  diag(XtWX) <- diag(XtWX) + prior_prec + 1e-6
  chol_prec <- chol(XtWX)
  inv_prec <- chol2inv(chol_prec)
  
  Y_adjusted <- Y[,2]
  mu <- inv_prec %*% crossprod(XA_mat, w1n * Y_adjusted)
  core_new <- mu + t(chol(inv_prec)) %*% rnorm(n_elem)
  array(core_new, active_dims)
}

BayesSKPD_3D_MtMBSP <- function(
    X, Y, Z = NULL, A1_list, B1_list, gamma_1, A2_list, B2_list, gamma_2,
    lambdaA1 = 1.0, lambdaB1 = 1.0, lambdaA2 = 1.0, lambdaB2 = 1.0,
    n_iter = 1000, burn_in = 200, verbose = TRUE
) {
  n <- dim(X)[4]
  d <- dim(X)[1]
  stopifnot(nrow(Y) == n, ncol(Y) == 2)
  if (is.null(Z)) Z <- matrix(0, n, 0)
  
  # Standardize Z
  Z <- scale(Z, center = TRUE, scale = TRUE)  # Mean 0, SD 1
  p <- ncol(Z)
  R <- length(A1_list)
  stopifnot(R == length(B1_list), R == length(A2_list), R == length(B2_list))
  
  # Binarize Y[,2]
  Y[,2] <- ifelse(Y[,2] > 0.5, 1, 0)
  
  tau2_cont <- 1
  store_gamma_1 <- matrix(0, n_iter, p)
  store_gamma_2 <- matrix(0, n_iter, p)
  store_tau2 <- numeric(n_iter)
  
  trace_A1_cores <- lapply(1:R, function(r) array(NA, dim = c(3, 3, 3, n_iter)))
  trace_B1_cores <- lapply(1:R, function(r) array(NA, dim = c(3, 3, 3, n_iter)))
  trace_A2_cores <- lapply(1:R, function(r) array(NA, dim = c(3, 3, 3, n_iter)))
  trace_B2_cores <- lapply(1:R, function(r) array(NA, dim = c(3, 3, 3, n_iter)))
  
  for (iter in 1:n_iter) {
    mu_cont <- reconstruct_sum_of_tuckers(A1_list, B1_list, X)
    offset_cont <- if (p > 0) as.vector(Z %*% gamma_1) else 0
    resid_cont <- Y[,1] - (mu_cont + offset_cont)
    w1n <- rep(tau2_cont, n)
    
    for (r in 1:R) {
      XA_mat <- build_design_mat_core(X, A1_list, B1_list, r, "A")
      A1_list[[r]]$core <- sample_tpbn_params(
        A1_list[[r]]$core, cbind(resid_cont, resid_cont), tau2_cont,
        XA_mat, w1n, lambdaA1, dim(A1_list[[r]]$core)
      )
      trace_A1_cores[[r]][,,,iter] <- A1_list[[r]]$core
    }
    
    mu_cont <- reconstruct_sum_of_tuckers(A1_list, B1_list, X)
    resid_cont <- Y[,1] - (mu_cont + offset_cont)
    for (r in 1:R) {
      XA_mat <- build_design_mat_core(X, A1_list, B1_list, r, "B")
      B1_list[[r]]$core <- sample_tpbn_params(
        B1_list[[r]]$core, cbind(resid_cont, resid_cont), tau2_cont,
        XA_mat, w1n, lambdaB1, dim(B1_list[[r]]$core)
      )
      trace_B1_cores[[r]][,,,iter] <- B1_list[[r]]$core
    }
    
    mu_cont <- reconstruct_sum_of_tuckers(A1_list, B1_list, X)
    if (p > 0) {
      WZ <- Z * sqrt(w1n)
      Sigma_g1 <- chol2inv(chol(crossprod(WZ) + diag(1e-6, p)))
      mu_g1 <- Sigma_g1 %*% crossprod(WZ, Y[,1] - mu_cont)
      gamma_1 <- mvrnorm(1, mu_g1, Sigma_g1 / tau2_cont)
    }
    
    resid_cont <- Y[,1] - (mu_cont + if (p > 0) Z %*% gamma_1 else 0)
    tau2_cont <- 1 / rgamma(1, 1 + n/2, 1 + sum(resid_cont^2)/2)
    tau2_cont <- pmax(pmin(tau2_cont, 1e2), 1e-6)
    
    eta <- reconstruct_sum_of_tuckers(A2_list, B2_list, X)
    offset_bin <- if (p > 0) as.vector(Z %*% gamma_2) else 0
    w <- BayesLogit::rpg(n, 1, eta + offset_bin)
    w <- pmax(w, 1e-3)
    tilde_y <- (Y[,2] - 0.5) / w
    if (p > 0) {
      WZ <- Z * sqrt(w)
      prior_prec <- 10  # Increased to 10 for stronger regularization
      Sigma_g2 <- chol2inv(chol(crossprod(WZ) + diag(prior_prec, p)))
      mu_g2 <- Sigma_g2 %*% crossprod(WZ, tilde_y)
      gamma_2 <- mvrnorm(1, mu_g2, Sigma_g2)
    }
    
    for (r in 1:R) {
      XA_mat <- build_design_mat_core(X, A2_list, B2_list, r, "A")
      A2_list[[r]]$core <- sample_tpbn_params(
        A2_list[[r]]$core, cbind(0, tilde_y), 1,
        XA_mat, w, lambdaA2, dim(A2_list[[r]]$core)
      )
      trace_A2_cores[[r]][,,,iter] <- A2_list[[r]]$core
    }
    
    eta <- reconstruct_sum_of_tuckers(A2_list, B2_list, X)
    w <- BayesLogit::rpg(n, 1, eta + offset_bin)
    w <- pmax(w, 1e-3)
    tilde_y <- (Y[,2] - 0.5) / w
    for (r in 1:R) {
      XA_mat <- build_design_mat_core(X, A2_list, B2_list, r, "B")
      B2_list[[r]]$core <- sample_tpbn_params(
        B2_list[[r]]$core, cbind(0, tilde_y), 1,
        XA_mat, w, lambdaB2, dim(B2_list[[r]]$core)
      )
      trace_B2_cores[[r]][,,,iter] <- B2_list[[r]]$core
    }
    
    eta <- reconstruct_sum_of_tuckers(A2_list, B2_list, X)
    if (p > 0) {
      WZ <- Z * sqrt(w)
      prior_prec <- 10
      Sigma_g2 <- chol2inv(chol(crossprod(WZ) + diag(prior_prec, p)))
      mu_g2 <- Sigma_g2 %*% crossprod(WZ, tilde_y)
      gamma_2 <- mvrnorm(1, mu_g2, Sigma_g2)
    }
    
    store_gamma_1[iter,] <- gamma_1
    store_gamma_2[iter,] <- gamma_2
    store_tau2[iter] <- tau2_cont
    
    if (verbose && iter %% 50 == 0) {
      cat(sprintf("Iteration %d/%d: tau2_cont = %.4f, gamma_2 = %s\n", 
                  iter, n_iter, tau2_cont, paste(round(gamma_2, 3), collapse = ", ")))
    }
  }
  
  list(
    A1_list = A1_list, B1_list = B1_list, gamma_1 = gamma_1,
    A2_list = A2_list, B2_list = B2_list, gamma_2 = gamma_2,
    tau2_cont = tau2_cont,
    trace_gamma_1 = store_gamma_1,
    trace_gamma_2 = store_gamma_2,
    trace_tau2 = store_tau2,
    trace_A1_cores = trace_A1_cores,
    trace_B1_cores = trace_B1_cores,
    trace_A2_cores = trace_A2_cores,
    trace_B2_cores = trace_B2_cores
  )
}