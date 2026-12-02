# Core likelihood and optimization routines for probit regression.

#   X is the design matrix (one row per patient) and y is the vector. 
# of bianry outcomes. beta contains one coefficient per column of X.

probit_loglik <- function(beta, X, y, eps = 1e-12) {
  eta <- drop(X %*% beta)
  p <- pmin(pmax(pnorm(eta), eps), 1 - eps)
  sum(y * log(p) + (1 - y) * log1p(-p))
}

probit_derivatives <- function(beta, X, y, eps = 1e-12) {
  eta <- drop(X %*% beta)
  p <- pmin(pmax(pnorm(eta), eps), 1 - eps)
  phi <- dnorm(eta)
  pq <- p * (1 - p)

  a <- phi / pq
  score <- drop(crossprod(X, a * (y - p)))

  # a'(eta) for a(eta) = phi(eta) / {Phi(eta)[1-Phi(eta)]}.
  a_prime <- a * (-eta - phi * (1 - 2 * p) / pq)
  observed_weights <- (y - p) * a_prime - phi^2 / pq
  hessian <- crossprod(X, X * observed_weights)

  fisher_weights <- phi^2 / pq
  fisher_information <- crossprod(X, X * fisher_weights)

  list(
    eta = eta,
    fitted = p,
    score = score,
    hessian = hessian,
    fisher_information = fisher_information
  )
}

fit_probit <- function(X, y, method = c("newton", "fisher"),
                       beta_start = NULL, tol = 1e-8, max_iter = 100,
                       step_halving = TRUE) {
  method <- match.arg(method)
  X <- as.matrix(X)
  y <- as.numeric(y)

  if (nrow(X) != length(y)) stop("X and y have incompatible dimensions.")
  if (any(!y %in% c(0, 1))) stop("y must contain only zeroes and ones.")

  if (is.null(beta_start)) {
    beta_start <- rep(0, ncol(X))
    intercept_column <- which(apply(X, 2, function(z) all(abs(z - 1) < 1e-12)))
    if (length(intercept_column) == 1L) {
      beta_start[intercept_column] <- qnorm(mean(y))
    }
  }

  beta <- as.numeric(beta_start)
  names(beta) <- colnames(X)
  trajectory <- list(beta)
  loglik_history <- probit_loglik(beta, X, y)
  converged <- FALSE

  for (iteration in seq_len(max_iter)) {
    derivatives <- probit_derivatives(beta, X, y)

    if (method == "newton") {
      raw_step <- -drop(solve(derivatives$hessian, derivatives$score))
    } else {
      raw_step <- drop(solve(derivatives$fisher_information, derivatives$score))
    }

    step <- raw_step
    candidate <- beta + step
    candidate_loglik <- probit_loglik(candidate, X, y)

    if (step_halving) {
      halvings <- 0L
      while (candidate_loglik < tail(loglik_history, 1) && halvings < 25L) {
        step <- step / 2
        candidate <- beta + step
        candidate_loglik <- probit_loglik(candidate, X, y)
        halvings <- halvings + 1L
      }
    }

    beta <- candidate
    names(beta) <- colnames(X)
    trajectory[[length(trajectory) + 1L]] <- beta
    loglik_history <- c(loglik_history, candidate_loglik)

    if (max(abs(step)) < tol) {
      converged <- TRUE
      break
    }
  }

  trajectory_matrix <- do.call(rbind, trajectory)
  colnames(trajectory_matrix) <- colnames(X)

  list(
    coefficients = beta,
    fitted.values = probit_derivatives(beta, X, y)$fitted,
    logLik = tail(loglik_history, 1),
    iterations = nrow(trajectory_matrix) - 1L,
    converged = converged,
    trajectory = trajectory_matrix,
    loglik_history = loglik_history,
    method = method
  )
}