#' Main model fitting function
#'
#' This is the main model fitting function for Bayesian framework with ISP and
#' MRF priors.
#'
#' @param Y binary response vector containing 0 and 1.
#' @param X numeric n by G design matrix; G is the predictor dimensionality.
#' @param regression_id vector of length n identifying the regression for each row.
#' @param n_iter total MCMC iterations.
#' @param burn number discarded.
#' @param thin thinning interval.
#' @param alpha length-K baseline log-odds for selection.
#' @param p1 scalar or length-K prior probability for a 1-to-1 transition.
#' @param p2 scalar or length-K prior probability for a 0-to-1 transition.
#' @param sigma_lambda2 fixed prior variance for both regression-specific lambda vectors.
#' @param dependency include adjacent-gene first-order Markov factors in the MRF.
#' @param strength connect regressions through Theta; if FALSE, Theta is fixed at zero.
#' @param gamma_update gamma algorithm: stochastic add/delete/switch search or coordinate Gibbs.
#' @param tau active-coefficient slab variance.
#' @param intercept_scale intercept prior variance.
#' @param alpha1,alpha2 Gamma(shape, rate) prior for each unique Theta edge.
#' @param theta_init positive initial off-diagonal edge value.
#' @param theta_proposal log-scale random-walk SD.
#' @param standardize standardize columns within each regression.
#' @param seed RNG seed.
#' @return an object with posterior summaries and retained draws.
#' @export
Main <- function(Y, X, regression_id,
                        n_iter = 4000L, burn = 2000L,
                        thin = 2L, alpha = -2, p1 = 0.75,
                        p2 = 0.1, sigma_lambda2 = 1,
                        dependency = TRUE, strength = TRUE,
                        tau = 10,
                        intercept_scale = 1e4,
                        gamma_update = c("stochastic", "coordinate"),
                        alpha1 = 2, alpha2 = 2,
                        theta_init = 0.2, theta_proposal = 0.12,
                        standardize = TRUE, seed = 1L) {
  X <- as.matrix(X)
  n <- nrow(X); G <- ncol(X)
  gene_names <- colnames(X)
  if (is.null(gene_names)) gene_names <- paste0("gene_", seq_len(G))
  gamma_update <- match.arg(gamma_update)
  if (length(dependency) != 1L || is.na(dependency) || !is.logical(dependency))
    stop("dependency must be TRUE or FALSE")
  if (length(strength) != 1L || is.na(strength) || !is.logical(strength))
    stop("strength must be TRUE or FALSE")
  if (strength && (!is.finite(theta_init) || theta_init <= 0))
    stop("theta_init must be positive when strength=TRUE")
  if (strength && (length(alpha1) != 1L || length(alpha2) != 1L ||
                   !is.finite(alpha1) || !is.finite(alpha2) ||
                   alpha1 <= 0 || alpha2 <= 0))
    stop("alpha1 and alpha2 must be positive Gamma shape and rate values")
  if (length(Y) != n || length(regression_id) != n)
    stop("Y and regression_id must have one value per row of X")
  if (anyNA(X) || anyNA(Y) || anyNA(regression_id))
    stop("Inputs cannot contain missing values")
  if (any(!Y %in% 0:1)) stop("Y must contain only 0 and 1")
  regression_levels <- unique(as.character(regression_id))
  K <- length(regression_levels)
  if (K < 2L) stop("regression_id must identify at least two regressions")
  if (length(p1) == 1L) p1 <- rep(p1, K)
  if (length(p2) == 1L) p2 <- rep(p2, K)
  if (length(p1) != K || length(p2) != K || any(!is.finite(p1)) ||
      any(!is.finite(p2)) || any(p1 <= 0 | p1 >= 1) || any(p2 <= 0 | p2 >= 1))
    stop("p1 and p2 must be probabilities in (0,1), each scalar or length K")
  if (length(sigma_lambda2) != 1L || !is.finite(sigma_lambda2) || sigma_lambda2 <= 0)
    stop("sigma_lambda2 must be a positive fixed variance")
  lambda1_mean <- stats::qlogis(p1); lambda2_mean <- stats::qlogis(p2)
  lambda1 <- lambda1_mean; lambda2 <- lambda2_mean
  row_groups <- match(as.character(regression_id), regression_levels)
  idx <- split(seq_len(n), factor(row_groups, levels = seq_len(K)))
  if (any(lengths(idx) < 2L)) stop("Each regression must contain at least two samples")
  Y_list <- lapply(idx, function(i) as.integer(Y[i]))
  X_list <- lapply(idx, function(i) X[i, , drop = FALSE])
  if (length(alpha) == 1L) alpha <- rep(alpha, K)
  stopifnot(length(alpha) == K, tau > 0, intercept_scale > 0,
            burn < n_iter, thin > 0)
  xm <- xs <- vector("list", K)
  for (k in seq_len(K)) {
    xm[[k]] <- colMeans(X_list[[k]])
    xs[[k]] <- apply(X_list[[k]], 2L, stats::sd); xs[[k]][!is.finite(xs[[k]]) | xs[[k]] == 0] <- 1
    if (standardize) X_list[[k]] <- sweep(sweep(X_list[[k]], 2L, xm[[k]], "-"), 2L, xs[[k]], "/")
  }
  set.seed(seed)
  beta <- matrix(0, G, K); gamma <- matrix(0L, G, K)
  intercept <- vapply(Y_list, function(y) stats::qnorm((sum(y)+.5)/(length(y)+1)), numeric(1))
  Theta <- matrix(if (strength) theta_init else 0, K, K); diag(Theta) <- 0
  keep <- seq.int(burn + 1L, n_iter, by = thin); S <- length(keep)
  beta_draw <- array(NA_real_, c(S, G, K)); gamma_draw <- array(NA_integer_, c(S, G, K))
  theta_draw <- array(NA_real_, c(S, K, K))
  int_draw <- matrix(NA_real_, S, K); lambda1_draw <- lambda2_draw <- matrix(NA_real_, S, K)
  acc <- matrix(0L, K, K); lambda_acc <- matrix(0L, 2L, K); s <- 0L
  lambda_prop <- min(0.5, sqrt(sigma_lambda2) / 3)
  for (it in seq_len(n_iter)) {
    ans <- cpp_probit_sweep(X_list, Y_list, beta, gamma,
                         intercept, Theta, alpha, tau,
                         intercept_scale, lambda1, lambda2,
                         dependency, gamma_update == "stochastic")
    beta <- ans$beta; gamma <- ans$gamma; intercept <- ans$intercept
    if (dependency) for (k in seq_len(K)) {
      prev <- gamma[-G, k]; nextg <- gamma[-1L, k]
      for (which_lambda in 1:2) {
        use <- if (which_lambda == 1L) prev == 1L else prev == 0L
        cur <- if (which_lambda == 1L) lambda1[k] else lambda2[k]
        mu <- if (which_lambda == 1L) lambda1_mean[k] else lambda2_mean[k]
        prop <- cur + stats::rnorm(1L, 0, lambda_prop)
        ll <- function(x) sum(nextg[use] * x - if (x > 0) x + log1p(exp(-x)) else log1p(exp(x)))
        logr <- ll(prop) - ll(cur) +
          stats::dnorm(prop, mu, sqrt(sigma_lambda2), log=TRUE) -
          stats::dnorm(cur, mu, sqrt(sigma_lambda2), log=TRUE)
        if (log(stats::runif(1L)) < logr) {
          if (which_lambda == 1L) lambda1[k] <- prop else lambda2[k] <- prop
          lambda_acc[which_lambda, k] <- lambda_acc[which_lambda, k] + 1L
        }
      }
    }
    if (strength) {
      for (k in seq_len(K - 1L)) for (l in (k + 1L):K) {
        old <- Theta[k, l]; prop <- exp(log(old) + stats::rnorm(1L, 0, theta_proposal))
        lp_old <- cpp_mrf_log_pseudolik(gamma, Theta, alpha, lambda1, lambda2, dependency) +
          stats::dgamma(old, alpha1, alpha2, log = TRUE) + log(old)
        Tp <- Theta; Tp[k, l] <- Tp[l, k] <- prop
        lp_new <- cpp_mrf_log_pseudolik(gamma, Tp, alpha, lambda1, lambda2, dependency) +
          stats::dgamma(prop, alpha1, alpha2, log = TRUE) + log(prop)
        if (log(stats::runif(1L)) < lp_new - lp_old) { Theta <- Tp; acc[k, l] <- acc[l, k] <- acc[k, l] + 1L }
      }
    }
    if (it %in% keep) {
      s <- s + 1L; beta_draw[s,,] <- beta; gamma_draw[s,,] <- gamma
      theta_draw[s,,] <- Theta; int_draw[s,] <- intercept
      lambda1_draw[s,] <- lambda1; lambda2_draw[s,] <- lambda2
    }
  }
  inclusion_prob <- apply(gamma_draw, 2:3, mean)
  Gamma_out <- t(gamma); pip_out <- t(inclusion_prob)
  dimnames(Gamma_out) <- list(regression_levels, gene_names)
  dimnames(pip_out) <- list(regression_levels, gene_names)
  structure(list(beta_mean = apply(beta_draw, 2:3, mean),
                 Gamma = Gamma_out, pip = pip_out,
                 inclusion_prob = inclusion_prob,
                 theta_mean = apply(theta_draw, 2:3, mean),
                 lambda1_mean = colMeans(lambda1_draw), lambda2_mean = colMeans(lambda2_draw),
                 intercept_mean = colMeans(int_draw),
                 draws = list(beta=beta_draw, gamma=gamma_draw, Theta=theta_draw,
                              intercept=int_draw, lambda1=lambda1_draw, lambda2=lambda2_draw),
                 theta_acceptance = acc / n_iter, center=xm, scale=xs,
                 lambda_acceptance=lambda_acc/n_iter, p1=p1, p2=p2,
                 sigma_lambda2=sigma_lambda2,
                 regression_levels=regression_levels,
                 gamma_update=gamma_update, dependency=dependency, strength=strength,
                 call=match.call()), class="mrf_probit")
}

print.mrf_probit <- function(x, ...) {
  cat("Related Bayesian binary probit fits\n")
  cat("Regressions (K):", ncol(x$inclusion_prob),
      " Dimensionality (G):", nrow(x$inclusion_prob), "\n")
  cat("Mean selected (PIP >= .5):", sum(x$inclusion_prob >= .5), "\n")
  invisible(x)
}
