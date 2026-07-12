#' Leave-one-out prediction using Section 3 model averaging
#'
#' Uses posterior Gamma draws from a full-data Main() fit. For every held-out
#' observation and posterior model, probit coefficients are estimated on the
#' remaining observations in that regression. Full-posterior model draws are
#' importance weighted by the inverse held-out predictive likelihood, as in
#' equation (5) of Dai et al. (2023).
#'
#' @param fit fitted object returned by Main().
#' @param Y binary response used to fit the model.
#' @param X n by G predictor matrix used to fit the model.
#' @param regression_id length-n regression identifier.
#' @param eps probability clipping constant for stable importance weights.
#' @param maxit maximum probit MLE iterations.
#' @return an object containing LOO probabilities, latent predictions, metrics,
#'   importance-weight ESS, and diagnostics.
#' @export
Predict <- function(fit, Y, X, regression_id, eps = 1e-10, maxit = 100L) {
  if (!inherits(fit, "mrf_probit")) stop("fit must be returned by Main()")
  X <- as.matrix(X); n <- nrow(X); G <- ncol(X)
  if (length(Y) != n || length(regression_id) != n || any(!Y %in% 0:1))
    stop("Y and regression_id must match X, and Y must contain only 0 and 1")
  if (anyNA(X) || anyNA(Y) || anyNA(regression_id)) stop("Inputs cannot contain missing values")
  if (!is.numeric(eps) || length(eps) != 1L || eps <= 0 || eps >= .5) stop("eps must be in (0, .5)")
  levels <- fit$regression_levels
  group <- match(as.character(regression_id), levels)
  if (anyNA(group)) stop("regression_id contains labels absent from the fitted object")
  gd <- fit$draws$gamma
  if (length(dim(gd)) != 3L || dim(gd)[2L] != G || dim(gd)[3L] != length(levels))
    stop("X dimensions or regression labels do not match fit$draws$gamma")
  S <- dim(gd)[1L]

  ridge_fallback <- function(D, y, start) {
    objective <- function(b) {
      eta <- drop(D %*% b)
      pr <- pmin(1-eps, pmax(eps, stats::pnorm(eta)))
      -sum(y*log(pr)+(1-y)*log1p(-pr)) + 5e-9*sum(b[-1L]^2)
    }
    stats::optim(start, objective, method="BFGS", control=list(maxit=maxit))$par
  }
  fit_model <- function(train, test, active) {
    D <- cbind(`(Intercept)`=1, X[train, active, drop=FALSE])
    Dt <- c(1, X[test, active, drop=TRUE])
    yy <- Y[train]
    if (length(unique(yy)) < 2L) {
      b <- c(stats::qnorm((sum(yy)+.5)/(length(yy)+1)), rep(0,length(active)))
      return(list(eta=sum(Dt*b), fallback=TRUE))
    }
    z <- suppressWarnings(stats::glm.fit(D, yy, family=stats::binomial("probit"),
                                         control=stats::glm.control(maxit=maxit)))
    b <- z$coefficients
    fallback <- !z$converged || any(!is.finite(b))
    if (fallback) {
      start <- b; start[!is.finite(start)] <- 0
      b <- ridge_fallback(D, yy, start)
    }
    list(eta=sum(Dt*b), fallback=fallback)
  }

  probability <- latent <- ess <- numeric(n)
  fallback_count <- integer(n); unique_models <- integer(n)
  for (i in seq_len(n)) {
    k <- group[i]; train <- which(group == k & seq_len(n) != i)
    if (length(train) < 2L) stop("Each regression needs at least three samples for leave-one-out prediction")
    models <- matrix(gd[,,k], nrow=S, ncol=G)
    keys <- apply(models, 1L, paste0, collapse="")
    uk <- unique(keys); unique_models[i] <- length(uk)
    eta_by_key <- numeric(length(uk)); fallback_by_key <- logical(length(uk))
    for (u in seq_along(uk)) {
      active <- which(models[match(uk[u],keys),] == 1L)
      fm <- fit_model(train, i, active)
      eta_by_key[u] <- fm$eta; fallback_by_key[u] <- fm$fallback
    }
    map <- match(keys, uk); eta_m <- eta_by_key[map]
    pr_m <- pmin(1-eps, pmax(eps, stats::pnorm(eta_m)))
    log_pred_obs <- if (Y[i] == 1L) log(pr_m) else log1p(-pr_m)
    logw <- -log_pred_obs; logw <- logw - max(logw)
    w <- exp(logw); w <- w/sum(w)
    latent[i] <- sum(w*eta_m)
    probability[i] <- stats::pnorm(latent[i])
    ess[i] <- 1/sum(w^2)
    fallback_count[i] <- sum(fallback_by_key)
  }
  auc <- function(y, pr) {
    n1 <- sum(y==1); n0 <- sum(y==0)
    if (!n1 || !n0) return(NA_real_)
    (sum(rank(pr, ties.method="average")[y==1])-n1*(n1+1)/2)/(n1*n0)
  }
  metrics_for <- function(ii) c(
    AUC=auc(Y[ii],probability[ii]),
    Brier=mean((Y[ii]-probability[ii])^2),
    LogLoss=-mean(Y[ii]*log(pmax(eps,probability[ii]))+
                  (1-Y[ii])*log(pmax(eps,1-probability[ii]))),
    Accuracy=mean((probability[ii]>=.5)==Y[ii])
  )
  per_regression <- do.call(rbind,lapply(seq_along(levels),function(k) metrics_for(which(group==k))))
  rownames(per_regression) <- levels
  structure(list(probability=probability, latent=latent, observed=as.integer(Y),
                 regression_id=regression_id, metrics=metrics_for(seq_len(n)),
                 per_regression=per_regression, importance_ess=ess,
                 unique_models=unique_models, mle_fallbacks=fallback_count,
                 method="Dai et al. (2023), Section 3, equation (5)"),
            class="mrf_probit_loo")
}

print.mrf_probit_loo <- function(x, ...) {
  cat("Leave-one-out model-averaged probit prediction\n")
  print(round(x$metrics,4))
  cat("Median importance ESS:",round(stats::median(x$importance_ess),1),"\n")
  invisible(x)
}
