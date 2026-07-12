\name{Predict}
\alias{Predict}
\title{Leave-One-Out Model-Averaged Prediction}
\usage{
Predict(fit, Y, X, regression_id, eps = 1e-10, maxit = 100L)
}
\arguments{
\item{fit}{An object returned by \code{Main()}.}
\item{Y}{Binary response vector used for fitting.}
\item{X}{Predictor matrix used for fitting.}
\item{regression_id}{Regression identifier used for fitting.}
\item{eps}{Probability clipping constant.}
\item{maxit}{Maximum number of probit MLE iterations.}
}
\value{An object of class \code{mrf_probit_loo} containing LOO probabilities,
latent predictions, performance metrics, and importance-weight diagnostics.}
\description{Implements the importance-weighted model-averaged leave-one-out
prediction method in Section 3, equation (5), of Dai et al. (2023).}
\examples{
set.seed(2)
X <- matrix(rnorm(80), 20, 4)
Y <- rbinom(20, 1, 0.5)
group <- rep(c("A", "B"), each = 10)
fit <- Main(Y, X, group, n_iter = 20, burn = 10, thin = 2)
cv <- Predict(fit, Y, X, group)
cv$metrics
}
