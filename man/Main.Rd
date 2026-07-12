\name{Main}
\alias{Main}
\title{Main Model Fitting Function}
\usage{
Main(Y, X, regression_id, n_iter = 4000L, burn = 2000L,
  thin = 2L, alpha = -2, p1 = 0.75, p2 = 0.1,
  sigma_lambda2 = 1, dependency = TRUE, strength = TRUE,
  tau = 10, intercept_scale = 1e4,
  gamma_update = c("stochastic", "coordinate"), alpha1 = 2,
  alpha2 = 2, theta_init = 0.2, theta_proposal = 0.12,
  standardize = TRUE, seed = 1L)
}
\arguments{
\item{Y}{Binary response vector containing zero and one.}
\item{X}{Numeric sample-by-predictor matrix.}
\item{regression_id}{Vector identifying each sample's regression.}
\item{n_iter}{Total number of MCMC iterations.}
\item{burn}{Number of burn-in iterations.}
\item{thin}{Post-burn thinning interval.}
\item{alpha}{Scalar or length-K baseline selection log-odds.}
\item{p1, p2}{Scalar or length-K transition prior probabilities.}
\item{sigma_lambda2}{Fixed prior variance of transition logits.}
\item{dependency}{Whether to include adjacent-predictor dependence.}
\item{strength}{Whether to connect regressions through Theta.}
\item{tau}{Active-coefficient prior variance.}
\item{intercept_scale}{Intercept prior variance.}
\item{gamma_update}{Either \code{"stochastic"} or \code{"coordinate"}.}
\item{alpha1, alpha2}{Gamma shape and rate for Theta edges.}
\item{theta_init}{Initial positive off-diagonal Theta value.}
\item{theta_proposal}{Log-scale Theta proposal standard deviation.}
\item{standardize}{Whether to standardize predictors by regression.}
\item{seed}{Random-number seed.}
}
\value{An object of class \code{mrf_probit} containing posterior summaries,
selection matrices, and retained MCMC draws.}
\description{This is the main model fitting function for Bayesian framework
with ISP and MRF priors.}
\examples{
set.seed(1)
X <- matrix(rnorm(80), 20, 4)
Y <- rbinom(20, 1, 0.5)
group <- rep(c("A", "B"), each = 10)
fit <- Main(Y, X, group, n_iter = 20, burn = 10, thin = 2)
fit$pip
}
