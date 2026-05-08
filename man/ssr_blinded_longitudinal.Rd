\name{ssr_blinded_longitudinal}
\alias{ssr_blinded_longitudinal}
\title{Blinded Residual Variance Re-estimation for a Longitudinal Endpoint}
\description{
  Performs blinded sample size re-estimation for a longitudinal / repeated-measures
  endpoint by updating the residual variance, visit-to-visit correlation, baseline
  R-squared, and dropout rate from interim data, without unblinding treatment
  allocation.
}
\usage{
ssr_blinded_longitudinal(design, sigma_resid_interim,
                         correlation_interim = NULL,
                         baseline_r2_interim = NULL,
                         dropout_rate_interim = NULL,
                         n_interim = NULL, n_max = NULL)
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_longitudinal"}, created by
    \code{\link{ssr_design_longitudinal}}.}

  \item{sigma_resid_interim}{Numeric (positive). The blinded estimate of the
    residual standard deviation from the interim data.}

  \item{correlation_interim}{Numeric in [0, 1) or \code{NULL}. Interim estimate
    of the visit-to-visit correlation. If \code{NULL}, the design value is
    retained. Only relevant for MMRM.}

  \item{baseline_r2_interim}{Numeric in [0, 1) or \code{NULL}. Interim estimate
    of the baseline R-squared. If \code{NULL}, the design value is retained.}

  \item{dropout_rate_interim}{Numeric in [0, 1) or \code{NULL}. Observed dropout
    rate at interim. If \code{NULL}, the design value is retained.}

  \item{n_interim}{Integer or \code{NULL}. Total interim sample size.}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed sample size per group.
    If \code{NULL}, the value from \code{design} is used.}
}
\details{
  For ANCOVA models, the core formula is identical to the continuous endpoint
  case, applied to the residual variance:
  \deqn{N_{new} = N_{old} \times \frac{\hat{\sigma}^2_{resid,interim}}
    {\sigma^2_{resid,design}}}

  If the interim dropout rate exceeds the design assumption, an additional
  inflation is applied:
  \deqn{N_{new} \leftarrow N_{new} \times \frac{1 - dropout_{design}}
    {1 - dropout_{interim}}}

  For MMRM models, changes in the visit-to-visit correlation also affect the
  efficiency factor and thus the required sample size.

  \strong{Warnings:}
  \itemize{
    \item If the dropout rate exceeds 25\%, a warning recommends evaluating the
      missing data mechanism and data quality.
    \item If the residual SD is more than 1.5 times the raw design SD, a warning
      suggests checking model fit.
  }
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{nuisance_estimates}{\code{sigma_resid_hat}, \code{variance_ratio},
      \code{baseline_r2_hat}, \code{dropout_rate_hat}.}
    \item{recommended_n}{Recommended sample size per group.}
    \item{decision}{\code{"increase"} or \code{"no_change"}.}
  }
}
\examples{
design <- ssr_design_longitudinal(
  delta = 3, sigma = 6.5, model = "ancova",
  baseline_r2 = 0.3, power = 0.9
)

# Interim: residual SD = 7.5, dropout rate = 18\%
result <- ssr_blinded_longitudinal(design,
  sigma_resid_interim = 7.5,
  dropout_rate_interim = 0.18
)
print(result)

# MMRM: also update correlation
result_mmrm <- ssr_blinded_longitudinal(design,
  sigma_resid_interim = 7.5,
  correlation_interim = 0.55
)
}
\seealso{
  \code{\link{ssr_design_longitudinal}} for creating the design object.
}
\references{
  Mallinckrodt CH, Lane PW, Schnell D, et al. Recommendations for the primary
  analysis of continuous endpoints in longitudinal clinical trials.
  \emph{Drug Inf J}. 2008;42(4):303-319.
}
