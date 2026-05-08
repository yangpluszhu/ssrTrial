\name{ssr_blinded_count}
\alias{ssr_blinded_count}
\title{Blinded Rate and Dispersion Re-estimation for a Count Endpoint}
\description{
  Performs blinded sample size re-estimation for a count endpoint (Poisson or
  negative binomial) by updating the overall event rate, exposure time, and
  overdispersion parameter from interim data, without unblinding the treatment
  allocation.
}
\usage{
ssr_blinded_count(design, total_events_interim, total_exposure_interim,
                  dispersion_interim = NULL, n_interim = NULL,
                  n_max = NULL)
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_count"}, created by
    \code{\link{ssr_design_count}}.}

  \item{total_events_interim}{Numeric (positive). Total number of events
    observed across both groups at the interim data cut-off.}

  \item{total_exposure_interim}{Numeric (positive). Total person-years of
    exposure accumulated across both groups at interim.}

  \item{dispersion_interim}{Numeric (positive) or \code{NULL}. Interim estimate
    of the overdispersion parameter \eqn{\theta}. Only used for the negative
    binomial model. If \code{NULL}, the design value is retained.}

  \item{n_interim}{Integer or \code{NULL}. Total number of subjects enrolled
    at interim (both groups combined).}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed sample size per group.
    If \code{NULL}, the value from \code{design} is used.}
}
\details{
  The blinded overall event rate is estimated:
  \deqn{\hat{\lambda}_{overall} = D_{total} / T_{exposure}}

  Assuming the original rate ratio \eqn{RR_0} holds, the per-group rates
  are recovered:
  \deqn{\hat{\lambda}_C = 2 \hat{\lambda}_{overall} / (1 + RR_0)}
  \deqn{\hat{\lambda}_T = RR_0 \times \hat{\lambda}_C}

  For the negative binomial model, the required exposure is further inflated
  by the overdispersion factor:
  \deqn{T_{NB} = T_{Poisson} \times (1 + \hat{\lambda} / \hat{\theta})}

  \strong{Caveat:} If the interim event count is low (< 30), the event rate
  estimate may be unstable. A warning is generated in this case.
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{nuisance_estimates}{\code{lambda_overall_hat},
      \code{lambda_control_updated}, \code{lambda_treatment_updated},
      \code{dispersion_hat}.}
    \item{recommended_exposure}{Required person-years per group.}
    \item{recommended_n}{Recommended sample size per group.}
    \item{decision}{\code{"increase"} or \code{"no_change"}.}
  }
}
\examples{
design <- ssr_design_count(
  lambda_control = 1.2, lambda_treatment = 0.8, power = 0.9
)

# Interim: 200 events in 180 person-years
result <- ssr_blinded_count(design,
  total_events_interim = 200,
  total_exposure_interim = 180
)
print(result)

# Negative binomial: also update dispersion
result_nb <- ssr_blinded_count(design,
  total_events_interim = 200,
  total_exposure_interim = 180,
  dispersion_interim = 1.5
)
}
\seealso{
  \code{\link{ssr_design_count}}, \code{\link{ssr_conditional_power}}
  (endpoint = "count").
}
\references{
  Friede T, Kieser M. Blinded sample size recalculation in clinical trials by
  using count data. \emph{Biom J}. 2006;48(2):229-246.
}
