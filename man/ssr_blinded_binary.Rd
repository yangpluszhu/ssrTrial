\name{ssr_blinded_binary}
\alias{ssr_blinded_binary}
\title{Blinded Overall Rate Re-estimation for a Binary Endpoint}
\description{
  Performs blinded sample size re-estimation for a binary endpoint by updating
  the overall (pooled) event rate from interim data. The original risk difference
  is preserved; only the binomial variance component is updated.
}
\usage{
ssr_blinded_binary(design, p_overall_interim, n_interim = NULL,
                   effect_scale = "risk_difference", n_max = NULL)
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_binary"}, created by
    \code{\link{ssr_design_binary}}.}

  \item{p_overall_interim}{Numeric in (0, 1). The blinded estimate of the
    overall event rate, pooled across treatment and control groups.}

  \item{n_interim}{Integer or \code{NULL}. Total interim sample size.}

  \item{effect_scale}{Character. \code{"risk_difference"} (default),
    \code{"risk_ratio"}, or \code{"odds_ratio"}.}

  \item{n_max}{Integer or \code{NULL}. Maximum sample size per group.}
}
\details{
  Under 1:1 randomization the overall rate equals:
  \deqn{\hat{p}_{overall} = (\hat{p}_T + \hat{p}_C) / 2}

  Assuming the original risk difference \eqn{\Delta_0} holds, the per-group
  rates are recovered:
  \deqn{\hat{p}_T = \hat{p}_{overall} + \Delta_0 / 2}
  \deqn{\hat{p}_C = \hat{p}_{overall} - \Delta_0 / 2}

  These are then fed into the standard two-proportion sample size formula.

  \strong{Limitations:} This method cannot distinguish whether the observed
  change in the overall rate is due to the control rate, the treatment rate,
  or both changing. It assumes the design risk difference remains valid.
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{nuisance_estimates}{Contains \code{p_overall_hat},
      \code{p_treatment_updated}, \code{p_control_updated}.}
    \item{recommended_n}{Recommended sample size per group.}
    \item{decision}{\code{"increase"}, \code{"no_change"}, etc.}
  }
}
\examples{
design <- ssr_design_binary(p_control = 0.70, p_treatment = 0.82, power = 0.9)

# Interim: overall response rate = 0.73 (lower than expected 0.76)
result <- ssr_blinded_binary(design, p_overall_interim = 0.73, n_interim = 300)
print(result)
}
\seealso{
  \code{\link{ssr_design_binary}}, \code{\link{ssr_conditional_power}}.
}
\references{
  Friede T, Kieser M. Sample size recalculation for binary data in internal
  pilot study designs. \emph{Pharm Stat}. 2004;3(4):269-279.
}
