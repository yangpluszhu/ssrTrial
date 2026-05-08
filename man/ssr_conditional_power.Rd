\name{ssr_conditional_power}
\alias{ssr_conditional_power}
\title{Conditional Power Calculation for Interim Analysis}
\description{
  Calculates the conditional power (CP) given interim data for continuous,
  binary, survival, and count endpoints. Both analytical (normal approximation)
  and simulation methods are available.
}
\usage{
ssr_conditional_power(endpoint, z_interim = NULL, information_frac,
                      n_final = NULL, n_interim = NULL,
                      delta_future = "design", sigma = NULL,
                      hr_interim = NULL, hr_future = "design",
                      d_final = NULL, d_interim = NULL,
                      lambda_future_t = NULL, lambda_future_c = NULL,
                      exposure_final = NULL, exposure_interim = NULL,
                      alpha = 0.025, two.sided = TRUE,
                      method = "analytical", nsim = 50000,
                      seed = NULL)
}
\arguments{
  \item{endpoint}{Character. Endpoint type: \code{"continuous"},
    \code{"binary"}, \code{"survival"}, or \code{"count"}.}

  \item{z_interim}{Numeric or \code{NULL}. The interim Z-statistic. Required for
    continuous and binary endpoints. Can be derived from \code{hr_interim} for
    survival endpoints.}

  \item{information_frac}{Numeric in (0, 1). The fraction of total information
    observed at interim. For continuous/binary: \eqn{n_{interim} / n_{final}}.
    For survival: \eqn{d_{interim} / d_{final}}. For count:
    \eqn{T_{exposure,interim} / T_{exposure,final}}.}

  \item{n_final}{Integer or \code{NULL}. Planned final sample size per group
    (continuous and binary endpoints).}

  \item{n_interim}{Integer or \code{NULL}. Interim sample size per group.}

  \item{delta_future}{Numeric, \code{"design"}, or \code{"observed"}. The
    treatment effect assumed for the future data. A numeric value specifies the
    effect directly; \code{"design"} uses the original design assumption;
    \code{"observed"} uses the interim estimate.}

  \item{sigma}{Numeric or \code{NULL}. Standard deviation (continuous endpoint).}

  \item{hr_interim}{Numeric or \code{NULL}. Interim hazard ratio. If provided
    and \code{z_interim} is \code{NULL}, \code{z_interim} is derived as
    \eqn{-\log(HR) / SE}.}

  \item{hr_future}{Numeric, \code{"design"}, or \code{"observed"}. Future
    hazard ratio assumption (survival endpoint).}

  \item{d_final}{Integer or \code{NULL}. Planned total number of events
    (survival endpoint).}

  \item{d_interim}{Integer or \code{NULL}. Events observed at interim.}

  \item{lambda_future_t}{Numeric or \code{NULL}. Future event rate for the
    treatment group (count endpoint).}

  \item{lambda_future_c}{Numeric or \code{NULL}. Future event rate for the
    control group (count endpoint).}

  \item{exposure_final}{Numeric or \code{NULL}. Planned total exposure
    person-years (count endpoint).}

  \item{exposure_interim}{Numeric or \code{NULL}. Interim exposure person-years.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}

  \item{method}{Character. \code{"analytical"} (default) or \code{"simulation"}.}

  \item{nsim}{Integer. Number of simulations when \code{method = "simulation"}.
    Default \code{50000}.}

  \item{seed}{Integer or \code{NULL}. Random seed for reproducibility.}
}
\details{
  Conditional power is defined as:
  \deqn{CP = P(Z_{final} > z_{1-\alpha/2} \mid Z_{interim}, \theta_{future})}

  Under the analytical approach, the final Z-statistic is decomposed:
  \deqn{Z_{final} \approx \sqrt{t} \cdot Z_1 + \sqrt{1-t} \cdot Z_2}

  where \eqn{t} is the information fraction, \eqn{Z_1} is the observed interim
  statistic, and \eqn{Z_2} is the future increment whose expectation depends on
  \code{delta_future} or \code{hr_future}.

  \strong{Key assumptions:}
  \itemize{
    \item Independent increments (B-group). This holds asymptotically for
      maximum likelihood estimates.
    \item The future effect is fixed at the specified value.
  }

  If CP < 10\%, a warning recommending futility assessment is generated.
}
\value{
  An \code{"ssr_result"} object. The key output is in \code{conditional_power}:
  \describe{
    \item{cp}{The conditional power value.}
    \item{z_interim}{The interim Z-statistic.}
    \item{information_fraction}{The information fraction used.}
    \item{hr_interim}{Hazard ratio (survival endpoint, if applicable).}
    \item{hr_future}{Future HR assumption (survival endpoint).}
  }
}
\examples{
# Continuous endpoint: interim Z = 1.8, 50\% information
result <- ssr_conditional_power(
  endpoint = "continuous",
  z_interim = 1.8, information_frac = 0.5,
  n_final = 200, n_interim = 100,
  delta_future = 5, sigma = 12,
  alpha = 0.025, two.sided = TRUE
)
print(result)

# Survival endpoint: interim HR = 0.80
result2 <- ssr_conditional_power(
  endpoint = "survival",
  z_interim = NULL,
  information_frac = 150 / 400,
  hr_interim = 0.80, hr_future = 0.75,
  d_final = 400, d_interim = 150,
  alpha = 0.025
)
print(result2)
}
\seealso{
  \code{\link{ssr_promising_zone}} for zone-based decision making,
  \code{\link{ssr_combination_test}} for Type I error control.
}
\references{
  Lan KKG, Simon R, Halperin M. Stochastically curtailed tests in long-term
  clinical trials. \emph{Commun Stat - Sequential Anal}. 1982;1(3):207-219.

  Proschan MA, Hunsberger SA. Designed extension of studies based on conditional
  power. \emph{Biometrics}. 1995;51(4):1315-1324.
}
