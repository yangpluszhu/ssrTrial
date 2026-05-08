\name{ssr_design_survival}
\alias{ssr_design_survival}
\title{Design a Clinical Trial with a Survival / Time-to-Event Endpoint}
\description{
  Creates a trial design object for a survival endpoint (e.g., overall survival,
  progression-free survival, disease-free survival). The core design parameter
  is the required number of events; total sample size depends on accrual and
  follow-up assumptions.
}
\usage{
ssr_design_survival(hr, median_control = NULL, median_treatment = NULL,
                    alpha = 0.025, power = 0.9, two.sided = TRUE,
                    allocation = c(1, 1), hypothesis = "superiority",
                    margin = NULL, accrual_duration = NULL,
                    followup_duration = NULL, dropout_rate = 0,
                    events_max = NULL, n_max = NULL,
                    test = "logrank")
}
\arguments{
  \item{hr}{Numeric (positive). Hazard ratio (treatment / control). For
    superiority, typically \code{hr < 1}.}

  \item{median_control}{Numeric or \code{NULL}. Median survival time (months)
    in the control group. Used to estimate the event rate and sample size.}

  \item{median_treatment}{Numeric or \code{NULL}. Median survival in the
    treatment group. If \code{NULL}, derived from \code{hr * median_control}.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{power}{Numeric in (0, 1). Desired power. Default \code{0.9}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}

  \item{allocation}{Integer vector of length 2. Default \code{c(1, 1)}.}

  \item{hypothesis}{Character. Default \code{"superiority"}.}

  \item{margin}{Numeric or \code{NULL}. Non-inferiority margin on the HR scale
    (e.g., \code{margin = 1.3} means NI if upper CI < 1.3).}

  \item{accrual_duration}{Numeric or \code{NULL}. Duration of enrolment (months).
    Required for sample size estimation.}

  \item{followup_duration}{Numeric or \code{NULL}. Additional follow-up after
    accrual ends (months). Required for sample size estimation.}

  \item{dropout_rate}{Numeric. Monthly censoring/dropout rate. Default \code{0}.}

  \item{events_max}{Integer or \code{NULL}. Maximum allowed number of events.}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed total sample size.}

  \item{test}{Character. Test method: \code{"logrank"} (default), \code{"cox"},
    or \code{"weighted_logrank"}.}
}
\details{
  The required total number of events under equal allocation:

  \deqn{D = \frac{(z_{1-\alpha/2} + z_{1-\beta})^2}{(\log HR)^2 \cdot r_1 \cdot r_2}}

  When \code{accrual_duration} and \code{followup_duration} are provided along
  with \code{median_control}, the function estimates the total sample size needed
  to observe the required number of events, assuming uniform accrual and
  exponential survival.

  For non-inferiority, the effective log-hazard ratio used is:
  \deqn{\log(M) - \log(HR)}
  where \eqn{M} is the NI margin.

  Key distinction: for survival endpoints, the \strong{number of events}
  (not the sample size) drives the statistical information. Increasing follow-up
  time may be more efficient than increasing enrolment.
}
\value{
  An object of class \code{c("ssr_design_survival", "ssr_design")}, containing:
  \describe{
    \item{endpoint}{\code{"survival"}}
    \item{hr}{Hazard ratio}
    \item{median_control, median_treatment}{Median survival times}
    \item{lambda_control, lambda_treatment}{Event rates (per month)}
    \item{events_target}{Required total events}
    \item{n_required}{Estimated total sample size (if accrual/followup given)}
    \item{accrual_duration, followup_duration}{Timing assumptions}
    \item{test}{Analysis method}
  }
}
\examples{
# ---- OS trial: HR = 0.75, median control = 24 months ----
design <- ssr_design_survival(
  hr = 0.75,
  median_control = 24,
  accrual_duration = 18,
  followup_duration = 12,
  power = 0.9
)
design
# Required events: 600, sample size ~ 1476

# ---- PFS trial with known medians ----
design2 <- ssr_design_survival(
  hr = 0.70,
  median_control = 8,
  median_treatment = 11.4,
  accrual_duration = 24,
  followup_duration = 6,
  power = 0.8
)

# ---- Non-inferiority: margin HR = 1.3 ----
design_ni <- ssr_design_survival(
  hr = 1.0,
  median_control = 24,
  hypothesis = "noninferiority", margin = 1.3,
  accrual_duration = 18, followup_duration = 12,
  two.sided = FALSE, power = 0.8
)
}
\seealso{
  \code{\link{ssr_blinded_survival}},
  \code{\link{ssr_conditional_power}} (endpoint = "survival").
}
\references{
  Schoenfeld DA. Sample-size formula for the proportional-hazards regression
  model. \emph{Biometrics}. 1983;39(2):499-503.

  Freedman LS. Tables of the number of patients required in clinical trials
  using the log-rank test. \emph{Stat Med}. 1982;1(2):121-129.
}
