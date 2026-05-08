\name{ssr_blinded_survival}
\alias{ssr_blinded_survival}
\title{Blinded Event Accumulation Re-estimation for a Survival Endpoint}
\description{
  Performs blinded sample size re-estimation for a survival endpoint by
  monitoring the overall event accumulation rate. Without unblinding, this
  function estimates the total event rate, predicts how much additional
  person-time is needed, and recommends extending follow-up or increasing
  enrolment.
}
\usage{
ssr_blinded_survival(design, events_observed, person_time_observed,
                     n_interim = NULL, time_unit = "months",
                     accrual_remaining = NULL, n_max = NULL,
                     followup_max = NULL)
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_survival"}, created by
    \code{\link{ssr_design_survival}}.}

  \item{events_observed}{Integer (positive). Total number of events observed
    across both groups at the interim data cut-off.}

  \item{person_time_observed}{Numeric (positive). Total person-time accumulated
    across both groups (in the units specified by \code{time_unit}).}

  \item{n_interim}{Integer or \code{NULL}. Number of subjects enrolled at
    interim.}

  \item{time_unit}{Character. \code{"months"} (default) or \code{"years"}.
    Must match the units used for accrual/follow-up in the design.}

  \item{accrual_remaining}{Numeric or \code{NULL}. Remaining enrolment time
    (months).}

  \item{n_max}{Integer or \code{NULL}. Maximum total sample size.}

  \item{followup_max}{Numeric or \code{NULL}. Maximum additional follow-up
    duration (months).}
}
\details{
  The overall event rate is estimated:
  \deqn{\hat{\lambda}_{overall} = D_{observed} / T_{person\_time}}

  Remaining person-time to reach the target:
  \deqn{T_{additional} = (D_{target} - D_{observed}) / \hat{\lambda}}

  For survival endpoints, extending follow-up is often more efficient than
  enrolling more subjects, because new subjects contribute events only after
  a delay.

  This function does \strong{not} estimate the hazard ratio. It only evaluates
  whether events are accumulating fast enough to reach the target by the planned
  analysis time.
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{nuisance_estimates}{\code{lambda_hat}, \code{events_remaining},
      \code{additional_person_time_needed}.}
    \item{recommended_events}{Target events (unchanged).}
    \item{recommended_n}{List with \code{n_total_current},
      \code{additional_patients}, \code{additional_followup_months}.}
    \item{decision}{\code{"extend_followup"}, \code{"increase"}, or
      \code{"no_change"}.}
  }
}
\examples{
design <- ssr_design_survival(
  hr = 0.75, median_control = 24,
  accrual_duration = 18, followup_duration = 12, power = 0.9
)

# Interim: 120 events in 3000 person-months
result <- ssr_blinded_survival(
  design,
  events_observed = 120,
  person_time_observed = 3000,
  n_interim = 300, time_unit = "months"
)
print(result)
}
\seealso{
  \code{\link{ssr_design_survival}},
  \code{\link{ssr_conditional_power}} (endpoint = "survival").
}
\references{
  Mehta C, Gao P, Bhatt DL, et al. Optimizing trial design: sequential,
  adaptive, and enrichment strategies. \emph{Circulation}. 2009;119(4):597-605.
}
