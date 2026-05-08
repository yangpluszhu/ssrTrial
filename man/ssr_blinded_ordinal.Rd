\name{ssr_blinded_ordinal}
\alias{ssr_blinded_ordinal}
\title{Blinded Category Distribution Re-estimation for an Ordinal Endpoint}
\description{
  Performs blinded sample size re-estimation for an ordinal endpoint by updating
  the overall category distribution from interim data. The original shift pattern
  between treatment and control groups is preserved; only the pooled distribution
  changes. Sample size is re-estimated via simulation.
}
\usage{
ssr_blinded_ordinal(design, overall_probs_interim, n_interim = NULL,
                    n_max = NULL, nsim = 5000, seed = NULL)
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_ordinal"}, created by
    \code{\link{ssr_design_ordinal}}.}

  \item{overall_probs_interim}{Numeric vector summing to 1. The blinded estimate
    of the overall category proportions, pooled across both groups. Must have
    the same length as the design's category count.}

  \item{n_interim}{Integer or \code{NULL}. Total interim sample size (both
    groups combined).}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed sample size per group.
    If \code{NULL}, the value from \code{design} is used.}

  \item{nsim}{Integer. Number of simulations per candidate sample size.
    Default \code{5000}.}

  \item{seed}{Integer or \code{NULL}. Random seed for reproducibility.}
}
\details{
  The blinded overall distribution is updated:
  \deqn{\hat{p}_1, \hat{p}_2, \ldots, \hat{p}_K}

  The per-group distributions are recovered by applying the shift pattern
  from the original design:
  \deqn{\hat{p}_{C,k} = \hat{p}_k + (p^{design}_{C,k} - \bar{p}^{design}_k)}
  \deqn{\hat{p}_{T,k} = \hat{p}_k + (p^{design}_{T,k} - \bar{p}^{design}_k)}

  where \eqn{\bar{p}^{design}_k} is the average of the design control and
  treatment proportions at category \eqn{k}.

  Sample size re-estimation proceeds by simulation: candidate sizes from 50 to
  1000 (step 25) are evaluated, and the smallest size achieving the target power
  under the Wilcoxon rank-sum test is selected.

  \strong{Limitations:} This method assumes the treatment shift pattern
  (e.g., proportional odds ratio) remains unchanged. It cannot detect changes
  in the treatment effect itself.
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{nuisance_estimates}{\code{prob_control_updated},
      \code{prob_treatment_updated}, \code{probability_superiority}.}
    \item{recommended_n}{Recommended sample size per group.}
    \item{decision}{\code{"increase"} or \code{"no_change"}.}
  }
}
\examples{
prob_c <- c(0.08, 0.18, 0.30, 0.27, 0.17)
prob_t <- c(0.13, 0.24, 0.30, 0.22, 0.11)

design <- ssr_design_ordinal(
  prob_control = prob_c, prob_treatment = prob_t,
  power = 0.9, nsim = 3000
)

# Interim: overall category distribution has shifted
probs_overall <- c(0.10, 0.21, 0.30, 0.25, 0.14)
result <- ssr_blinded_ordinal(design,
  overall_probs_interim = probs_overall,
  nsim = 2000
)
print(result)
}
\seealso{
  \code{\link{ssr_design_ordinal}} for creating the design object.
}
\references{
  Whitehead J. Sample size calculations for ordered categorical data.
  \emph{Stat Med}. 1993;12(24):2257-2271.
}
