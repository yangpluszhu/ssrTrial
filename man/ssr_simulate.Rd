\name{ssr_simulate}
\alias{ssr_simulate}
\title{Operating Characteristics Simulation Engine for SSR Designs}
\description{
  Runs large-scale simulations to evaluate the operating characteristics of
  sample size re-estimation designs, including Type I error rate, power, expected
  sample size, and probabilities of sample size increase. This validation step
  is typically required by regulators for unblinded SSR submissions.
}
\usage{
ssr_simulate(endpoint = "continuous", design = NULL, scenario,
             ssr_rule = NULL, method = "standard",
             weights = c(sqrt(0.5), sqrt(0.5)),
             nsim = 10000, seed = 12345,
             alpha = 0.025, two.sided = TRUE)
}
\arguments{
  \item{endpoint}{Character. Endpoint type: \code{"continuous"},
    \code{"binary"}, \code{"survival"}, or \code{"count"}.}

  \item{design}{List or \code{NULL}. Design parameters such as
    \code{n_per_group} and \code{n_max}. If \code{NULL}, defaults are used.}

  \item{scenario}{Named list of lists. Each element defines a simulation
    scenario (e.g., null hypothesis, alternative hypothesis, high variance).
    The names are used as scenario labels.}

  \item{ssr_rule}{Function or \code{NULL}. A user-supplied function that takes
    arguments \code{(z_interim, info_frac, n_plan, n_max)} and returns the
    adjusted final sample size. If \code{NULL}, no SSR is performed.}

  \item{method}{Character. Final analysis method: \code{"standard"} (standard
    Z-test, default) or \code{"combination"} (inverse normal combination test).}

  \item{weights}{Numeric vector of length 2. Combination test weights when
    \code{method = "combination"}. Default \code{c(sqrt(0.5), sqrt(0.5))}.}

  \item{nsim}{Integer. Number of simulation replicates per scenario.
    Default \code{10000}.}

  \item{seed}{Integer. Random seed for reproducibility. Default \code{12345}.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}
}
\details{
  For each scenario, the simulation engine:
  \enumerate{
    \item Generates interim data under the scenario's true parameters.
    \item Computes the interim Z-statistic.
    \item Applies the SSR rule (if provided) to determine the final sample size.
    \item Generates second-stage data under the same parameters.
    \item Applies the final test (standard or combination) and records whether
      \eqn{H_0} is rejected.
  }

  The output summary includes:
  \describe{
    \item{reject_rate}{Empirical rejection rate (= power under \eqn{H_1},
      = Type I error under \eqn{H_0}).}
    \item{expected_n}{Expected final sample size per group.}
    \item{sd_n}{Standard deviation of the final sample size.}
    \item{prob_increase}{Proportion of simulations where the sample size was
      increased.}
  }

  \strong{Scenario specification by endpoint:}
  \itemize{
    \item \code{continuous}: \code{delta}, \code{sigma}.
    \item \code{binary}: \code{p_treatment}, \code{p_control}.
    \item \code{survival}: \code{hr}.
  }
}
\value{
  An invisible list with:
  \describe{
    \item{summary}{Data frame with one row per scenario and columns:
      \code{scenario}, \code{reject_rate}, \code{expected_n},
      \code{sd_n}, \code{prob_increase}, \code{nsim}.}
    \item{details}{Named list of per-scenario detailed results.}
    \item{settings}{List of simulation settings used.}
  }

  A summary table is also printed to the console.
}
\examples{
# Define scenarios
scenarios <- list(
  null = list(delta = 0, sigma = 12),
  alternative = list(delta = 5, sigma = 12),
  high_sigma = list(delta = 5, sigma = 15)
)

# Simple SSR rule: increase if interim Z is in (0.5, 1.5)
ssr_rule <- function(z_int, info_frac, n_plan, n_max) {
  if (z_int > 0.5 && z_int < 1.5) return(n_max)
  return(n_plan)
}

\dontrun{
sim_result <- ssr_simulate(
  endpoint = "continuous",
  design = list(n_per_group = 200, n_max = 350),
  scenario = scenarios,
  ssr_rule = ssr_rule,
  method = "combination",
  nsim = 5000
)
}
}
\seealso{
  \code{\link{ssr_combination_test}} for the combination test method,
  \code{\link{ssr_promising_zone}} for a structured adaptation framework.
}
\references{
  Chen YHJ, DeMets DL, Lan KKG. Increasing the sample size when the unblinded
  interim result is promising. \emph{Stat Med}. 2004;23(7):1023-1038.

  FDA. \emph{Guidance for Industry: Adaptive Design Clinical Trials for Drugs
  and Biologics}. 2019.
}
