\name{ssr_design_ordinal}
\alias{ssr_design_ordinal}
\title{Design a Clinical Trial with an Ordinal Endpoint}
\description{
  Creates a trial design object for an ordinal endpoint (e.g., mRS score, WHO
  clinical improvement scale, Likert pain rating). Sample size is determined by
  simulation, as closed-form formulas are generally not available for ordinal
  outcomes.
}
\usage{
ssr_design_ordinal(prob_control, prob_treatment = NULL,
                    common_odds_ratio = NULL, test = "wilcoxon",
                    alpha = 0.025, power = 0.9, two.sided = TRUE,
                    allocation = c(1, 1), n_max = NULL,
                    nsim = 10000, seed = NULL)
}
\arguments{
  \item{prob_control}{Numeric vector summing to 1. The expected proportion of
    subjects in each category for the control group. E.g.,
    \code{c(0.08, 0.18, 0.30, 0.27, 0.17)} for a 5-level scale.}

  \item{prob_treatment}{Numeric vector summing to 1, or \code{NULL}. Expected
    category proportions for the treatment group. If \code{NULL}, derived from
    \code{prob_control} and \code{common_odds_ratio}.}

  \item{common_odds_ratio}{Numeric or \code{NULL}. The proportional odds common
    odds ratio. If provided, generates \code{prob_treatment} from
    \code{prob_control}.}

  \item{test}{Character. \code{"wilcoxon"} (Wilcoxon rank-sum test, default) or
    \code{"proportional_odds"} (proportional odds logistic regression).}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{power}{Numeric in (0, 1). Desired power. Default \code{0.9}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}

  \item{allocation}{Integer vector. Default \code{c(1, 1)}.}

  \item{n_max}{Integer or \code{NULL}. Upper bound for the sample size search.}

  \item{nsim}{Integer. Number of simulations per candidate sample size.
    Default \code{10000}. Increase for more precision.}

  \item{seed}{Integer or \code{NULL}. Random seed for reproducibility.}
}
\details{
  The probability of superiority is defined as:

  \deqn{PS = P(Y_T < Y_C) + 0.5 \times P(Y_T = Y_C)}

  Values of \eqn{PS > 0.5} indicate the treatment tends to produce lower
  (better) scores.

  The simulation procedure:
  \enumerate{
    \item Iterates over candidate sample sizes from 50 to 1000 (step 25).
    \item For each candidate \eqn{n}, generates \code{nsim} replicate datasets.
    \item Applies the chosen test (Wilcoxon or proportional odds) to each.
    \item Stops when the empirical power reaches the target.
  }
}
\value{
  An object of class \code{c("ssr_design_ordinal", "ssr_design")}, containing:
  \describe{
    \item{endpoint}{\code{"ordinal"}}
    \item{prob_control, prob_treatment}{Category distributions}
    \item{n_categories}{Number of ordinal levels}
    \item{common_odds_ratio}{OR (if provided)}
    \item{probability_superiority}{\eqn{PS} value}
    \item{n_per_group}{Required sample size per group}
    \item{nsim}{Simulation count}
  }
}
\examples{
# ---- mRS score (5 levels, lower is better) ----
prob_c <- c(0.08, 0.18, 0.30, 0.27, 0.17)
prob_t <- c(0.13, 0.24, 0.30, 0.22, 0.11)

design <- ssr_design_ordinal(
  prob_control = prob_c,
  prob_treatment = prob_t,
  power = 0.9, nsim = 3000
)
design

# ---- Specify by common odds ratio ----
design_or <- ssr_design_ordinal(
  prob_control = c(0.10, 0.20, 0.35, 0.25, 0.10),
  common_odds_ratio = 1.5,
  power = 0.8, nsim = 3000
)
}
\seealso{
  \code{\link{ssr_blinded_ordinal}} for blinded distribution re-estimation.
}
\references{
  Whitehead J. Sample size calculations for ordered categorical data.
  \emph{Stat Med}. 1993;12(24):2257-2271.

  Julious JA, Campbell MJ. Sample size calculations for ordered categorical
  data. Letter to the Editor. \emph{Stat Med}. 1996;15(7):805-806.
}
