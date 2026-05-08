\name{ssr_design_continuous}
\alias{ssr_design_continuous}
\title{Design a Clinical Trial with a Continuous Endpoint}
\description{
  Creates a trial design object for a continuous endpoint (e.g., blood pressure
  change, HbA1c change, FEV1, pain score). Supports superiority, non-inferiority,
  and equivalence hypotheses with flexible allocation ratios and dropout adjustment.
}
\usage{
ssr_design_continuous(delta, sigma, alpha = 0.025, power = 0.9,
                      two.sided = TRUE, allocation = c(1, 1),
                      hypothesis = "superiority", margin = NULL,
                      dropout_rate = 0, n_max = NULL)
}
\arguments{
  \item{delta}{Numeric (positive). The expected treatment difference (mean difference
    between groups). For superiority this is the clinically meaningful difference;
    for non-inferiority set \code{delta = 0} and provide \code{margin}.}

  \item{sigma}{Numeric (positive). The standard deviation of the endpoint assumed
    at the design stage. This value can be updated later via blinded SSR.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default is \code{0.025}
    (one-sided) or \code{0.05} (two-sided).}

  \item{power}{Numeric in (0, 1). Desired power (1 - Type II error). Default
    is \code{0.9} (90\%).}

  \item{two.sided}{Logical. If \code{TRUE} (default), a two-sided test is used;
    if \code{FALSE}, a one-sided test. Non-inferiority designs typically use
    \code{two.sided = FALSE}.}

  \item{allocation}{Integer vector of length 2. Randomization ratio.
    Default \code{c(1, 1)} for 1:1 randomization. Use \code{c(2, 1)} for 2:1, etc.}

  \item{hypothesis}{Character. One of \code{"superiority"} (default),
    \code{"noninferiority"}, or \code{"equivalence"}.}

  \item{margin}{Numeric (positive). The non-inferiority or equivalence margin.
    Required when \code{hypothesis} is \code{"noninferiority"} or
    \code{"equivalence"}. For equivalence, a symmetric margin is assumed.}

  \item{dropout_rate}{Numeric in [0, 1). Expected proportion of subjects who
    drop out before the primary endpoint assessment. Default is \code{0}.
    When > 0, the randomized sample size is inflated accordingly.}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed sample size per group for
    any future SSR. If \code{NULL} (default), no upper bound is enforced.}
}
\details{
  The sample size per group for a two-sample mean comparison is calculated as:

  \deqn{n = \frac{\sigma^2 (z_{1-\alpha/2} + z_{1-\beta})^2}{\Delta^2}
    \left(\frac{1}{r_1} + \frac{1}{r_2}\right)}

  For non-inferiority (\code{two.sided = FALSE}):
  \deqn{n = \frac{\sigma^2 (z_{1-\alpha} + z_{1-\beta})^2}{(\Delta + M)^2}
    \left(\frac{1}{r_1} + \frac{1}{r_2}\right)}
  where \eqn{M} is the non-inferiority margin.

  When \code{dropout_rate > 0}, the number randomized per group is:
  \deqn{n_{randomized} = \lceil n_{evaluable} / (1 - dropout\_rate) \rceil}
}
\value{
  An object of class \code{c("ssr_design_continuous", "ssr_design")}, which is
  a named list containing:
  \describe{
    \item{endpoint}{Character. Always \code{"continuous"}.}
    \item{hypothesis}{Character. The hypothesis type.}
    \item{delta}{Numeric. The expected treatment difference.}
    \item{sigma}{Numeric. The design standard deviation.}
    \item{alpha, power, two.sided}{Design parameters.}
    \item{allocation}{Integer vector. Randomization ratio.}
    \item{margin}{Numeric or \code{NULL}. NI/equivalence margin.}
    \item{dropout_rate}{Numeric. Dropout proportion.}
    \item{n_per_group}{Integer. Required evaluable subjects per group.}
    \item{n_per_group_randomized}{Integer. Subjects to randomize per group
      (inflated for dropout).}
    \item{n_total}{Integer. Total sample size across both groups.}
    \item{n_max}{Integer or \code{NULL}. Maximum sample size per group.}
  }
}
\examples{
# ---- Superiority trial ----
# Blood pressure: expect 5 mmHg difference, SD = 12, 90\% power
design_sup <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
design_sup
# Each group: 286 subjects

# With 10\% dropout and 2:1 randomization
design_drop <- ssr_design_continuous(
  delta = 5, sigma = 12, power = 0.9,
  dropout_rate = 0.10, allocation = c(2, 1)
)

# ---- Non-inferiority trial ----
# NI margin = 2, SD = 10, one-sided alpha = 0.025
design_ni <- ssr_design_continuous(
  delta = 0, sigma = 10,
  hypothesis = "noninferiority", margin = 2,
  two.sided = FALSE, power = 0.8
)

# ---- Equivalence trial ----
# Equivalence margin = 3, SD = 8
design_eq <- ssr_design_continuous(
  delta = 0, sigma = 8,
  hypothesis = "equivalence", margin = 3,
  power = 0.8
)
}
\seealso{
  \code{\link{ssr_blinded_continuous}} for blinded variance re-estimation using
  this design object.

  \code{\link{ssr_conditional_power}} for conditional power calculations.
}
\references{
  Friedman LM, Furberg CD, DeMets DL, et al.
  \emph{Fundamentals of Clinical Trials}. 5th ed. Springer; 2015.

  ICH E9(R1). \emph{Addendum on Estimands and Sensitivity Analysis in Clinical
  Trials}. 2019.
}
