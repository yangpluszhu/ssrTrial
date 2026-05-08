\name{ssr_design_binary}
\alias{ssr_design_binary}
\title{Design a Clinical Trial with a Binary Endpoint}
\description{
  Creates a trial design object for a binary endpoint (e.g., response rate,
  remission rate, cure rate, event occurrence). Supports risk difference,
  risk ratio, and odds ratio scales.
}
\usage{
ssr_design_binary(p_control, p_treatment, effect_scale = "risk_difference",
                  alpha = 0.025, power = 0.9, two.sided = TRUE,
                  allocation = c(1, 1), hypothesis = "superiority",
                  margin = NULL, dropout_rate = 0, n_max = NULL)
}
\arguments{
  \item{p_control}{Numeric in (0, 1). Expected event rate in the control group.}

  \item{p_treatment}{Numeric in (0, 1). Expected event rate in the treatment group.}

  \item{effect_scale}{Character. The effect scale for sample size calculation.
    One of \code{"risk_difference"} (default), \code{"risk_ratio"}, or
    \code{"odds_ratio"}.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{power}{Numeric in (0, 1). Desired power. Default \code{0.9}.}

  \item{two.sided}{Logical. Two-sided (\code{TRUE}, default) or one-sided test.}

  \item{allocation}{Integer vector of length 2. Randomization ratio.
    Default \code{c(1, 1)}.}

  \item{hypothesis}{Character. \code{"superiority"} (default),
    \code{"noninferiority"}, or \code{"equivalence"}.}

  \item{margin}{Numeric or \code{NULL}. Non-inferiority or equivalence margin.
    Required for NI/equivalence designs.}

  \item{dropout_rate}{Numeric in [0, 1). Expected dropout rate. Default \code{0}.}

  \item{n_max}{Integer or \code{NULL}. Maximum sample size per group.}
}
\details{
  The sample size per group for comparing two proportions (risk difference scale)
  uses the formula:

  \deqn{n = \frac{\left[z_\alpha\sqrt{2\bar{p}(1-\bar{p})} +
    z_\beta\sqrt{p_T(1-p_T)+p_C(1-p_C)}\right]^2}{(p_T - p_C)^2}}

  where \eqn{\bar{p} = (p_T + p_C)/2}.

  For non-inferiority the margin is subtracted from the alternative hypothesis
  difference, and the test is one-sided. For equivalence the TOST (two one-sided
  tests) approach is used.

  The design object also stores the derived effect measures:
  \itemize{
    \item Risk difference: \eqn{p_T - p_C}
    \item Risk ratio: \eqn{p_T / p_C}
    \item Odds ratio: \eqn{[p_T/(1-p_T)] / [p_C/(1-p_C)]}
  }
}
\value{
  An object of class \code{c("ssr_design_binary", "ssr_design")}, a named list
  containing:
  \describe{
    \item{endpoint}{\code{"binary"}}
    \item{hypothesis}{Hypothesis type}
    \item{p_control, p_treatment}{Group event rates}
    \item{effect_scale}{Effect measure used}
    \item{risk_difference}{\eqn{p_T - p_C}}
    \item{risk_ratio}{\eqn{p_T / p_C}}
    \item{odds_ratio}{Odds ratio}
    \item{n_per_group}{Required evaluable subjects per group}
    \item{n_per_group_randomized}{Adjusted for dropout}
    \item{n_total}{Total sample size}
  }
}
\examples{
# ---- Superiority: cure rate 70\% vs 82\% ----
design <- ssr_design_binary(
  p_control = 0.70, p_treatment = 0.82,
  power = 0.9
)
design
# Each group: 625 subjects

# ---- Non-inferiority: margin = 0.10 on risk difference ----
design_ni <- ssr_design_binary(
  p_control = 0.70, p_treatment = 0.68,
  hypothesis = "noninferiority", margin = 0.10,
  two.sided = FALSE, power = 0.8
)

# ---- Using odds ratio scale ----
design_or <- ssr_design_binary(
  p_control = 0.30, p_treatment = 0.45,
  effect_scale = "odds_ratio", power = 0.9
)
}
\seealso{
  \code{\link{ssr_blinded_binary}} for blinded overall rate re-estimation.
}
\references{
  Fleiss JL, Levin B, Paik MC.
  \emph{Statistical Methods for Rates and Proportions}. 3rd ed. Wiley; 2003.

  Farrington CP, Manning G. Test statistics and sample size formulae for
  comparative binomial trials with null hypothesis of non-zero risk difference
  or non-unity relative risk. \emph{Stat Med}. 1990;9(12):1447-1454.
}
