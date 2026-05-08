\name{ssr_group_sequential}
\alias{ssr_group_sequential}
\title{Group Sequential Design Boundaries}
\description{
  Computes efficacy (and optionally futility) boundaries for group sequential
  designs using alpha spending functions. Supports O'Brien-Fleming, Pocock,
  Haybittle-Peto, and Hwang-Shih-DeCani (HSD) spending families.
}
\usage{
ssr_group_sequential(information_times = c(0.5, 1.0),
                     alpha = 0.025,
                     spending_func = "obrien_fleming",
                     spending_param = NULL,
                     futility = FALSE,
                     futility_binding = "non_binding",
                     beta_spending = TRUE,
                     beta = 0.1)
}
\arguments{
  \item{information_times}{Numeric vector. The information fractions at each
    analysis, e.g., \code{c(0.5, 1.0)} for one interim analysis at 50\% and
    a final analysis. Must be strictly increasing, all in (0, 1].}

  \item{alpha}{Numeric in (0, 1). Overall one-sided significance level.
    Default \code{0.025}.}

  \item{spending_func}{Character. Alpha spending function family:
    \describe{
      \item{\code{"obrien_fleming"}}{O'Brien-Fleming type --- stringent early
        boundaries (default).}
      \item{\code{"pocock"}}{Pocock type --- constant boundaries across
        analyses.}
      \item{\code{"haybittle_peto"}}{Haybittle-Peto type --- extremely
        stringent early boundary (z = 3.0 at interim).}
      \item{\code{"hsd"}}{Hwang-Shih-DeCani parametric family.}
    }}

  \item{spending_param}{Numeric or \code{NULL}. Parameter for the HSD spending
    function. Negative values yield O'Brien-Fleming-like spending; positive
    values yield Pocock-like spending. Default \code{-4}. Ignored for other
    spending functions.}

  \item{futility}{Logical. Whether to compute futility boundaries.
    Default \code{FALSE}.}

  \item{futility_binding}{Character. \code{"binding"} or \code{"non_binding"}
    (default). Binding futility boundaries must be respected (affect the Type I
    error); non-binding boundaries are advisory.}

  \item{beta_spending}{Logical. Whether to use beta spending to define the
    futility boundary. Default \code{TRUE}.}

  \item{beta}{Numeric in (0, 1). Overall Type II error rate. Default \code{0.1}
    (i.e., 90\% power).}
}
\details{
  \strong{Alpha spending functions:}
  \itemize{
    \item O'Brien-Fleming:
      \eqn{\alpha^*(t) = 2 - 2\Phi(z_{\alpha/2} / \sqrt{t})}
    \item Pocock:
      \eqn{\alpha^*(t) = \alpha \cdot \ln(1 + (e-1) \cdot t)}
    \item Hwang-Shih-DeCani:
      \eqn{\alpha^*(t) = \alpha \cdot (1 - e^{-\gamma t}) / (1 - e^{-\gamma})}
  }

  The efficacy boundary at each analysis is determined by the incremental alpha
  spent since the previous analysis.

  Futility boundaries (when requested) are based on conditional power
  considerations.
}
\value{
  An \code{"ssr_result"} object. The key output is in
  \code{treatment_effect_estimates\$bounds_table}: a data frame with columns:
  \describe{
    \item{analysis}{Analysis number (1, 2, ..., K).}
    \item{information_time}{Information fraction at each analysis.}
    \item{efficacy_bound}{Z critical value for efficacy.}
    \item{cum_alpha_spent}{Cumulative alpha spent up to this analysis.}
    \item{futility_bound}{Z critical value for futility (if requested).}
  }
}
\examples{
# O'Brien-Fleming: 2 analyses (50\% + 100\%)
result <- ssr_group_sequential(
  information_times = c(0.5, 1.0),
  alpha = 0.025,
  spending_func = "obrien_fleming"
)
print(result)

# Pocock: 3 analyses + non-binding futility
result2 <- ssr_group_sequential(
  information_times = c(0.33, 0.67, 1.0),
  alpha = 0.025,
  spending_func = "pocock",
  futility = TRUE,
  futility_binding = "non_binding"
)
print(result2)

# HSD with custom parameter
result3 <- ssr_group_sequential(
  information_times = c(0.25, 0.50, 0.75, 1.0),
  spending_func = "hsd", spending_param = -2
)
print(result3)
}
\seealso{
  \code{\link{ssr_combination_test}} for combination-based error control,
  \code{\link{ssr_conditional_error}} for the conditional error approach.
}
\references{
  Lan KKG, DeMets DL. Discrete sequential boundaries for clinical trials.
  \emph{Biometrika}. 1983;70(3):659-663.

  O'Brien PC, Fleming TR. A multiple testing procedure for clinical trials.
  \emph{Biometrics}. 1979;35(3):549-556.

  Hwang IK, Shih WJ, DeCani JS. Group sequential designs using a family of
  type I error probability spending functions. \emph{Stat Med}.
  1990;9(12):1439-1445.
}
