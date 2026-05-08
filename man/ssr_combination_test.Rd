\name{ssr_combination_test}
\alias{ssr_combination_test}
\title{Combination Test for Type I Error Control in Adaptive Designs}
\description{
  Implements the inverse normal combination test and the Fisher combination test
  for controlling the Type I error rate in adaptive trial designs. These methods
  allow sample size modification at interim without inflating the alpha level,
  as long as the combination rule is pre-specified.
}
\usage{
ssr_combination_test(p1, p2 = NULL,
                     weights = c(sqrt(0.5), sqrt(0.5)),
                     method = "inverse_normal",
                     alpha = 0.025, side = "one-sided")
}
\arguments{
  \item{p1}{Numeric in (0, 1). The p-value from the first stage (interim
    analysis).}

  \item{p2}{Numeric in (0, 1) or \code{NULL}. The p-value from the second stage.
    If \code{NULL}, only the first-stage combined statistic is computed and no
    final decision is made.}

  \item{weights}{Numeric vector of length 2, \code{c(w1, w2)}. Combination
    weights for the two stages. Default \code{c(sqrt(0.5), sqrt(0.5))} (equal
    weights, normalized). Larger weights give more influence to the
    corresponding stage.}

  \item{method}{Character. Combination method:
    \describe{
      \item{\code{"inverse_normal"}}{Inverse normal combination (default).}
      \item{\code{"fisher"}}{Fisher combination.}
    }}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}
    (one-sided).}

  \item{side}{Character. \code{"one-sided"} (default) or \code{"two-sided"}.}
}
\details{
  \strong{Inverse normal combination:}
  \deqn{Z_{comb} = w_1 \Phi^{-1}(1 - p_1) + w_2 \Phi^{-1}(1 - p_2)}

  The weights are normalized so that \eqn{w_1^2 + w_2^2 = 1}. Reject
  \eqn{H_0} if \eqn{Z_{comb} > z_{1-\alpha}}.

  \strong{Fisher combination:}
  \deqn{T = -2 \log(p_1) - 2 \log(p_2)}

  Under \eqn{H_0}, \eqn{T \sim \chi^2_4}. Reject if \eqn{p_{combined} < \alpha}.

  The key advantage of combination tests: even if the sample size is adjusted
  at interim based on \eqn{p_1} or the observed treatment effect, the Type I
  error rate is controlled because the combination rule is pre-specified and the
  p-values from each stage are valid (unconditionally).

  \strong{Typical workflow:}
  \enumerate{
    \item At interim, compute \eqn{p_1} from the first-stage data.
    \item Optionally cross an early efficacy boundary.
    \item Based on \eqn{p_1}, decide whether/how much to increase sample size.
    \item After completing the second stage, compute \eqn{p_2} from the
      second-stage data (or from the combined dataset).
    \item Apply the combination test to obtain \eqn{p_{combined}}.
  }
}
\value{
  An \code{"ssr_result"} object. Key outputs are in
  \code{treatment_effect_estimates}:
  \describe{
    \item{p1, p2}{Input p-values.}
    \item{test_statistic}{\eqn{Z_{comb}} (inverse normal) or \eqn{T}
      (Fisher).}
    \item{critical_value}{The rejection threshold.}
    \item{p_combined}{Combined p-value.}
    \item{reject_H0}{Logical. Whether \eqn{H_0} is rejected.}
    \item{weights}{Normalized weights used.}
  }
}
\examples{
# Inverse normal combination: promising interim, conclusive final
result <- ssr_combination_test(
  p1 = 0.08, p2 = 0.01,
  weights = c(sqrt(0.5), sqrt(0.5)),
  alpha = 0.025
)
print(result)

# Fisher combination
result2 <- ssr_combination_test(
  p1 = 0.08, p2 = 0.01,
  method = "fisher", alpha = 0.025
)
print(result2)

# First stage only (no final decision)
result3 <- ssr_combination_test(p1 = 0.10, alpha = 0.025)
print(result3)
}
\seealso{
  \code{\link{ssr_conditional_error}} for an alternative error control approach,
  \code{\link{ssr_promising_zone}} for zone-based adaptation.
}
\references{
  Lehmacher W, Wassmer G. Adaptive sample size calculations in group sequential
  trials. \emph{Biometrics}. 1999;55(4):1286-1290.

  Bauer P, Kohne K. Evaluation of experiments with adaptive interim analyses.
  \emph{Biometrics}. 1994;50(4):1029-1041.
}
