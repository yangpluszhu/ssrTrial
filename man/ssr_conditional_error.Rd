\name{ssr_conditional_error}
\alias{ssr_conditional_error}
\title{Conditional Error Principle for Type I Error Control}
\description{
  Implements the conditional error (CE) approach for Type I error control in
  adaptive designs. Given the interim test statistic, this method computes the
  remaining Type I error "budget" and ensures that any design modification does
  not exceed it.
}
\usage{
ssr_conditional_error(z_interim, information_frac, alpha = 0.025,
                      boundary = NULL, n_new = NULL, test = "z")
}
\arguments{
  \item{z_interim}{Numeric. The interim Z-statistic.}

  \item{information_frac}{Numeric in (0, 1). The fraction of information
    observed at the interim analysis.}

  \item{alpha}{Numeric in (0, 1). Overall significance level. Default
    \code{0.025}.}

  \item{boundary}{Numeric or \code{NULL}. The original design's final analysis
    boundary (Z critical value). If \code{NULL}, the standard critical value
    \eqn{z_{1-\alpha}} is used.}

  \item{n_new}{Integer or \code{NULL}. The adjusted final sample size per
    group. If provided, the function computes the corresponding adjusted
    critical value.}

  \item{test}{Character. The test statistic for the final analysis. Default
    \code{"z"} for the standard Z-test.}
}
\details{
  The conditional error rate is defined as:
  \deqn{CE(z) = P_{H_0}(Z_{final} > c \mid Z_{interim} = z)}

  Under \eqn{H_0} with independent increments:
  \deqn{CE(z) = 1 - \Phi\left(\frac{c - \sqrt{t} \cdot z}{\sqrt{1 - t}}\right)}

  where \eqn{t} is the information fraction and \eqn{c} is the original critical
  value.

  \strong{The conditional error principle} states that any adaptive modification
  of the trial design is valid as long as:
  \deqn{CE_{new}(z) \le CE_{old}(z) \quad \text{for all } z}

  This principle permits a wide range of adaptations:
  \itemize{
    \item Sample size increase or decrease
    \item Changes in allocation ratio
    \item Changes in analysis timepoints
    \item Switching between statistical tests
  }

  \strong{Warnings:}
  \itemize{
    \item If \eqn{CE > 2\alpha}, a warning flags that the interim evidence is
      strong under \eqn{H_0} and operational bias should be monitored.
    \item If \eqn{CE < 0.001}, a warning suggests the trial may not be worth
      continuing.
  }
}
\value{
  An \code{"ssr_result"} object. Key outputs are in
  \code{treatment_effect_estimates}:
  \describe{
    \item{z_interim}{The interim Z-statistic.}
    \item{information_fraction}{Information fraction used.}
    \item{conditional_error_original}{The CE under the original design.}
    \item{conditional_error_new}{The CE under the new design (equal to original
      in the current implementation).}
    \item{z_critical_original}{Original critical value.}
    \item{z_critical_new}{Adjusted critical value for the new design.}
  }
}
\examples{
# Interim Z = 1.5 at 50\% information
result <- ssr_conditional_error(
  z_interim = 1.5, information_frac = 0.5,
  alpha = 0.025, n_new = 300
)
print(result)

# Strong interim evidence
result2 <- ssr_conditional_error(
  z_interim = 2.5, information_frac = 0.4,
  alpha = 0.025
)
print(result2)
}
\seealso{
  \code{\link{ssr_combination_test}} for the inverse normal approach,
  \code{\link{ssr_conditional_power}} for CP calculation.
}
\references{
  Mueller HH, Schafer H. Adaptive group sequential designs for clinical trials:
  combining the advantages of adaptive and of classical group sequential
  approaches. \emph{Biometrics}. 2001;57(3):886-891.

  Posch M, Bauer P. Adaptive two stage designs and the conditional error
  function. \emph{Biometr J}. 1999;41(6):689-696.
}
