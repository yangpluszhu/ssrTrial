\name{ssr_blinded_continuous}
\alias{ssr_blinded_continuous}
\title{Blinded Variance Re-estimation for a Continuous Endpoint}
\description{
  Performs blinded sample size re-estimation (SSR) for a continuous endpoint by
  updating the pooled variance estimate from interim data, without unblinding the
  treatment allocation. This is the most commonly used and regulator-friendly SSR
  method in confirmatory trials.
}
\usage{
ssr_blinded_continuous(design, sigma_interim, n_interim = NULL,
                       delta_alternative = NULL, n_max = NULL,
                       method = "variance_ratio")
}
\arguments{
  \item{design}{An object of class \code{"ssr_design_continuous"}, created by
    \code{\link{ssr_design_continuous}}.}

  \item{sigma_interim}{Numeric (positive). The blinded estimate of the overall
    standard deviation obtained from the interim data (pooled across both groups).}

  \item{n_interim}{Integer or \code{NULL}. Total interim sample size (both
    groups combined). Used for informational purposes and warning generation.}

  \item{delta_alternative}{Numeric or \code{NULL}. The treatment difference to
    assume going forward. If \code{NULL} (default), the original design value is
    retained. Changing this in a blinded analysis is generally not recommended.}

  \item{n_max}{Integer or \code{NULL}. Maximum allowed sample size per group.
    If \code{NULL}, the value from \code{design} is used.}

  \item{method}{Character. Currently only \code{"variance_ratio"} is supported.
    Adjusts the sample size in proportion to the variance inflation factor.}
}
\details{
  The core formula for blinded variance re-estimation:

  \deqn{N_{new} = N_{old} \times \frac{\hat{\sigma}^2_{interim}}{\sigma^2_{design}}}

  This method does \strong{not} use any between-group comparison, so it
  typically has negligible impact on the Type I error rate and does not require
  alpha adjustment. It is well accepted by FDA, EMA, and NMPA for Phase III
  confirmatory trials.

  \strong{Limitations:}
  \itemize{
    \item Cannot detect whether the true treatment effect differs from the design
      assumption.
    \item If the treatment itself affects variability, the pooled estimate may
      be slightly biased. Adjusted estimators (e.g., residual-based, EM) can
      mitigate this.
  }
}
\value{
  An object of class \code{"ssr_result"} (see \link{ssr_result-class}), with
  key fields:
  \describe{
    \item{nuisance_estimates}{List containing \code{sigma_hat}, \code{variance_ratio},
      and \code{sigma_inflation}.}
    \item{recommended_n}{Integer. Recommended sample size per group.}
    \item{decision}{Character. One of \code{"increase"}, \code{"no_change"}, or
      \code{"stop_futility"}.}
    \item{warnings}{Character vector. Any cautionary messages.}
  }
}
\examples{
# Design: delta = 5, SD = 12, 90\% power
design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
# Original N per group: 286

# Interim: blinded SD = 15 (larger than assumed)
result <- ssr_blinded_continuous(design, sigma_interim = 15, n_interim = 200)
print(result)
# Variance ratio: 1.56, recommended N: 447

# Generate an HTML report
\dontrun{
ssr_report(result, format = "html", file = "ssr_continuous.html")
}
}
\seealso{
  \code{\link{ssr_design_continuous}} to create the design object.
  \code{\link{ssr_conditional_power}} for unblinded re-estimation.
}
\references{
  Friede T, Kieser M. Blinded sample size recalculation in clinical trials by
  using count data. \emph{Biom J}. 2006;48(2):229-246.

  Wellek S, Hampel B. A modification of the P-value concept with a view to
  avoiding the obligation to specify alpha in advance. With discussion.
  \emph{Biometrie und Informatik in Medizin und Biologie}. 1999;30:16-37.

  FDA. \emph{Adaptive Designs for Medical Device Clinical Studies}. 2016.
}
