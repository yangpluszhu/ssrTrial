\name{ssr_result-class}
\alias{ssr_result}
\alias{ssr_result-class}
\alias{print.ssr_result}
\alias{summary.ssr_result}
\title{The \code{ssr_result} Class: Unified Output for SSR Analyses}
\description{
  All sample size re-estimation functions in the \pkg{ssrTrial} package return
  an object of class \code{"ssr_result"}. This class provides a unified
  structure for results from different endpoint types and analysis methods,
  along with \code{print} and \code{summary} methods for formatted display.
}
\section{Structure}{
  An \code{ssr_result} object is a named list with the following fields:

  \describe{
    \item{endpoint}{Character. The endpoint type (e.g., \code{"continuous"},
      \code{"binary"}, \code{"survival"}, \code{"count"}, \code{"ordinal"},
      \code{"longitudinal"}, \code{"general"}).}

    \item{hypothesis}{Character. The hypothesis type: \code{"superiority"},
      \code{"noninferiority"}, or \code{"equivalence"}.}

    \item{method}{Character. The analysis method used (in both English and
      Chinese).}

    \item{design_original}{List. The original design parameters (e.g.,
      \code{n_per_group}, \code{sigma}, \code{alpha}, \code{power}).}

    \item{interim_summary}{List. Summary of the interim data (e.g.,
      \code{n_interim}, \code{total_events}).}

    \item{nuisance_estimates}{List. Blinded or unblinded estimates of nuisance
      parameters (e.g., \code{sigma_hat}, \code{variance_ratio},
      \code{lambda_overall_hat}).}

    \item{treatment_effect_estimates}{List. Treatment effect estimates (for
      unblinded methods; e.g., \code{p_combined}, \code{reject_H0},
      \code{conditional_error_original}).}

    \item{conditional_power}{List or \code{NULL}. Conditional power results
      (e.g., \code{cp}, \code{zone}, \code{information_fraction}).}

    \item{recommended_n}{Integer, list, or \code{NULL}. Recommended sample
      size per group (or a list with detailed recommendations).}

    \item{recommended_events}{Integer or \code{NULL}. Recommended target event
      count (survival endpoints).}

    \item{recommended_exposure}{Numeric or \code{NULL}. Recommended person-years
      per group (count endpoints).}

    \item{decision}{Character or \code{NULL}. The decision code (e.g.,
      \code{"increase"}, \code{"no_change"}, \code{"stop_futility"},
      \code{"early_success"}, \code{"extend_followup"}).}

    \item{decision_label}{Character. Human-readable decision label in Chinese.}

    \item{warnings}{Character vector. Cautionary messages.}

    \item{audit_trail}{List. Metadata: \code{timestamp},
      \code{package_version}, \code{r_version}, \code{seed}.}
  }
}
\section{Usage}{
  \preformatted{
  # print: concise summary to console
  print(result)
  result  # same as print

  # summary: detailed report with audit trail
  summary(result)
  }
}
\section{Methods}{
  \describe{
    \item{print(x, ...)}{Displays a formatted summary of the SSR result, including
      endpoint type, hypothesis, design parameters, interim estimates, recommended
      adjustments, and any warnings.}

    \item{summary(object, ...)}{Displays the full print output followed by the
      audit trail (timestamp, package version, R version, seed).}
  }
}
\examples{
# Create a design and run blinded SSR
design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
result <- ssr_blinded_continuous(design, sigma_interim = 15)

# Concise output
print(result)

# Detailed output with audit trail
summary(result)
}
\seealso{
  \code{\link{ssr_report}} for HTML/text report generation,
  \code{\link{plot.ssr_result}} for graphical output.
}
