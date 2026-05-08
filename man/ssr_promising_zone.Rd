\name{ssr_promising_zone}
\alias{ssr_promising_zone}
\title{Promising Zone Design for Sample Size Adaptation}
\description{
  Implements the Promising Zone design for adaptive sample size re-estimation.
  Based on the interim conditional power, the trial is partitioned into three
  zones --- futility, promising, and favorable --- each triggering a different
  action on sample size.
}
\usage{
ssr_promising_zone(cp, n_plan, n_max,
                   lower = 0.20, upper = 0.80,
                   rule = "increase_to_max",
                   target_power = 0.9, target_cp = 0.8,
                   z_interim = NULL, information_frac = NULL,
                   alpha = 0.025, two.sided = TRUE)
}
\arguments{
  \item{cp}{Numeric in [0, 1] or an \code{"ssr_result"} object returned by
    \code{\link{ssr_conditional_power}}. The conditional power value.}

  \item{n_plan}{Integer (positive). The originally planned final sample size
    per group.}

  \item{n_max}{Integer (positive). The maximum allowed sample size per group.
    Must be greater than \code{n_plan}.}

  \item{lower}{Numeric in [0, 1). Lower bound for the futility zone. If
    \code{CP < lower}, the trial enters the futility zone. Default \code{0.20}.}

  \item{upper}{Numeric in (0, 1]. Upper bound for the favorable zone. If
    \code{CP >= upper}, the trial enters the favorable zone. Default \code{0.80}.
    Must be greater than \code{lower}.}

  \item{rule}{Character. Rule for sample size increase in the promising zone.
    \describe{
      \item{\code{"increase_to_max"}}{Increase directly to \code{n_max}.}
      \item{\code{"increase_to_restore_power"}}{Increase just enough to restore
        the target power. Requires \code{z_interim} and \code{information_frac}.}
      \item{\code{"increase_to_target_cp"}}{Increase to achieve a target
        conditional power.}
    }}

  \item{target_power}{Numeric in (0, 1). Target power for the
    \code{"increase_to_restore_power"} rule. Default \code{0.9}.}

  \item{target_cp}{Numeric in (0, 1). Target conditional power for the
    \code{"increase_to_target_cp"} rule. Default \code{0.8}.}

  \item{z_interim}{Numeric or \code{NULL}. The interim Z-statistic. Used by
    the \code{"increase_to_restore_power"} rule. If \code{cp} is an
    \code{ssr_result}, extracted automatically.}

  \item{information_frac}{Numeric in (0, 1) or \code{NULL}. The interim
    information fraction. Used by the \code{"increase_to_restore_power"} rule.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}
}
\details{
  The three decision zones:

  \tabular{lll}{
    Zone \tab Conditional Power \tab Action \cr
    Futility \tab CP < \code{lower} \tab Stop for futility or do not increase \cr
    Promising \tab \code{lower} <= CP < \code{upper} \tab Increase sample size \cr
    Favorable \tab CP >= \code{upper} \tab Maintain original plan \cr
  }

  \strong{Type I error control} is \emph{not} automatically maintained by this
  function alone. You must use one of the following approaches:
  \itemize{
    \item Combine with an inverse normal combination test
      (\code{\link{ssr_combination_test}}).
    \item Use the conditional error principle
      (\code{\link{ssr_conditional_error}}).
    \item Calibrate critical values via simulation
      (\code{\link{ssr_simulate}}).
  }

  A warning is always generated reminding the user to apply an appropriate
  error control method.
}
\value{
  An \code{"ssr_result"} object with:
  \describe{
    \item{conditional_power}{List with \code{cp}, \code{zone},
      \code{lower_bound}, \code{upper_bound}.}
    \item{recommended_n}{Final recommended sample size per group.}
    \item{decision}{\code{"stop_futility"}, \code{"increase"}, or
      \code{"no_change"}.}
  }
}
\examples{
# Direct conditional power value
result <- ssr_promising_zone(
  cp = 0.45, n_plan = 200, n_max = 350,
  lower = 0.20, upper = 0.80
)
print(result)

# Combined with conditional power calculation
cp_result <- ssr_conditional_power(
  endpoint = "continuous",
  z_interim = 1.5, information_frac = 0.5,
  n_final = 200, n_interim = 100,
  delta_future = 5, sigma = 12
)
result2 <- ssr_promising_zone(
  cp = cp_result, n_plan = 200, n_max = 350,
  rule = "increase_to_restore_power"
)
print(result2)
}
\seealso{
  \code{\link{ssr_conditional_power}} to compute CP,
  \code{\link{ssr_combination_test}} for Type I error control.
}
\references{
  Mehta CR, Pocock SJ. Adaptive increase in sample size when interim results
  are promising: a practical guide with examples. \emph{Stat Med}.
  2011;30(28):3267-3284.
}
