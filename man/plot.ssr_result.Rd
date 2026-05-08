\name{plot.ssr_result}
\alias{plot.ssr_result}
\title{Plot Method for \code{ssr_result} Objects}
\description{
  Generates diagnostic plots for sample size re-estimation results. Four plot
  types are available, each tailored to different aspects of the SSR analysis.
}
\usage{
\method{plot}{ssr_result}(x, type = "cp_curve", ...)
}
\arguments{
  \item{x}{An \code{"ssr_result"} object, typically returned by
    \code{\link{ssr_blinded_continuous}}, \code{\link{ssr_conditional_power}},
    \code{\link{ssr_promising_zone}}, or \code{\link{ssr_group_sequential}}.}

  \item{type}{Character. The type of plot to produce:
    \describe{
      \item{\code{"cp_curve"}}{Conditional power vs final sample size multiplier.
        Requires \code{conditional_power\$z_interim} and
        \code{conditional_power\$information_fraction} in the result.}
      \item{\code{"promising_zone"}}{Promising Zone decision diagram with
        colored regions (futility, promising, favorable) and the current CP
        marked. Requires \code{conditional_power} in the result.}
      \item{\code{"variance_sensitivity"}}{Sample size vs standard deviation
        sensitivity analysis curve, with design and interim estimates marked.
        Requires \code{design_original\$sigma_design} and
        \code{nuisance_estimates\$sigma_hat}.}
      \item{\code{"bounds"}}{Group sequential efficacy (and futility) boundary
        plot. Requires \code{treatment_effect_estimates\$bounds_table}.}
    }}

  \item{\ldots}{Additional arguments passed to the underlying plotting functions
    (currently unused).}
}
\details{
  All plots use base R graphics (no external packages required).

  \strong{CP curve} (\code{type = "cp_curve"}):
  Plots the conditional power as a function of the final sample size relative
  to the interim. Horizontal reference lines mark the favorable (80\%), neutral
  (50\%), and futility (20\%) thresholds.

  \strong{Promising Zone} (\code{type = "promising_zone"}):
  A stacked bar chart with three colored regions --- red (futility), yellow
  (promising), green (favorable) --- with the observed CP marked by a blue
  point and horizontal line.

  \strong{Variance sensitivity} (\code{type = "variance_sensitivity"}):
  A curve showing how the required sample size per group increases with the
  standard deviation. The design value is marked in black; the interim
  estimate is marked in red (if available).

  \strong{Group sequential bounds} (\code{type = "bounds"}):
  Plots the efficacy boundary (blue) and optional futility boundary (red)
  against the information time.
}
\value{
  Produces a plot on the current graphics device. Returns \code{invisible(NULL)}
  if the required data is missing; otherwise no return value.
}
\examples{
# Variance sensitivity plot (continuous endpoint)
design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
result <- ssr_blinded_continuous(design, sigma_interim = 15)
plot(result, type = "variance_sensitivity")

# Promising Zone decision diagram
cp_result <- ssr_conditional_power(
  endpoint = "continuous",
  z_interim = 1.5, information_frac = 0.5,
  n_final = 200, n_interim = 100
)
pz_result <- ssr_promising_zone(
  cp = cp_result, n_plan = 200, n_max = 350
)
plot(pz_result, type = "promising_zone")

# Group sequential boundary plot
gs_result <- ssr_group_sequential(
  information_times = c(0.33, 0.67, 1.0),
  spending_func = "obrien_fleming",
  futility = TRUE
)
plot(gs_result, type = "bounds")
}
\seealso{
  \code{\link{ssr_result-class}} for the result object structure,
  \code{\link{ssr_report}} for text/HTML report generation.
}
