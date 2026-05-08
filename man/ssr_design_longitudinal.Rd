\name{ssr_design_longitudinal}
\alias{ssr_design_longitudinal}
\title{Design a Clinical Trial with a Longitudinal / Repeated-Measures Endpoint}
\description{
  Creates a trial design object for a longitudinal endpoint (e.g., multi-visit
  HbA1c, ADAS-Cog, eGFR slope, weight change). Supports ANCOVA, MMRM, and
  slope models with flexible correlation structures and dropout adjustment.
}
\usage{
ssr_design_longitudinal(delta, sigma, correlation = 0.5,
                        n_visits = 3, primary_visit = NULL,
                        model = "ancova", baseline_r2 = 0,
                        alpha = 0.025, power = 0.9, two.sided = TRUE,
                        allocation = c(1, 1), hypothesis = "superiority",
                        dropout_rate = 0, dropout_pattern = "uniform",
                        n_max = NULL)
}
\arguments{
  \item{delta}{Numeric (positive). Expected treatment difference at the primary
    visit (or slope difference for the slope model).}

  \item{sigma}{Numeric (positive). Endpoint standard deviation. For ANCOVA this
    is the raw SD; the residual SD is adjusted by \code{baseline_r2}.}

  \item{correlation}{Numeric in [0, 1). Visit-to-visit correlation under a
    compound symmetry structure. Default \code{0.5}. Only used for MMRM.}

  \item{n_visits}{Integer >= 2. Total number of visits (including baseline).
    Default \code{3}.}

  \item{primary_visit}{Integer or \code{NULL}. The visit to analyse (1-indexed).
    Default is the last visit (\code{n_visits}).}

  \item{model}{Character. \code{"ancova"} (ANCOVA on change from baseline,
    default), \code{"mmrm"} (mixed model for repeated measures), or
    \code{"slope"} (random slope model).}

  \item{baseline_r2}{Numeric in [0, 1). Proportion of variance explained by
    the baseline value. Default \code{0}. For ANCOVA, the residual SD is
    \eqn{\sigma \sqrt{1 - R^2}}.}

  \item{alpha}{Numeric in (0, 1). Default \code{0.025}.}

  \item{power}{Numeric in (0, 1). Default \code{0.9}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}

  \item{allocation}{Integer vector. Default \code{c(1, 1)}.}

  \item{hypothesis}{Character. Default \code{"superiority"}.}

  \item{dropout_rate}{Numeric in [0, 1). Proportion expected to drop out before
    the primary visit. Default \code{0}.}

  \item{dropout_pattern}{Character. \code{"uniform"} (default) or
    \code{"increasing"} (higher dropout in later visits).}

  \item{n_max}{Integer or \code{NULL}. Maximum sample size per group.}
}
\details{
  \strong{ANCOVA model:}
  \deqn{\sigma_{resid} = \sigma \sqrt{1 - R^2}}
  \deqn{n = \frac{2 \sigma_{resid}^2 (z_\alpha + z_\beta)^2}{\Delta^2}}

  \strong{MMRM model:} Under compound symmetry with \eqn{v} visits and
  correlation \eqn{\rho}, the efficiency factor is approximately:
  \deqn{f = \frac{v (1 - \rho)}{1 + (v - 1)\rho}}

  \strong{Slope model:}
  \deqn{\sigma_{slope} = \sigma \sqrt{\frac{12}{v(v^2 - 1)}}}

  When \code{dropout_rate > 0}, the sample size is inflated to account for
  subjects lost before the primary analysis visit.
}
\value{
  An object of class \code{c("ssr_design_longitudinal", "ssr_design")}, containing:
  \describe{
    \item{endpoint}{\code{"longitudinal"}}
    \item{model}{Analysis model}
    \item{n_visits, primary_visit}{Visit structure}
    \item{delta, sigma}{Design effect and SD}
    \item{sigma_resid}{Residual SD (after baseline adjustment)}
    \item{correlation}{Visit-to-visit correlation}
    \item{baseline_r2}{Baseline R-squared}
    \item{n_per_group}{Required per group}
    \item{n_per_group_adjusted}{After dropout adjustment}
    \item{n_per_group_randomized}{Final randomized count}
  }
}
\examples{
# ---- ANCOVA: endpoint at last visit ----
design_ancova <- ssr_design_longitudinal(
  delta = 3, sigma = 6.5,
  model = "ancova", baseline_r2 = 0.3,
  power = 0.9
)

# ---- MMRM: 4 visits, correlation 0.6, 15\% dropout ----
design_mmrm <- ssr_design_longitudinal(
  delta = 2.5, sigma = 7,
  model = "mmrm", n_visits = 4,
  correlation = 0.6, dropout_rate = 0.15,
  power = 0.9
)

# ---- Slope model: eGFR decline ----
design_slope <- ssr_design_longitudinal(
  delta = 1.5, sigma = 5,
  model = "slope", n_visits = 6,
  power = 0.8
)
}
\seealso{
  \code{\link{ssr_blinded_longitudinal}} for blinded residual variance
  re-estimation.
}
\references{
  Mallinckrodt CH, Lane PW, Schnell D, et al. Recommendations for the primary
  analysis of continuous endpoints in longitudinal clinical trials.
  \emph{Drug Inf J}. 2008;42(4):303-319.

  Lu K, Luo X, Chen PY. Sample size estimation for repeated measures analysis
  in randomized clinical trials with missing data. \emph{Int J Biostat}.
  2008;4(1):Article 9.
}
