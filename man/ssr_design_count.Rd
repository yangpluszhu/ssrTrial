\name{ssr_design_count}
\alias{ssr_design_count}
\title{Design a Clinical Trial with a Count Endpoint}
\description{
  Creates a trial design object for a count endpoint (e.g., COPD exacerbations,
  seizure frequency, migraine days, hospitalizations). Supports Poisson and
  negative binomial models.
}
\usage{
ssr_design_count(lambda_control, lambda_treatment = NULL,
                 rate_ratio = NULL, model = "poisson",
                 dispersion = NULL, exposure_per_subject = 1,
                 alpha = 0.025, power = 0.9, two.sided = TRUE,
                 allocation = c(1, 1), hypothesis = "superiority",
                 margin = NULL, dropout_rate = 0, n_max = NULL)
}
\arguments{
  \item{lambda_control}{Numeric (positive). Event rate in the control group
    (events per person-year).}

  \item{lambda_treatment}{Numeric (positive) or \code{NULL}. Event rate in the
    treatment group. If \code{NULL}, derived from \code{lambda_control * rate_ratio}.}

  \item{rate_ratio}{Numeric or \code{NULL}. Expected rate ratio
    (treatment / control). Alternative to specifying \code{lambda_treatment} directly.}

  \item{model}{Character. \code{"poisson"} (default) or \code{"negative_binomial"}.}

  \item{dispersion}{Numeric or \code{NULL}. The negative binomial size parameter
    (\code{theta}). Smaller values indicate more over-dispersion. Required when
    \code{model = "negative_binomial"}.}

  \item{exposure_per_subject}{Numeric (positive). Expected exposure time per
    subject (years). Default \code{1}.}

  \item{alpha}{Numeric in (0, 1). Significance level. Default \code{0.025}.}

  \item{power}{Numeric in (0, 1). Desired power. Default \code{0.9}.}

  \item{two.sided}{Logical. Default \code{TRUE}.}

  \item{allocation}{Integer vector. Default \code{c(1, 1)}.}

  \item{hypothesis}{Character. Default \code{"superiority"}.}

  \item{margin}{Numeric or \code{NULL}. NI/equivalence margin (rate ratio scale).}

  \item{dropout_rate}{Numeric in [0, 1). Default \code{0}.}

  \item{n_max}{Integer or \code{NULL}. Maximum sample size per group.}
}
\details{
  Under the Poisson model, the required exposure per group is:

  \deqn{T_{per\ group} = \frac{(z_\alpha + z_\beta)^2 (1/\lambda_T + 1/\lambda_C)}
    {(\log RR)^2}}

  Under the negative binomial model, an inflation factor is applied:

  \deqn{T_{NB} = T_{Poisson} \times (1 + \bar{\lambda} / \theta)}

  where \eqn{\theta} is the dispersion (size) parameter and
  \eqn{\bar{\lambda} = (\lambda_T + \lambda_C)/2}.

  The per-group sample size is then:
  \deqn{n = \lceil T / \text{exposure\_per\_subject} \rceil}
}
\value{
  An object of class \code{c("ssr_design_count", "ssr_design")}, containing:
  \describe{
    \item{endpoint}{\code{"count"}}
    \item{lambda_control, lambda_treatment}{Group event rates}
    \item{rate_ratio}{Rate ratio}
    \item{model}{\code{"poisson"} or \code{"negative_binomial"}}
    \item{dispersion}{Theta parameter (NB only)}
    \item{exposure_per_group}{Required exposure (person-years) per group}
    \item{n_per_group}{Required subjects per group}
    \item{n_per_group_randomized}{Adjusted for dropout}
  }
}
\examples{
# ---- Poisson model: 1.2 vs 0.8 events/year ----
design_pois <- ssr_design_count(
  lambda_control = 1.2, lambda_treatment = 0.8,
  power = 0.9
)
design_pois
# Exposure per group: 158 person-years, 158 subjects

# ---- Negative binomial: over-dispersed data ----
design_nb <- ssr_design_count(
  lambda_control = 1.2, lambda_treatment = 0.8,
  model = "negative_binomial", dispersion = 1.5,
  power = 0.9
)

# ---- Specify rate ratio instead ----
design_rr <- ssr_design_count(
  lambda_control = 1.2, rate_ratio = 0.67,
  power = 0.9
)

# ---- With 0.5-year follow-up per subject ----
design_short <- ssr_design_count(
  lambda_control = 1.2, lambda_treatment = 0.8,
  exposure_per_subject = 0.5, power = 0.9
)
}
\seealso{
  \code{\link{ssr_blinded_count}} for blinded rate and dispersion re-estimation.
}
\references{
  Keene ON, Jones MRK, Lane PW, Anderson J. Analysis of exacerbation rates in
  COPD: a comparison of 17 trials with a Poisson and negative binomial model.
  \emph{Stat Med}. 2008;27(11):2069-2085.

  Zhu L, Lakkis H. Sample size calculation for comparing two negative binomial
  rates. \emph{Stat Med}. 2014;33(3):376-387.
}
