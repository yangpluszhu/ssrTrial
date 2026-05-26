# ssrTrial <img src="man/figures/logo.png" align="right" height="139" alt="" />

**Sample Size Re-estimation for Clinical Trials**

[![CRAN status](https://www.r-pkg.org/badges/version/ssrTrial)](https://CRAN.R-project.org/package=ssrTrial)
[![R-CMD-check](https://github.com/yangpluszhu/ssrTrial/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/yangpluszhu/ssrTrial/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

---

## Overview

`ssrTrial` is a comprehensive R package for **sample size re-estimation (SSR)** in confirmatory clinical trials. It provides a unified framework covering both **blinded** and **unblinded** SSR methods across **six endpoint types**, with built-in simulation capabilities for regulatory submission validation.

### What is Sample Size Re-estimation?

Sample size re-estimation is an adaptive design technique that allows trialists to update the originally planned sample size based on interim data, while maintaining strict control of the Type I error rate. This is particularly useful when:

- The true variance or event rate is uncertain at the design stage
- The observed treatment effect is promising but underpowered
- Regulatory agencies require robust operating characteristics

---

## Key Features

| Category | Capabilities |
|----------|-------------|
| **6 Endpoint Types** | Continuous, Binary, Survival, Count, Ordinal, Longitudinal |
| **Blinded SSR** | Variance, event rate, dropout rate, dispersion re-estimation |
| **Unblinded SSR** | Conditional power, Promising Zone, Combination tests |
| **I Error Control** | Inverse-normal combination, Conditional error, Group sequential |
| **Simulation Engine** | Type I error, power, expected sample size simulation |
| **Rich Output** | Print, summary, plots (CP curves, PZ diagrams, boundaries), HTML/text reports |

---

## Installation

### From GitHub (recommended)

```r
# Install devtools if not already installed
install.packages("devtools")

# Install ssrTrial
devtools::install_github("yangpluszhu/ssrTrial")
```

### From source

```r
# Clone the repository
git clone https://github.com/yangpluszhu/ssrTrial.git

# Install locally
devtools::install_local("ssrTrial")
```

### Requirements

- R >= 4.0.0
- Packages: `stats`, `MASS`, `survival`, `ggplot2` (>= 3.4.0)

---

## Quick Start

```r
library(ssrTrial)

# Step 1: Design a superiority trial with a continuous endpoint
design <- ssr_design_continuous(
  delta   = 5,           # Expected treatment difference
  sigma   = 12,          # Standard deviation
  alpha   = 0.025,       # One-sided significance level
  power   = 0.9          # 90% power
)
#> Each group: 286 subjects

# Step 2: Blinded variance re-estimation at interim
result <- ssr_blinded_continuous(
  design,
  sigma_interim = 15,     # Interim blinded SD estimate
  n_interim     = 200     # Interim total sample size
)

# Step 3: Review the recommendation
print(result)
#> Recommended N per group : 447
#> Decision                : Increase sample size

# Step 4: Generate a report
ssr_report(result, format = "html", file = "ssr_report.html")
```

---

## Usage Examples

### Continuous Endpoint — Blinded Variance Re-estimation

The most common and regulator-friendly SSR approach. Only the pooled variance is updated; no treatment effect information is used.

```r
design <- ssr_design_continuous(
  delta       = 5,
  sigma       = 12,
  power       = 0.9,
  dropout_rate = 0.10
)

result <- ssr_blinded_continuous(design, sigma_interim = 15, n_interim = 200)
summary(result)
plot(result, type = "variance_sensitivity")
```

**Formula:**  *N<sub>new</sub> = N<sub>old</sub> &times; &sigma;&#770;<sup>2</sup><sub>interim</sub> / &sigma;<sup>2</sup><sub>design</sub>*

---

### Binary Endpoint — Blinded Overall Rate Re-estimation

Update sample size based on the observed overall event rate while preserving the assumed risk difference.

```r
design <- ssr_design_binary(
  p_control   = 0.70,
  p_treatment = 0.82,
  power       = 0.9
)

result <- ssr_blinded_binary(design, p_overall_interim = 0.73, n_interim = 300)
```

---

### Survival Endpoint — Event Rate Re-estimation

For time-to-event endpoints, the key metric is the number of events rather than total sample size.

```r
design <- ssr_design_survival(
  hr                = 0.75,
  median_control    = 24,     # months
  accrual_duration  = 18,
  followup_duration = 12,
  power             = 0.9
)

result <- ssr_blinded_survival(
  design,
  events_observed      = 120,
  person_time_observed = 3000,
  n_interim            = 300
)
```

**Formula:**  *D &prop; 4(z<sub>&alpha;</sub> + z<sub>&beta;</sub>)<sup>2</sup> / (log HR)<sup>2</sup>*

---

### Conditional Power

Calculate the probability of eventual success given the observed interim data.

```r
cp <- ssr_conditional_power(
  endpoint         = "continuous",
  z_interim        = 1.8,
  information_frac = 0.5,
  n_final          = 200,
  n_interim        = 100,
  delta_future     = 5,
  sigma            = 12,
  alpha            = 0.025
)
#> Conditional Power = 94.3%
```

Supports three future effect assumptions:
- `"design"` — uses the original design effect
- `"observed"` — uses the interim observed effect
- Numeric value — uses a clinically relevant effect

---

### Promising Zone Design

Classify interim results into decision zones and adjust sample size accordingly.

```r
pz <- ssr_promising_zone(
  cp     = 0.45,     # Conditional power
  n_plan = 200,      # Planned final N per group
  n_max  = 350,      # Maximum N per group
  lower  = 0.20,     # Futility boundary
  upper  = 0.80      # Favorable boundary
)
plot(pz, type = "promising_zone")
```

| Zone | Conditional Power | Decision |
|------|------------------|----------|
| Futility | CP < 20% | Stop or do not increase |
| Promising | 20% &le; CP < 80% | Increase sample size |
| Favorable | CP &ge; 80% | Continue as planned |

> **Note:** Promising Zone designs must be combined with a combination test or conditional error approach to control the Type I error rate.

---

### Inverse Normal Combination Test

Control the overall Type I error rate when sample size has been adapted at interim.

```r
ct <- ssr_combination_test(
  p1      = 0.08,                        # Stage 1 p-value
  p2      = 0.01,                        # Stage 2 p-value
  weights = c(sqrt(0.5), sqrt(0.5)),     # Equal weighting
  alpha   = 0.025
)
#> Z_comb = 2.64 > z_crit = 1.96  →  Reject H0
```

**Formula:**  *Z<sub>comb</sub> = w<sub>1</sub> &middot; &Phi;<sup>&minus;1</sup>(1 &minus; p<sub>1</sub>) + w<sub>2</sub> &middot; &Phi;<sup>&minus;1</sup>(1 &minus; p<sub>2</sub>)*

---

### Group Sequential Boundaries

Compute efficacy and futility boundaries using alpha-spending functions.

```r
gs <- ssr_group_sequential(
  information_times = c(0.5, 1.0),
  alpha             = 0.025,
  spending_func     = "obrien_fleming",
  futility          = TRUE
)
plot(gs, type = "bounds")
```

Supported spending functions: `obrien_fleming`, `pocock`, `haybittle_peto`, `hsd` (Hwang-Shih-DeCani family).

---

### Count Endpoint — Negative Binomial Model

```r
design <- ssr_design_count(
  lambda_control   = 1.2,
  lambda_treatment = 0.8,
  model            = "negative_binomial",
  dispersion       = 1.5,
  power            = 0.9
)

result <- ssr_blinded_count(
  design,
  total_events_interim  = 200,
  total_exposure_interim = 180
)
```

---

### Ordinal Endpoint — Wilcoxon Simulation

```r
design <- ssr_design_ordinal(
  prob_control   = c(0.08, 0.18, 0.30, 0.27, 0.17),
  prob_treatment = c(0.13, 0.24, 0.30, 0.22, 0.11),
  test           = "wilcoxon",
  power          = 0.9,
  nsim           = 5000
)
```

---

### Longitudinal Endpoint — MMRM

```r
design <- ssr_design_longitudinal(
  delta       = 2.5,
  sigma       = 7,
  model       = "mmrm",
  n_visits    = 4,
  correlation = 0.6,
  dropout_rate = 0.15,
  power       = 0.9
)

result <- ssr_blinded_longitudinal(
  design,
  sigma_resid_interim = 7.8,
  dropout_rate_interim = 0.20
)
```

---

### Operating Characteristics Simulation

Validate Type I error and power across multiple scenarios — essential for regulatory submissions.

```r
scenarios <- list(
  null        = list(delta = 0,    sigma = 12),
  alternative = list(delta = 5,    sigma = 12),
  high_var    = list(delta = 5,    sigma = 15)
)

ssr_simulate(
  endpoint = "continuous",
  scenario = scenarios,
  nsim     = 10000,
  seed     = 12345,
  method   = "combination"
)
```

---

## Function Reference

### Trial Design

| Function | Endpoint | Description |
|----------|----------|-------------|
| `ssr_design_continuous()` | Continuous | Two-sample mean difference, ANCOVA |
| `ssr_design_binary()` | Binary | Risk difference, risk ratio, odds ratio |
| `ssr_design_survival()` | Survival | Log-rank / Cox, event-driven |
| `ssr_design_count()` | Count | Poisson / Negative binomial |
| `ssr_design_ordinal()` | Ordinal | Wilcoxon / Proportional odds (simulation) |
| `ssr_design_longitudinal()` | Longitudinal | ANCOVA / MMRM / Slope model |

### Blinded SSR

| Function | What It Updates |
|----------|----------------|
| `ssr_blinded_continuous()` | Pooled variance |
| `ssr_blinded_binary()` | Overall event rate |
| `ssr_blinded_survival()` | Event rate, person-time |
| `ssr_blinded_count()` | Event rate, dispersion |
| `ssr_blinded_ordinal()` | Category distribution |
| `ssr_blinded_longitudinal()` | Residual variance, correlation, dropout |

### Unblinded SSR

| Function | Method |
|----------|--------|
| `ssr_conditional_power()` | Conditional power (analytical / simulation) |
| `ssr_promising_zone()` | Promising zone decision framework |
| `ssr_combination_test()` | Inverse-normal / Fisher combination |
| `ssr_conditional_error()` | Conditional error principle |
| `ssr_group_sequential()` | Alpha-spending boundaries (OF, Pocock, HSD) |

### Simulation & Output

| Function | Description |
|----------|-------------|
| `ssr_simulate()` | Multi-scenario operating characteristics |
| `print()` / `summary()` | Console output |
| `plot()` | CP curves, PZ diagram, sensitivity analysis, GS bounds |
| `ssr_report()` | Text or HTML formatted report |

---

## Supported Trial Designs

| Design Type | Support |
|-------------|---------|
| Superiority | Full support across all endpoints |
| Non-inferiority | Continuous, binary, survival, count |
| Equivalence | Continuous, binary |

---

## Regulatory Considerations

1. **Blinded SSR** generally has minimal impact on Type I error and is well-accepted by regulators (FDA, EMA, NMPA).
2. **Unblinded SSR** requires strict Type I error control through pre-specified methods (combination tests, conditional error, alpha-spending).
3. All adaptation rules must be **pre-specified** in the protocol or SAP.
4. Maximum sample size must be **pre-defined**.
5. Unblinded interim analyses should be conducted by an **independent DMC**.
6. Operating characteristics (Type I error, power, expected N) should be validated through **extensive simulation** for pivotal trials.

---

## Package Architecture

```
ssrTrial/
├── R/
│   ├── utils.R                     # Utility functions
│   ├── ssr_result.R                # S3 result class
│   ├── design_*.R (6 files)        # Design by endpoint type
│   ├── blinded_*.R (6 files)       # Blinded SSR by endpoint type
│   ├── conditional_power.R         # Conditional power
│   ├── promising_zone.R            # Promising zone
│   ├── combination_test.R          # Combination tests
│   ├── conditional_error.R         # Conditional error principle
│   ├── group_sequential.R          # Group sequential boundaries
│   ├── simulation.R                # Simulation engine
│   ├── plot.R                      # Visualization
│   └── report.R                    # Report generation
├── vignettes/
│   └── ssrTrial_manual.Rmd         # Full usage manual (Chinese)
├── man/                            # Documentation
├── DESCRIPTION
└── NAMESPACE
```

**22 R source files | 3,584 lines of code | 22 exported functions**

---

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/new-method`)
3. Commit your changes
4. Push to the branch (`git push origin feature/new-method`)
5. Open a Pull Request

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

---

## References

### Core adaptive design methods

- Bauer P, Kieser M. *Combining different phases in the development of medical treatments within a single trial.* Stat Med. 1999;18(14):1833-1848.
- Bauer P, Kohne K. *Evaluation of experiments with adaptive interim analyses.* Biometrics. 1994;50(4):1029-1041.
- Bretz F, Koenig F, Brannath W, Glimm E, Posch M. *Adaptive designs for confirmatory clinical trials.* Stat Med. 2009;28(8):1181-1217.
- Chen YHJ, DeMets DL, Lan KKG. *Increasing the sample size when the unblinded interim result is promising.* Stat Med. 2004;23(7):1023-1038.
- Lan KKG, Simon R, Halperin M. *Stochastically curtailed tests in long-term clinical trials.* Commun Stat C Seq Anal. 1982;1(3):207-219.
- Lehmacher W, Wassmer G. *Adaptive sample size calculations in group sequential trials.* Biometrics. 1999;55(4):1286-1290.
- Mehta C, Gao P, Bhatt DL, et al. *Optimizing Trial Design.* Circulation. 2009;119(4):597-605.
- Mehta CR, Pocock SJ. *Adaptive increase in sample size when interim results are promising: a practical guide with examples.* Stat Med. 2011;30(28):3267-3284.
- Müller HH, Schäfer H. *Adaptive group sequential designs for clinical trials: combining the advantages of adaptive and of classical group sequential approaches.* Biometrics. 2001;57(3):886-891.
- O'Brien PC, Fleming TR. *A multiple testing procedure for clinical trials.* Biometrics. 1979;35(3):549-556.
- Posch M, Bauer P. *Adaptive two stage designs and the conditional error function.* Biometrical Journal. 1999;41(6):689-696.
- Proschan MA, Hunsberger SA. *Designed extension of studies based on conditional power.* Biometrics. 1995;51(4):1315-1324.
- Lan KKG, DeMets DL. *Discrete sequential boundaries for clinical trials.* Biometrika. 1983;70(3):659-663.
- Hwang IK, Shih WJ, De Cani JS. *Group sequential designs using a family of type I error probability spending functions.* Stat Med. 1990;9(12):1439-1445.

### Endpoint-specific design and re-estimation

- Farrington CP, Manning G. *Test statistics and sample size formulae for comparative binomial trials with null hypothesis of non-zero risk difference or non-unity relative risk.* Stat Med. 1990;9(12):1447-1454.
- Fleiss JL, Levin B, Paik MC. *Statistical Methods for Rates and Proportions.* 3rd ed. Hoboken, NJ: Wiley; 2003.
- Friedman LM, Furberg CD, DeMets DL, Reboussin DM, Granger CB. *Fundamentals of Clinical Trials.* 5th ed. Cham: Springer; 2015.
- Friede T, Kieser M. *Sample size recalculation for binary data in internal pilot study designs.* Pharm Stat. 2004;3(4):269-279.
- Friede T, Kieser M. *Sample size recalculation in internal pilot study designs: a review.* Biometrical Journal. 2006;48(4):537-555.
- Lu K, Luo X, Chen PY. *Sample size estimation for repeated measures analysis in randomized clinical trials with missing data.* Int J Biostat. 2008;4(1):Article 9.
- Mallinckrodt CH, Lane PW, Schnell D, Peng Y, Mancuso JP. *Recommendations for the primary analysis of continuous endpoints in longitudinal clinical trials.* Drug Inf J. 2008;42(4):303-319.
- Schoenfeld DA. *Sample-size formula for the proportional-hazards regression model.* Biometrics. 1983;39(2):499-503.
- Freedman LS. *Tables of the number of patients required in clinical trials using the logrank test.* Stat Med. 1982;1(2):121-129.
- Whitehead J. *Sample size calculations for ordered categorical data.* Stat Med. 1993;12(24):2257-2271.
- Zhu H, Lakkis H. *Sample size calculation for comparing two negative binomial rates.* Stat Med. 2014;33(3):376-387.

### Regulatory guidance

- International Council for Harmonisation. *Addendum on estimands and sensitivity analysis in clinical trials to the guideline on statistical principles for clinical trials E9(R1).* 2019.
- International Council for Harmonisation. *ICH E20: Adaptive Designs for Clinical Trials.* Draft guideline. 2025.
- U.S. Food and Drug Administration. *Adaptive Design Clinical Trials for Drugs and Biologics: Guidance for Industry.* 2019.
- U.S. Food and Drug Administration. *Adaptive Designs for Medical Device Clinical Studies: Guidance for Industry and Food and Drug Administration Staff.* 2016.
- U.S. Food and Drug Administration. *Interacting with the FDA on Complex Innovative Trial Designs for Drugs and Biological Products: Guidance for Industry.* 2020.
