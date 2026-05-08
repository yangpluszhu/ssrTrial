\name{ssr_report}
\alias{ssr_report}
\title{Generate a Sample Size Re-estimation Report}
\description{
  Produces a formatted analysis report from an \code{"ssr_result"} object.
  Supports plain text output (to the console or a file) and HTML output
  (to a file). The report includes design parameters, interim estimates,
  conditional power, recommended adjustments, and any warnings.
}
\usage{
ssr_report(result, format = "text", file = NULL,
           title = "Sample Size Re-estimation Report",
           include_details = TRUE)
}
\arguments{
  \item{result}{An \code{"ssr_result"} object.}

  \item{format}{Character. Output format: \code{"text"} (plain text, default)
    or \code{"html"}.}

  \item{file}{Character or \code{NULL}. File path for the output. If
    \code{NULL}, the report is printed to the console.}

  \item{title}{Character. Report title. Default
    \code{"Sample Size Re-estimation Report"}.}

  \item{include_details}{Logical. Whether to include detailed parameter tables
    and the audit trail. Default \code{TRUE}.}}
}
\details{
  \strong{Text format} produces a structured report with sections:
  \enumerate{
    \item Basic information (endpoint type, hypothesis, method, timestamp)
    \item Original design parameters
    \item Interim data summary
    \item Nuisance parameter estimates
    \item Conditional power (if available)
    \item Recommended adjustments (sample size, events, exposure)
    \item Decision and warnings
    \item Audit trail (when \code{include_details = TRUE})
  }

  \strong{HTML format} produces a styled HTML document with tables and
  color-coded warnings, suitable for sharing or archiving.
}
\value{
  Called for its side effect (printing or writing the report). Returns
  \code{invisible(result)}.
}
\examples{
design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
result <- ssr_blinded_continuous(design, sigma_interim = 15)

# Output to console
ssr_report(result)

# Save as HTML file
\dontrun{
ssr_report(result, format = "html", file = "ssr_report.html")
}

# Save as text file
\dontrun{
ssr_report(result, format = "text", file = "ssr_report.txt")
}
}
\seealso{
  \code{\link{ssr_result-class}} for the result object structure,
  \code{\link{plot.ssr_result}} for graphical output.
}
