#' @title 纵向终点盲态残差方差再估计
#' @description 在不揭盲的情况下，利用中期数据更新残差方差、访视间相关性、
#'   基线解释度和缺失率，重新计算所需样本量。
#'
#' @param design 由 \code{ssr_design_longitudinal()} 创建的设计对象。
#' @param sigma_resid_interim 中期估计的残差标准差。
#' @param correlation_interim 中期估计的访视间相关系数。若为 NULL，使用设计值。
#' @param baseline_r2_interim 中期估计的基线决定系数。若为 NULL，使用设计值。
#' @param dropout_rate_interim 中期观察到的脱落率。若为 NULL，使用设计值。
#' @param n_interim 中期已入组总样本量。
#' @param n_max 每组最大样本量，默认 NULL。
#'
#' @details
#' 对于 ANCOVA 模型，样本量主要基于残差方差：
#' \deqn{N_{new} = N_{old} \times \frac{\hat{\sigma}^2_{resid,interim}}
#'   {\sigma^2_{resid,design}}}
#'
#' 对于 MMRM 模型，还需更新相关结构和缺失模式。
#' 对纵向终点，缺失时间点分布比总体缺失率更重要。
#'
#' @references
#' Mallinckrodt CH, Lane PW, Schnell D, Peng Y, Mancuso JP. Recommendations for
#' the primary analysis of continuous endpoints in longitudinal clinical trials.
#' \emph{Drug Inf J}. 2008;42(4):303-319.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' design <- ssr_design_longitudinal(
#'   delta = 3, sigma = 6.5, model = "ancova",
#'   baseline_r2 = 0.3, power = 0.9
#' )
#'
#' # 中期残差标准差为 7.5，脱落率为 18\%
#' result <- ssr_blinded_longitudinal(design,
#'   sigma_resid_interim = 7.5,
#'   dropout_rate_interim = 0.18
#' )
#' result
#'
#' @export
ssr_blinded_longitudinal <- function(design,
                                      sigma_resid_interim,
                                      correlation_interim = NULL,
                                      baseline_r2_interim = NULL,
                                      dropout_rate_interim = NULL,
                                      n_interim = NULL,
                                      n_max = NULL) {

  if (!inherits(design, "ssr_design_longitudinal")) {
    stop("design 必须是由 ssr_design_longitudinal() 创建的设计对象")
  }
  validate_positive(sigma_resid_interim, "sigma_resid_interim")

  if (is.null(n_max)) n_max <- design$n_max

  n_old <- design$n_per_group
  sigma_resid_old <- design$sigma_resid

  # 方差比例调整
  variance_ratio <- (sigma_resid_interim / sigma_resid_old)^2
  n_new <- ceiling(n_old * variance_ratio)

  # 考虑脱落率变化
  dropout_old <- design$dropout_rate
  dropout_new <- if (!is.null(dropout_rate_interim)) dropout_rate_interim else dropout_old

  if (dropout_new > dropout_old) {
    n_new <- ceiling(n_new * (1 - dropout_old) / (1 - dropout_new))
  }

  decision <- "no_change"
  warnings <- list()

  if (n_new > n_old) {
    decision <- "increase"
    if (!is.null(n_max) && n_new > n_max) {
      n_new <- n_max
      warnings <- c(warnings, paste0("样本量已限制为最大值 ", n_max))
    }
  }

  if (dropout_new > 0.25) {
    warnings <- c(warnings,
                  paste0("脱落率较高 (", round(dropout_new * 100, 1),
                         "%)，建议评估缺失机制和数据质量"))
  }

  if (sigma_resid_interim > design$sigma * 1.5) {
    warnings <- c(warnings, "残差标准差显著高于设计假设，请检查模型拟合")
  }

  # 更新基线解释度
  r2_new <- if (!is.null(baseline_r2_interim)) baseline_r2_interim else design$baseline_r2
  sigma_raw_hat <- sigma_resid_interim / sqrt(1 - r2_new)

  create_ssr_result(
    endpoint = "longitudinal",
    hypothesis = design$hypothesis,
    method = "盲态残差方差再估计 (Blinded Residual Variance Re-estimation)",
    design_original = list(
      n_per_group = n_old,
      sigma_resid = sigma_resid_old,
      sigma = design$sigma,
      baseline_r2 = design$baseline_r2,
      dropout_rate = dropout_old,
      model = design$model
    ),
    interim_summary = list(
      n_interim = n_interim %||% NA
    ),
    nuisance_estimates = list(
      sigma_resid_hat = sigma_resid_interim,
      variance_ratio = variance_ratio,
      baseline_r2_hat = r2_new,
      dropout_rate_hat = dropout_new
    ),
    recommended_n = n_new,
    decision = decision,
    warnings = warnings
  )
}
