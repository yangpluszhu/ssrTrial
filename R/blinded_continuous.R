#' @title 连续型终点盲态方差再估计
#' @description 在不揭盲的情况下，利用中期合并数据更新方差估计，重新计算所需样本量。
#'   这是确证性试验中最常用且监管接受度较高的样本量再估计方法。
#'
#' @param design 由 \code{ssr_design_continuous()} 创建的设计对象。
#' @param sigma_interim 中期盲态估计的总体标准差。
#' @param n_interim 中期已入组的总样本量（两组合计）。默认使用设计样本量的50\%。
#' @param delta_alternative 备择假设下的预期均值差。若为 NULL，使用设计中的 delta。
#'   通常不建议在盲态SSR中修改此值。
#' @param n_max 每组最大允许样本量。若为 NULL，使用设计中的 n_max。
#' @param method 调整方法：\code{"variance_ratio"}（方差比例法，默认）。
#'
#' @details
#' 盲态方差再估计的核心公式：
#' \deqn{N_{new} = N_{old} \times \frac{\hat{\sigma}^2_{interim}}{\sigma^2_{design}}}
#'
#' 此方法不使用组间均值差信息，通常不显著影响 I 类错误率。
#' 但如果治疗效应本身会影响方差，完全盲态估计可能有轻微偏差。
#'
#' @references
#' Friede T, Kieser M. Sample size recalculation in internal pilot study
#' designs: a review. \emph{Biometrical Journal}. 2006;48(4):537-555.
#'
#' @return \code{ssr_result} 对象，包含以下主要结果：
#' \describe{
#'   \item{recommended_n}{推荐每组样本量}
#'   \item{nuisance_estimates}{方差估计信息}
#'   \item{decision}{决策：\code{"increase"}、\code{"no_change"}、\code{"stop_futility"}}
#' }
#'
#' @examples
#' design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#'
#' # 中期发现实际标准差为15
#' result <- ssr_blinded_continuous(design, sigma_interim = 15)
#' result
#'
#' @export
ssr_blinded_continuous <- function(design,
                                    sigma_interim,
                                    n_interim = NULL,
                                    delta_alternative = NULL,
                                    n_max = NULL,
                                    method = "variance_ratio") {

  if (!inherits(design, "ssr_design_continuous")) {
    stop("design 必须是由 ssr_design_continuous() 创建的设计对象")
  }
  validate_positive(sigma_interim, "sigma_interim（中期标准差估计）")

  if (is.null(n_max)) n_max <- design$n_max
  if (is.null(delta_alternative)) delta_alternative <- design$delta

  # 记录原始设计参数
  sigma_design <- design$sigma
  n_old <- design$n_per_group

  # 方差比例调整
  variance_ratio <- (sigma_interim / sigma_design)^2
  n_new <- ceiling(n_old * variance_ratio)

  # 决策逻辑
  decision <- "no_change"
  warnings <- list()

  if (n_new > n_old) {
    decision <- "increase"
    if (!is.null(n_max) && n_new > n_max) {
      n_new <- n_max
      warnings <- c(warnings,
                    paste0("调整后样本量 (", ceiling(n_old * variance_ratio),
                           ") 超过最大值，已限制为 ", n_max))
    }
  }

  if (variance_ratio > 2) {
    warnings <- c(warnings,
                  paste0("方差膨胀因子 = ", round(variance_ratio, 2),
                         "，建议检查数据质量和终点定义"))
  }

  if (!is.null(n_interim) && n_interim < 30) {
    warnings <- c(warnings,
                  "中期样本量较少，方差估计可能不稳定")
  }

  create_ssr_result(
    endpoint = "continuous",
    hypothesis = design$hypothesis,
    method = "盲态方差再估计 (Blinded Variance Re-estimation)",
    design_original = list(
      n_per_group = n_old,
      sigma_design = sigma_design,
      delta = delta_alternative
    ),
    interim_summary = list(
      n_interim_total = n_interim %||% NA,
      sigma_interim = sigma_interim
    ),
    nuisance_estimates = list(
      sigma_hat = sigma_interim,
      variance_ratio = variance_ratio,
      sigma_inflation = sigma_interim / sigma_design
    ),
    recommended_n = n_new,
    decision = decision,
    warnings = warnings
  )
}
