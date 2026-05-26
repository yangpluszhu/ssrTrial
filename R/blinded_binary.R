#' @title 二分类终点盲态总体事件率再估计
#' @description 在不揭盲的情况下，利用中期数据更新总体事件率估计，重新计算样本量。
#'   保留原设计风险差假设，仅更新二项方差部分。
#'
#' @param design 由 \code{ssr_design_binary()} 创建的设计对象。
#' @param p_overall_interim 中期盲态估计的总体事件率。
#' @param n_interim 中期已入组总样本量。
#' @param effect_scale 效应尺度：\code{"risk_difference"}、\code{"risk_ratio"}、\code{"odds_ratio"}。
#' @param n_max 每组最大样本量。默认使用设计中的 n_max。
#'
#' @details
#' 在 1:1 随机时，总体事件率为：
#' \deqn{\hat{p}_{overall} = (\hat{p}_T + \hat{p}_C) / 2}
#'
#' 保留原设计风险差 \eqn{\Delta_0}，反推两组事件率：
#' \deqn{\hat{p}_T = \hat{p}_{overall} + \Delta_0 / 2}
#' \deqn{\hat{p}_C = \hat{p}_{overall} - \Delta_0 / 2}
#'
#' 注意：该方法假设原设计风险差仍然成立，无法识别真实疗效变化。
#'
#' @references
#' Friede T, Kieser M. Sample size recalculation for binary data in internal
#' pilot study designs. \emph{Pharm Stat}. 2004;3(4):269-279.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' design <- ssr_design_binary(p_control = 0.70, p_treatment = 0.82, power = 0.9)
#'
#' # 中期总体事件率为 0.73
#' result <- ssr_blinded_binary(design, p_overall_interim = 0.73)
#' result
#'
#' @export
ssr_blinded_binary <- function(design,
                                p_overall_interim,
                                n_interim = NULL,
                                effect_scale = "risk_difference",
                                n_max = NULL) {

  if (!inherits(design, "ssr_design_binary")) {
    stop("design 必须是由 ssr_design_binary() 创建的设计对象")
  }
  validate_probability(p_overall_interim, "p_overall_interim")

  if (is.null(n_max)) n_max <- design$n_max

  rd_design <- design$risk_difference
  n_old <- design$n_per_group

  # 反推两组事件率
  p_t_new <- p_overall_interim + rd_design / 2
  p_c_new <- p_overall_interim - rd_design / 2

  warnings <- list()

  # 检查边界
  if (p_t_new >= 1 || p_t_new <= 0 || p_c_new >= 1 || p_c_new <= 0) {
    p_t_new <- min(max(p_t_new, 1e-6), 1 - 1e-6)
    p_c_new <- min(max(p_c_new, 1e-6), 1 - 1e-6)
    warnings <- c(warnings, "反推的事件率超出 [0,1]，已截断")
  }

  # 重新计算样本量
  n_new <- n_binary_formula(
    p_t = p_t_new, p_c = p_c_new,
    alpha = design$alpha, power = design$power,
    two.sided = design$two.sided,
    allocation = design$allocation
  )

  decision <- "no_change"
  if (n_new > n_old) {
    decision <- "increase"
    if (!is.null(n_max) && n_new > n_max) {
      n_new <- n_max
      warnings <- c(warnings,
                    paste0("调整后样本量超过最大值，已限制为 ", n_max))
    }
  }

  if (p_overall_interim < 0.05 || p_overall_interim > 0.95) {
    warnings <- c(warnings, "总体事件率接近 0 或 1，正态近似可能不稳定")
  }

  create_ssr_result(
    endpoint = "binary",
    hypothesis = design$hypothesis,
    method = "盲态总体事件率再估计 (Blinded Overall Rate Re-estimation)",
    design_original = list(
      n_per_group = n_old,
      p_control = design$p_control,
      p_treatment = design$p_treatment,
      risk_difference = rd_design
    ),
    interim_summary = list(
      n_interim_total = n_interim %||% NA,
      p_overall_hat = p_overall_interim
    ),
    nuisance_estimates = list(
      p_overall_hat = p_overall_interim,
      p_treatment_updated = p_t_new,
      p_control_updated = p_c_new
    ),
    recommended_n = n_new,
    decision = decision,
    warnings = warnings
  )
}
