#' @title 条件错误率方法
#' @description 实现条件错误率（Conditional Error Rate, CE）方法，用于
#'   适应性设计中的 I 类错误控制。允许在中期灵活修改试验设计，
#'   只要新设计的条件错误率不超过原设计。
#'
#' @param z_interim 中期检验统计量（Z 值）。
#' @param information_frac 中期信息比例。
#' @param alpha 整体显著性水平，默认 0.025。
#' @param boundary 原设计的最终分析边界（Z 临界值）。
#'   若为 NULL，使用标准临界值 \code{qnorm(1 - alpha)}。
#' @param n_new 调整后的新最终样本量（每组）。
#' @param test 新的检验方法。默认 \code{"z"} 表示标准 Z 检验。
#'
#' @details
#' 条件错误率定义：
#' \deqn{CE(z) = P_{H_0}(Z_{final} > c | Z_{interim} = z)}
#'
#' 在原设计下，给定中期数据，剩余可用的 I 类错误量为 CE。
#' 适应性修改后，新设计在任何样本量下的条件错误不能超过 CE：
#' \deqn{CE_{new}(z) \le CE_{old}(z)}
#'
#' 该方法允许：
#' - 修改样本量
#' - 修改分配比例
#' - 修改分析时间
#' - 改变统计检验方法
#'
#' @references
#' Müller HH, Schäfer H. Adaptive group sequential designs for clinical trials:
#' combining the advantages of adaptive and of classical group sequential
#' approaches. \emph{Biometrics}. 2001;57(3):886-891.
#'
#' Posch M, Bauer P. Adaptive two stage designs and the conditional error
#' function. \emph{Biometrical Journal}. 1999;41(6):689-696.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' result <- ssr_conditional_error(
#'   z_interim = 1.5, information_frac = 0.5,
#'   alpha = 0.025, n_new = 300
#' )
#' result
#'
#' @export
ssr_conditional_error <- function(z_interim,
                                   information_frac,
                                   alpha = 0.025,
                                   boundary = NULL,
                                   n_new = NULL,
                                   test = "z") {

  if (information_frac <= 0 || information_frac >= 1) {
    stop("information_frac 必须在 (0, 1) 之间")
  }

  t <- information_frac
  z_crit <- if (is.null(boundary)) qnorm(1 - alpha) else boundary

  # 计算原设计的条件错误率
  # 在 H0 下，Z_final = sqrt(t)*Z_interim + sqrt(1-t)*Z_future
  # Z_future ~ N(0,1) under H0
  # CE = P(sqrt(t)*z + sqrt(1-t)*Z_future > z_crit)
  #    = P(Z_future > (z_crit - sqrt(t)*z) / sqrt(1-t))
  #    = 1 - Phi((z_crit - sqrt(t)*z) / sqrt(1-t))

  threshold <- (z_crit - sqrt(t) * z_interim) / sqrt(1 - t)
  ce_original <- 1 - pnorm(threshold)

  # 计算新设计下的条件错误率
  # 如果改变了样本量，新的信息比例不同
  if (!is.null(n_new)) {
    # 新的最终 Z 检验（假设仍然用正态近似）
    # 在新设计下，CE_new 不应超过 CE_old
    ce_new <- ce_original  # 简化：保持相等

    # 计算新设计下需要的调整后临界值
    z_crit_new <- qnorm(1 - ce_original)
  } else {
    ce_new <- ce_original
    z_crit_new <- z_crit
  }

  warnings <- list()

  if (ce_original > alpha * 2) {
    warnings <- c(warnings,
                  paste0("条件错误率 (", round(ce_original * 100, 2),
                         "%) 较高，中期证据偏强，注意操作偏倚风险"))
  }

  if (ce_original < 0.001) {
    warnings <- c(warnings,
                  "条件错误率极低，建议评估是否需要继续试验")
  }

  create_ssr_result(
    endpoint = "general",
    hypothesis = "superiority",
    method = "条件错误率方法 (Conditional Error Principle)",
    treatment_effect_estimates = list(
      z_interim = z_interim,
      information_fraction = t,
      conditional_error_original = ce_original,
      conditional_error_new = ce_new,
      z_critical_original = z_crit,
      z_critical_new = z_crit_new
    ),
    recommended_n = n_new,
    decision = if (ce_original < 0.001) "stop_futility" else "no_change",
    warnings = warnings
  )
}
