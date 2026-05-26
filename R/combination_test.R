#' @title 组合检验法
#' @description 实现逆正态组合检验（Inverse Normal Combination Test）和
#'   Fisher 组合检验，用于适应性设计中控制 I 类错误率。
#'
#' @param p1 第一阶段（中期）的 p 值。
#' @param p2 第二阶段的 p 值。若为 NULL，仅计算基于第一阶段的组合统计量。
#' @param weights 组合权重向量 \code{c(w1, w2)}，默认等权 \code{c(sqrt(0.5), sqrt(0.5))}。
#' @param method 组合方法：\code{"inverse_normal"}（逆正态组合，默认）或
#'   \code{"fisher"}（Fisher 组合）。
#' @param alpha 显著性水平，默认 0.025（单侧）。
#' @param side 检验方向：\code{"one-sided"}（单侧，默认）或 \code{"two-sided"}（双侧）。
#'
#' @details
#' 逆正态组合检验统计量：
#' \deqn{Z_{comb} = w_1 \Phi^{-1}(1 - p_1) + w_2 \Phi^{-1}(1 - p_2)}
#'
#' 若 \eqn{Z_{comb} > z_{1-\alpha}}，则拒绝原假设。
#'
#' Fisher 组合检验统计量：
#' \deqn{T = -2 \log(p_1) - 2 \log(p_2)}
#' 在 \eqn{H_0} 下，\eqn{T} 服从 \eqn{\chi^2_4} 分布。
#'
#' 该方法的核心优势：即使在中期根据 \eqn{p_1} 或治疗效应调整了样本量，
#' 只要组合规则预先规定，仍可控制 I 类错误率。
#'
#' @references
#' Lehmacher W, Wassmer G. Adaptive sample size calculations in group sequential
#' trials. \emph{Biometrics}. 1999;55(4):1286-1290.
#'
#' Bauer P, Kohne K. Evaluation of experiments with adaptive interim analyses.
#' \emph{Biometrics}. 1994;50(4):1029-1041.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' # 逆正态组合检验
#' result <- ssr_combination_test(
#'   p1 = 0.08, p2 = 0.01,
#'   weights = c(sqrt(0.5), sqrt(0.5)),
#'   alpha = 0.025
#' )
#' result
#'
#' # Fisher 组合检验
#' result2 <- ssr_combination_test(
#'   p1 = 0.08, p2 = 0.01,
#'   method = "fisher",
#'   alpha = 0.025
#' )
#'
#' @export
ssr_combination_test <- function(p1,
                                  p2 = NULL,
                                  weights = c(sqrt(0.5), sqrt(0.5)),
                                  method = "inverse_normal",
                                  alpha = 0.025,
                                  side = "one-sided") {

  validate_probability(p1, "p1")
  if (p1 <= 0) p1 <- 1e-10
  if (!is.null(p2)) {
    validate_probability(p2, "p2")
    if (p2 <= 0) p2 <- 1e-10
  }

  valid_methods <- c("inverse_normal", "fisher")
  if (!method %in% valid_methods) stop(paste0("method 必须是: ", paste(valid_methods, collapse = ", ")))

  w1 <- weights[1]
  w2 <- weights[2]

  # 标准化权重
  w_sum <- sqrt(w1^2 + w2^2)
  w1 <- w1 / w_sum
  w2 <- w2 / w_sum

  if (method == "inverse_normal") {
    # 逆正态组合
    z1 <- qnorm(1 - p1)

    if (!is.null(p2)) {
      z2 <- qnorm(1 - p2)
      z_comb <- w1 * z1 + w2 * z2

      # 临界值
      z_crit <- qnorm(1 - alpha)

      reject <- z_comb > z_crit
      p_combined <- 1 - pnorm(z_comb)

      test_statistic <- z_comb
      critical_value <- z_crit
    } else {
      # 仅第一阶段
      z_comb <- w1 * z1
      test_statistic <- z_comb
      critical_value <- NULL
      reject <- FALSE
      p_combined <- NA
    }

    method_name <- "逆正态组合检验 (Inverse Normal Combination Test)"

  } else if (method == "fisher") {
    # Fisher 组合
    if (!is.null(p2)) {
      t_stat <- -2 * (log(p1) + log(p2))
      p_combined <- 1 - pchisq(t_stat, df = 4)
      reject <- p_combined < alpha
      test_statistic <- t_stat
      critical_value <- qchisq(1 - alpha, df = 4)
    } else {
      t_stat <- -2 * log(p1)
      test_statistic <- t_stat
      critical_value <- NULL
      reject <- FALSE
      p_combined <- NA
    }

    method_name <- "Fisher 组合检验 (Fisher Combination Test)"
  }

  create_ssr_result(
    endpoint = "general",
    hypothesis = "superiority",
    method = method_name,
    treatment_effect_estimates = list(
      p1 = p1,
      p2 = p2,
      test_statistic = test_statistic,
      critical_value = critical_value,
      p_combined = p_combined,
      reject_H0 = reject,
      weights = c(w1 = w1, w2 = w2)
    ),
    decision = if (reject) "early_success" else "no_change",
    warnings = if (is.null(p2)) list("仅提供第一阶段数据，无法做出最终判断") else list()
  )
}
