# ============================================================================
# 统计工具函数
# ============================================================================

#' 计算双侧或单侧 alpha 对应的 Z 临界值
#' @param alpha 显著性水平，默认 0.05
#' @param two.sided 逻辑值，是否双侧检验，默认 TRUE
#' @return Z 临界值
#' @importFrom stats qnorm pnorm pchisq qchisq rnorm rbinom sd coef vcov wilcox.test
#' @importFrom utils packageVersion
#' @keywords internal
z_alpha <- function(alpha = 0.05, two.sided = TRUE) {
  if (alpha <= 0 || alpha >= 1) stop("alpha 必须在 (0, 1) 之间")
  if (two.sided) qnorm(1 - alpha / 2) else qnorm(1 - alpha)
}

#' 计算给定把握度对应的 Z 值
#' @param power 把握度，默认 0.8
#' @return Z 值
#' @keywords internal
z_power <- function(power = 0.8) {
  if (power <= 0 || power >= 1) stop("power 必须在 (0, 1) 之间")
  qnorm(power)
}

#' 计算两组等比例分配下连续终点的每组样本量
#' @param delta 预期均值差
#' @param sigma 标准差
#' @param alpha 显著性水平
#' @param power 把握度
#' @param two.sided 是否双侧检验
#' @param allocation 分配比例向量，默认 c(1,1)
#' @return 每组样本量（向上取整）
#' @keywords internal
n_continuous_formula <- function(delta, sigma, alpha = 0.05,
                                  power = 0.8, two.sided = TRUE,
                                  allocation = c(1, 1)) {
  if (delta <= 0) stop("delta（预期治疗差异）必须为正数")
  if (sigma <= 0) stop("sigma（标准差）必须为正数")

  za <- z_alpha(alpha, two.sided)
  zb <- z_power(power)

  r1 <- allocation[1] / sum(allocation)
  r2 <- allocation[2] / sum(allocation)

  n <- (sigma^2 / delta^2) * (za + zb)^2 * (1 / r1 + 1 / r2)
  ceiling(n)
}

#' 计算两组比例比较的样本量（风险差尺度）
#' @param p_t 试验组事件率
#' @param p_c 对照组事件率
#' @param alpha 显著性水平
#' @param power 把握度
#' @param two.sided 是否双侧
#' @param allocation 分配比例
#' @return 每组样本量
#' @keywords internal
n_binary_formula <- function(p_t, p_c, alpha = 0.05, power = 0.8,
                              two.sided = TRUE, allocation = c(1, 1)) {
  za <- z_alpha(alpha, two.sided)
  zb <- z_power(power)

  r1 <- allocation[1] / sum(allocation)
  r2 <- allocation[2] / sum(allocation)

  pbar <- r1 * p_t + r2 * p_c

  num <- (za * sqrt(pbar * (1 - pbar) * (1 / r1 + 1 / r2)) +
            zb * sqrt(p_t * (1 - p_t) / r1 + p_c * (1 - p_c) / r2))^2
  den <- (p_t - p_c)^2

  if (den == 0) stop("试验组和对照组事件率相同，无法计算样本量")
  ceiling(num / den)
}

#' 计算 log-rank 检验下所需的总事件数
#' @param hr 风险比（hazard ratio）
#' @param alpha 显著性水平
#' @param power 把握度
#' @param two.sided 是否双侧
#' @param allocation 分配比例
#' @return 所需总事件数
#' @keywords internal
events_survival_formula <- function(hr, alpha = 0.05, power = 0.8,
                                     two.sided = TRUE, allocation = c(1, 1)) {
  if (hr <= 0) stop("hr（风险比）必须为正数")
  if (hr == 1) stop("hr=1 时无法计算事件数")

  za <- z_alpha(alpha, two.sided)
  zb <- z_power(power)

  r1 <- allocation[1] / sum(allocation)
  r2 <- allocation[2] / sum(allocation)

  d <- (za + zb)^2 / ((log(hr))^2 * r1 * r2)
  ceiling(d)
}

#' 计算 Poisson 模型下所需每组暴露人年
#' @param lambda_t 试验组事件率
#' @param lambda_c 对照组事件率
#' @param alpha 显著性水平
#' @param power 把握度
#' @param two.sided 是否双侧
#' @return 每组所需暴露人年
#' @keywords internal
exposure_count_formula <- function(lambda_t, lambda_c, alpha = 0.05,
                                    power = 0.8, two.sided = TRUE) {
  if (lambda_t <= 0 || lambda_c <= 0) stop("事件率必须为正数")

  za <- z_alpha(alpha, two.sided)
  zb <- z_power(power)

  rr <- lambda_t / lambda_c
  if (rr == 1) stop("两组事件率相同，无法计算暴露人年")

  exposure <- (za + zb)^2 * (1 / lambda_t + 1 / lambda_c) / (log(rr))^2
  ceiling(exposure)
}

#' 计算 Wilcoxon 概率优势（概率优越性）
#' @param prob_t 试验组各等级概率向量
#' @param prob_c 对照组各等级概率向量
#' @return 概率优越性值 P(Y_T < Y_C) + 0.5*P(Y_T = Y_C)
#' @keywords internal
prob_superiority_calc <- function(prob_t, prob_c) {
  if (length(prob_t) != length(prob_c)) stop("两组概率向量长度必须相同")
  if (abs(sum(prob_t) - 1) > 1e-6 || abs(sum(prob_c) - 1) > 1e-6) {
    stop("概率向量之和必须为 1")
  }

  k <- length(prob_t)
  ps <- 0
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i < j) ps <- ps + prob_t[i] * prob_c[j]
      if (i == j) ps <- ps + 0.5 * prob_t[i] * prob_c[j]
    }
  }
  ps
}

# ============================================================================
# 输入验证工具
# ============================================================================

#' 验证参数为正数
#' @keywords internal
validate_positive <- function(x, name) {
  if (is.null(x) || length(x) != 1 || !is.numeric(x) || x <= 0) {
    stop(paste0(name, " 必须是正数"))
  }
}

#' 验证参数在 (0,1) 之间
#' @keywords internal
validate_probability <- function(x, name) {
  if (is.null(x) || length(x) != 1 || !is.numeric(x) || x <= 0 || x >= 1) {
    stop(paste0(name, " 必须在 (0, 1) 之间"))
  }
}

#' 验证假设类型
#' @keywords internal
validate_hypothesis <- function(hypothesis) {
  valid <- c("superiority", "noninferiority", "equivalence")
  if (!hypothesis %in% valid) {
    stop(paste0("hypothesis 必须是以下之一: ", paste(valid, collapse = ", ")))
  }
}

#' 验证终点类型
#' @keywords internal
validate_endpoint <- function(endpoint) {
  valid <- c("continuous", "binary", "survival", "count", "ordinal", "longitudinal")
  if (!endpoint %in% valid) {
    stop(paste0("endpoint 必须是以下之一: ", paste(valid, collapse = ", ")))
  }
}

# ============================================================================
# 格式化工具
# ============================================================================

#' 格式化决策结果
#' @keywords internal
format_decision <- function(decision) {
  decision_labels <- list(
    "increase" = "增加样本量",
    "no_change" = "维持原样本量",
    "stop_futility" = "无效停止",
    "early_success" = "提前成功",
    "increase_events" = "增加目标事件数",
    "increase_exposure" = "增加暴露人年",
    "extend_followup" = "延长随访时间"
  )
  if (decision %in% names(decision_labels)) {
    return(decision_labels[[decision]])
  }
  decision
}

#' 生成时间戳
#' @keywords internal
timestamp_now <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
}
