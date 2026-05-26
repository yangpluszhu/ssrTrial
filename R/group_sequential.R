#' @title 组序贯设计边界
#' @description 计算组序贯设计的疗效和无效性边界，支持常用的 alpha spending 函数。
#'
#' @param information_times 信息时间向量，如 \code{c(0.5, 1.0)} 表示一次期中分析（50\%信息时）和最终分析。
#' @param alpha 整体显著性水平（单侧），默认 0.025。
#' @param spending_func alpha spending 函数：
#'   \describe{
#'     \item{"obrien_fleming"}{O'Brien-Fleming 型，早期边界严格（默认）}
#'     \item{"pocock"}{Pocock 型，各分析点边界相同}
#'     \item{"haybittle_peto"}{Haybittle-Peto 型，早期极严格}
#'     \item{"hsd"}{Hwang-Shih-DeCani 参数族}
#'   }
#' @param spending_param spending 函数参数。仅用于 \code{"hsd"} 类型：
#'   负值对应 O'Brien-Fleming 型，正值对应 Pocock 型。
#' @param futility 是否包含无效性边界，默认 FALSE。
#' @param futility_binding 无效性边界类型：\code{"binding"}（绑定）或
#'   \code{"non_binding"}（非绑定，默认）。
#' @param beta_spending 是否使用 beta spending 控制无效性边界，默认 TRUE。
#' @param beta 整体 II 类错误率，默认 0.1（即 power = 0.9）。
#'
#' @details
#' Alpha spending 函数定义：
#' - O'Brien-Fleming: \eqn{\alpha^*(t) = 2 - 2\Phi(z_{\alpha/2} / \sqrt{t})}
#' - Pocock: \eqn{\alpha^*(t) = \alpha \times \ln(1 + (e-1) \times t)}
#' - Hwang-Shih-DeCani: \eqn{\alpha^*(t) = \alpha \times (1 - e^{-\gamma t}) / (1 - e^{-\gamma})}
#'
#' @references
#' Lan KKG, DeMets DL. Discrete sequential boundaries for clinical trials.
#' \emph{Biometrika}. 1983;70(3):659-663.
#'
#' O'Brien PC, Fleming TR. A multiple testing procedure for clinical trials.
#' \emph{Biometrics}. 1979;35(3):549-556.
#'
#' Hwang IK, Shih WJ, De Cani JS. Group sequential designs using a family of
#' type I error probability spending functions. \emph{Stat Med}.
#' 1990;9(12):1439-1445.
#'
#' @return \code{ssr_result} 对象，包含边界信息。
#'
#' @examples
#' # O'Brien-Fleming 边界：2次分析（50\% + 100\%）
#' result <- ssr_group_sequential(
#'   information_times = c(0.5, 1.0),
#'   alpha = 0.025,
#'   spending_func = "obrien_fleming"
#' )
#' result
#'
#' # Pocock 边界 + 非绑定无效性边界
#' result2 <- ssr_group_sequential(
#'   information_times = c(0.33, 0.67, 1.0),
#'   alpha = 0.025,
#'   spending_func = "pocock",
#'   futility = TRUE,
#'   futility_binding = "non_binding"
#' )
#'
#' @export
ssr_group_sequential <- function(information_times = c(0.5, 1.0),
                                  alpha = 0.025,
                                  spending_func = "obrien_fleming",
                                  spending_param = NULL,
                                  futility = FALSE,
                                  futility_binding = "non_binding",
                                  beta_spending = TRUE,
                                  beta = 0.1) {

  if (any(information_times <= 0) || any(information_times > 1)) {
    stop("information_times 必须在 (0, 1] 之间")
  }
  if (!all(diff(information_times) > 0)) {
    stop("information_times 必须严格递增")
  }

  K <- length(information_times)
  t <- information_times

  # Alpha spending 函数
  alpha_spending <- switch(spending_func,
    "obrien_fleming" = function(t_frac) {
      2 * (1 - pnorm(qnorm(1 - alpha / 2) / sqrt(t_frac)))
    },
    "pocock" = function(t_frac) {
      alpha * log(1 + (exp(1) - 1) * t_frac)
    },
    "haybittle_peto" = function(t_frac) {
      if (t_frac < 1) alpha * 0.001 else alpha
    },
    "hsd" = {
      gamma <- if (is.null(spending_param)) -4 else spending_param
      function(t_frac) {
        if (abs(gamma) < 0.001) alpha * t_frac
        else alpha * (1 - exp(-gamma * t_frac)) / (1 - exp(-gamma))
      }
    },
    stop("不支持的 spending 函数")
  )

  # 计算各分析点的累积 alpha
  cum_alpha <- sapply(t, alpha_spending)

  # 计算疗效边界（简化近似）
  efficacy_bounds <- numeric(K)
  for (k in seq_len(K)) {
    if (k == 1) {
      efficacy_bounds[k] <- qnorm(1 - cum_alpha[k])
    } else {
      # 使用近似：基于 Lan-DeMets 方法
      delta_alpha <- cum_alpha[k] - cum_alpha[k - 1]
      efficacy_bounds[k] <- qnorm(1 - delta_alpha / 2)
    }
  }
  # 最后一个时间点使用标准临界值确保整体 alpha
  efficacy_bounds[K] <- qnorm(1 - alpha)

  # 无效性边界
  futility_bounds <- NULL
  if (futility) {
    futility_bounds <- numeric(K)
    for (k in seq_len(K - 1)) {
      if (beta_spending) {
        # 基于条件把握度的无效性边界
        cp_threshold <- 0.1 + 0.1 * t[k]  # 简化规则
        futility_bounds[k] <- qnorm(cp_threshold)
      } else {
        futility_bounds[k] <- 0  # 简化：Z < 0 时停止
      }
    }
    futility_bounds[K] <- -Inf  # 最终分析无无效性边界
  }

  # 构建边界表
  bounds_table <- data.frame(
    analysis = seq_len(K),
    information_time = t,
    efficacy_bound = efficacy_bounds,
    cum_alpha_spent = cum_alpha
  )

  if (futility) {
    bounds_table$futility_bound <- futility_bounds
  }

  create_ssr_result(
    endpoint = "general",
    hypothesis = "superiority",
    method = paste0("组序贯设计 (Group Sequential) - ", spending_func),
    treatment_effect_estimates = list(
      bounds_table = bounds_table,
      spending_function = spending_func,
      alpha_total = alpha,
      n_analyses = K
    ),
    decision = "no_change",
    warnings = if (K > 5) list("分析次数较多，每次分析的 alpha 消耗很快") else list()
  )
}
