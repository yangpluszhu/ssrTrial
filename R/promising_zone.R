#' @title Promising Zone 样本量调整
#' @description 基于 Promising Zone（有希望区域）设计的样本量调整方法。
#'   根据中期条件把握度将结果划分为不同区域，并做出相应决策。
#'
#' @param cp 条件把握度值，或由 \code{ssr_conditional_power()} 返回的结果对象。
#' @param n_plan 原计划每组最终样本量。
#' @param n_max 每组最大允许样本量。
#' @param lower 下界条件把握度，低于此值判定为"无望"。默认 0.20。
#' @param upper 上界条件把握度，高于此值判定为"有利"。默认 0.80。
#' @param rule 增加样本量的规则：
#'   \describe{
#'     \item{"increase_to_max"}{直接增加到最大样本量}
#'     \item{"increase_to_restore_power"}{增加到恢复目标把握度}
#'     \item{"increase_to_target_cp"}{增加到目标条件把握度}
#'   }
#' @param target_power 目标把握度（当 rule="increase_to_restore_power" 时）。
#' @param target_cp 目标条件把握度（当 rule="increase_to_target_cp" 时）。
#' @param z_interim 中期Z统计量。
#' @param information_frac 中期信息比例。
#' @param alpha 显著性水平。
#' @param two.sided 是否双侧。
#'
#' @details
#' Promising zone 的区域划分：
#' \tabular{lll}{
#'   区域 \tab 条件把握度 \tab 决策\cr
#'   无望区 (Futility) \tab CP < L \tab 停止或不增加样本量\cr
#'   有希望区 (Promising) \tab L <= CP < U \tab 增加样本量\cr
#'   有利区 (Favorable) \tab CP >= U \tab 维持原样本量\cr
#' }
#'
#' 该方法必须配合适当的 I 类错误控制方法使用，例如：
#' - 组合检验 (inverse normal combination test)
#' - 条件错误率方法
#' - 或通过充分模拟校准临界值
#'
#' @references
#' Mehta CR, Pocock SJ. Adaptive increase in sample size when interim results
#' are promising: a practical guide with examples. \emph{Stat Med}.
#' 2011;30(28):3267-3284.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' # 直接基于条件把握度值
#' result <- ssr_promising_zone(
#'   cp = 0.45, n_plan = 200, n_max = 350,
#'   lower = 0.20, upper = 0.80
#' )
#' result
#'
#' # 结合条件把握度计算
#' cp_result <- ssr_conditional_power(
#'   endpoint = "continuous",
#'   z_interim = 1.5, information_frac = 0.5,
#'   n_final = 200, n_interim = 100,
#'   delta_future = 5, sigma = 12
#' )
#' result2 <- ssr_promising_zone(
#'   cp = cp_result, n_plan = 200, n_max = 350
#' )
#' result2
#'
#' @export
ssr_promising_zone <- function(cp,
                                n_plan,
                                n_max,
                                lower = 0.20,
                                upper = 0.80,
                                rule = "increase_to_max",
                                target_power = 0.9,
                                target_cp = 0.8,
                                z_interim = NULL,
                                information_frac = NULL,
                                alpha = 0.025,
                                two.sided = TRUE) {

  # 提取条件把握度值
  if (inherits(cp, "ssr_result")) {
    cp_val <- cp$conditional_power$cp
    if (is.null(z_interim)) z_interim <- cp$conditional_power$z_interim
    if (is.null(information_frac)) information_frac <- cp$conditional_power$information_fraction
  } else if (is.numeric(cp)) {
    cp_val <- cp
  } else {
    stop("cp 必须是数值或 ssr_result 对象")
  }

  if (cp_val < 0 || cp_val > 1) stop("条件把握度必须在 [0, 1] 之间")
  if (lower >= upper) stop("下界必须小于上界")
  validate_positive(n_plan, "n_plan")
  validate_positive(n_max, "n_max")
  if (n_max < n_plan) stop("n_max 必须大于 n_plan")

  # 决策逻辑
  if (cp_val < lower) {
    decision <- "stop_futility"
    n_new <- n_plan
    zone <- "无望区 (Futility Zone)"

  } else if (cp_val < upper) {
    decision <- "increase"
    zone <- "有希望区 (Promising Zone)"

    if (rule == "increase_to_max") {
      n_new <- n_max
    } else if (rule == "increase_to_restore_power") {
      # 估算恢复目标把握度所需样本量
      if (!is.null(z_interim) && !is.null(information_frac)) {
        za <- z_alpha(alpha, two.sided)
        # 简化：线性搜索
        for (n_cand in seq(n_plan, n_max, by = 10)) {
          t_new <- (n_plan * information_frac / 2) / (n_cand)
          threshold <- (za - sqrt(t_new) * z_interim) / sqrt(1 - t_new)
          cp_cand <- 1 - pnorm(threshold)
          if (cp_cand >= target_power) {
            n_new <- n_cand
            break
          }
        }
        if (!exists("n_new")) n_new <- n_max
      } else {
        n_new <- n_max
      }
    } else if (rule == "increase_to_target_cp") {
      n_new <- n_max  # 简化处理
    }

  } else {
    decision <- "no_change"
    n_new <- n_plan
    zone <- "有利区 (Favorable Zone)"
  }

  warnings <- list(
    "注意：Promising Zone 方法需要配合组合检验或条件错误率方法控制 I 类错误"
  )

  if (decision == "stop_futility" && cp_val > 0.1) {
    warnings <- c(warnings,
                  paste0("条件把握度为 ", round(cp_val * 100, 1),
                         "%，虽低于下界但并非极低，请谨慎决策"))
  }

  create_ssr_result(
    endpoint = "general",
    hypothesis = "superiority",
    method = "Promising Zone 设计",
    conditional_power = list(
      cp = cp_val,
      zone = zone,
      lower_bound = lower,
      upper_bound = upper
    ),
    recommended_n = n_new,
    design_original = list(
      n_plan = n_plan,
      n_max = n_max
    ),
    decision = decision,
    warnings = warnings
  )
}
