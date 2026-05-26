#' @title 二分类终点试验设计
#' @description 创建二分类终点（如应答率、缓解率、治愈率等）临床试验的
#'   样本量设计对象。
#'
#' @param p_control 对照组预期事件率，取值 (0, 1)。
#' @param p_treatment 试验组预期事件率，取值 (0, 1)。
#' @param effect_scale 效应量尺度：\code{"risk_difference"}（风险差，默认）、
#'   \code{"risk_ratio"}（风险比）、\code{"odds_ratio"}（优势比）。
#' @param alpha 显著性水平，默认 0.025。
#' @param power 把握度，默认 0.9。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param allocation 分配比例，默认 c(1, 1)。
#' @param hypothesis 假设类型：\code{"superiority"}、\code{"noninferiority"}、\code{"equivalence"}。
#' @param margin 非劣效或等效界值。
#' @param dropout_rate 预期脱落率，默认 0。
#' @param n_max 每组最大样本量，默认 NULL。
#'
#' @details
#' 风险差尺度下两组比例比较的样本量公式：
#' \deqn{n = \frac{[z_{\alpha}\sqrt{2\bar{p}(1-\bar{p})} +
#'   z_{\beta}\sqrt{p_T(1-p_T)+p_C(1-p_C)}]^2}{(p_T - p_C)^2}}
#'
#' 当使用风险比或优势比尺度时，内部将转换为对应的风险差进行计算。
#'
#' @references
#' Fleiss JL, Levin B, Paik MC. \emph{Statistical Methods for Rates and Proportions}.
#' 3rd ed. Hoboken, NJ: Wiley; 2003.
#'
#' Farrington CP, Manning G. Test statistics and sample size formulae for
#' comparative binomial trials with null hypothesis of non-zero risk difference
#' or non-unity relative risk. \emph{Stat Med}. 1990;9(12):1447-1454.
#'
#' @return \code{ssr_design} 对象，包含设计参数和计算结果。
#'
#' @examples
#' # 优效性：对照组治愈率70\%，试验组82\%
#' design <- ssr_design_binary(
#'   p_control = 0.70, p_treatment = 0.82,
#'   power = 0.9
#' )
#' design
#'
#' # 非劣效：界值为-0.10（风险差尺度）
#' design_ni <- ssr_design_binary(
#'   p_control = 0.70, p_treatment = 0.68,
#'   hypothesis = "noninferiority",
#'   margin = 0.10, two.sided = FALSE
#' )
#'
#' @export
ssr_design_binary <- function(p_control,
                               p_treatment,
                               effect_scale = "risk_difference",
                               alpha = 0.025,
                               power = 0.9,
                               two.sided = TRUE,
                               allocation = c(1, 1),
                               hypothesis = "superiority",
                               margin = NULL,
                               dropout_rate = 0,
                               n_max = NULL) {

  validate_probability(p_control, "p_control（对照组事件率）")
  validate_probability(p_treatment, "p_treatment（试验组事件率）")
  validate_probability(1 - alpha, "1 - alpha")
  validate_probability(power, "power")
  if (dropout_rate < 0 || dropout_rate >= 1) stop("dropout_rate 必须在 [0, 1) 之间")
  validate_hypothesis(hypothesis)

  valid_scales <- c("risk_difference", "risk_ratio", "odds_ratio")
  if (!effect_scale %in% valid_scales) {
    stop(paste0("effect_scale 必须是: ", paste(valid_scales, collapse = ", ")))
  }

  # 根据效应尺度计算
  if (hypothesis == "superiority") {
    n_per_group <- n_binary_formula(
      p_t = p_treatment, p_c = p_control,
      alpha = alpha, power = power, two.sided = two.sided,
      allocation = allocation
    )
  } else if (hypothesis == "noninferiority") {
    if (is.null(margin) || margin <= 0) stop("非劣效检验需要指定正值 margin")
    # NI: H0: p_T - p_C <= -margin vs H1: p_T - p_C > -margin
    p_t_ni <- p_control - margin  # under H0 for sample size
    delta_ni <- (p_treatment - p_control) + margin
    za <- z_alpha(alpha, two.sided = FALSE)
    zb <- z_power(power)
    r1 <- allocation[1] / sum(allocation)
    r2 <- allocation[2] / sum(allocation)
    pbar <- (p_treatment + p_control) / 2
    n_per_group <- ceiling(
      (za * sqrt(pbar * (1 - pbar) * (1/r1 + 1/r2)) +
         zb * sqrt(p_treatment * (1 - p_treatment) / r1 +
                     p_control * (1 - p_control) / r2))^2 / delta_ni^2
    )
    two.sided <- FALSE
  } else if (hypothesis == "equivalence") {
    if (is.null(margin) || margin <= 0) stop("等效性检验需要指定正值 margin")
    delta_eq <- margin - abs(p_treatment - p_control)
    if (delta_eq <= 0) stop("等效性检验中 margin 必须大于 |p_T - p_C|")
    za <- z_alpha(alpha, two.sided = TRUE)
    zb <- z_power(power)
    n_per_group <- ceiling(
      2 * (za + zb)^2 * ((p_treatment * (1 - p_treatment) +
                            p_control * (1 - p_control)) / 2) / delta_eq^2
    )
  }

  n_randomized <- if (dropout_rate > 0) ceiling(n_per_group / (1 - dropout_rate)) else n_per_group
  n_total <- n_randomized * length(allocation)

  # 计算效应量
  rd <- p_treatment - p_control
  rr <- p_treatment / p_control
  or_val <- (p_treatment / (1 - p_treatment)) / (p_control / (1 - p_control))

  design <- structure(
    list(
      endpoint = "binary",
      hypothesis = hypothesis,
      p_control = p_control,
      p_treatment = p_treatment,
      effect_scale = effect_scale,
      risk_difference = rd,
      risk_ratio = rr,
      odds_ratio = or_val,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      margin = margin,
      dropout_rate = dropout_rate,
      n_per_group = n_per_group,
      n_per_group_randomized = n_randomized,
      n_total = n_total,
      n_max = n_max
    ),
    class = c("ssr_design_binary", "ssr_design")
  )

  design
}
