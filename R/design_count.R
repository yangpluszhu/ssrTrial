#' @title 计数型终点试验设计
#' @description 创建计数型终点（如COPD急性加重次数、癫痫发作次数、偏头痛天数等）
#'   临床试验的设计对象。
#'
#' @param lambda_control 对照组事件发生率（每人年事件数）。
#' @param lambda_treatment 试验组事件发生率（每人年事件数）。
#' @param rate_ratio 预期率比。若提供，则由 lambda_control 和 rate_ratio 计算 lambda_treatment。
#' @param model 统计模型：\code{"poisson"}（默认）、\code{"negative_binomial"}。
#' @param dispersion 负二项模型的过度离散参数（theta）。仅当 model="negative_binomial" 时使用。
#'   theta 越小，过度离散越严重。
#' @param exposure_per_subject 每例预期暴露时间（年），默认 1。
#' @param alpha 显著性水平，默认 0.025。
#' @param power 把握度，默认 0.9。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param allocation 分配比例，默认 c(1, 1)。
#' @param hypothesis 假设类型。
#' @param margin 非劣效界值（率比尺度）。
#' @param dropout_rate 脱落率，默认 0。
#' @param n_max 最大样本量，默认 NULL。
#'
#' @details
#' Poisson 模型下每组所需暴露人年：
#' \deqn{T_{per group} = \frac{(z_\alpha + z_\beta)^2 (1/\lambda_T + 1/\lambda_C)}
#'   {(\log RR)^2}}
#'
#' 负二项模型需要考虑过度离散：
#' \deqn{T_{per group} = T_{Poisson} \times (1 + \lambda / \theta)}
#' 其中 theta 为负二项的 size 参数。
#'
#' @references
#' Zhu H, Lakkis H. Sample size calculation for comparing two negative binomial
#' rates. \emph{Stat Med}. 2014;33(3):376-387.
#'
#' @return \code{ssr_design} 对象。
#'
#' @examples
#' # Poisson 模型：对照组1.2次/年，试验组0.8次/年
#' design1 <- ssr_design_count(
#'   lambda_control = 1.2, lambda_treatment = 0.8,
#'   power = 0.9
#' )
#' design1
#'
#' # 负二项模型：考虑过度离散
#' design2 <- ssr_design_count(
#'   lambda_control = 1.2, lambda_treatment = 0.8,
#'   model = "negative_binomial", dispersion = 1.5,
#'   power = 0.9
#' )
#'
#' @export
ssr_design_count <- function(lambda_control,
                              lambda_treatment = NULL,
                              rate_ratio = NULL,
                              model = "poisson",
                              dispersion = NULL,
                              exposure_per_subject = 1,
                              alpha = 0.025,
                              power = 0.9,
                              two.sided = TRUE,
                              allocation = c(1, 1),
                              hypothesis = "superiority",
                              margin = NULL,
                              dropout_rate = 0,
                              n_max = NULL) {

  validate_positive(lambda_control, "lambda_control（对照组事件率）")

  if (is.null(lambda_treatment) && !is.null(rate_ratio)) {
    lambda_treatment <- lambda_control * rate_ratio
  }
  validate_positive(lambda_treatment, "lambda_treatment（试验组事件率）")

  valid_models <- c("poisson", "negative_binomial")
  if (!model %in% valid_models) stop(paste0("model 必须是: ", paste(valid_models, collapse = ", ")))

  if (model == "negative_binomial" && is.null(dispersion)) {
    stop("负二项模型需要指定 dispersion (theta) 参数")
  }

  rr <- lambda_treatment / lambda_control

  # Poisson 模型下计算暴露人年
  exposure_per_group <- exposure_count_formula(
    lambda_t = lambda_treatment, lambda_c = lambda_control,
    alpha = alpha, power = power, two.sided = two.sided
  )

  # 负二项校正
  if (model == "negative_binomial") {
    lambda_overall <- (lambda_treatment + lambda_control) / 2
    inflation_factor <- 1 + lambda_overall / dispersion
    exposure_per_group <- ceiling(exposure_per_group * inflation_factor)
  }

  # 计算所需样本量
  n_per_group <- ceiling(exposure_per_group / exposure_per_subject)

  # 考虑脱落率
  n_randomized <- if (dropout_rate > 0) ceiling(n_per_group / (1 - dropout_rate)) else n_per_group

  design <- structure(
    list(
      endpoint = "count",
      hypothesis = hypothesis,
      lambda_control = lambda_control,
      lambda_treatment = lambda_treatment,
      rate_ratio = rr,
      model = model,
      dispersion = dispersion,
      exposure_per_subject = exposure_per_subject,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      margin = margin,
      dropout_rate = dropout_rate,
      exposure_per_group = exposure_per_group,
      n_per_group = n_per_group,
      n_per_group_randomized = n_randomized,
      n_total = n_randomized * 2,
      n_max = n_max
    ),
    class = c("ssr_design_count", "ssr_design")
  )

  design
}

#' @export
print.ssr_design_count <- function(x, ...) {
  cat("\n试验设计 (Trial Design) - 计数型终点\n")
  cat("--------------------------------------\n")
  cat(sprintf("  对照组事件率   : %.2f /人年\n", x$lambda_control))
  cat(sprintf("  试验组事件率   : %.2f /人年\n", x$lambda_treatment))
  cat(sprintf("  率比 (RR)      : %.3f\n", x$rate_ratio))
  cat(sprintf("  模型           : %s\n", x$model))
  if (!is.null(x$dispersion)) {
    cat(sprintf("  过度离散(theta) : %.2f\n", x$dispersion))
  }
  cat(sprintf("  每组暴露人年   : %.0f\n", x$exposure_per_group))
  cat(sprintf("  每组样本量     : %d\n", x$n_per_group))
  cat("\n")
  invisible(x)
}
