#' @title 计数型终点盲态事件率和过度离散再估计
#' @description 在不揭盲的情况下，利用中期数据更新总体事件率、暴露人年和
#'   过度离散参数，重新计算所需暴露人年或样本量。
#'
#' @param design 由 \code{ssr_design_count()} 创建的设计对象。
#' @param total_events_interim 中期累计总事件数（两组合计）。
#' @param total_exposure_interim 中期累计总暴露人年（两组合计）。
#' @param dispersion_interim 中期估计的过度离散参数（theta）。
#'   仅用于负二项模型。若为 NULL，使用设计中的值。
#' @param n_interim 中期已入组总样本量。
#' @param n_max 最大样本量，默认 NULL。
#'
#' @details
#' 盲态事件率估计：
#' \deqn{\hat{\lambda}_{overall} = D_{total} / T_{exposure}}
#'
#' 假设原设计率比保持不变：
#' \deqn{\hat{\lambda}_C = 2 \hat{\lambda}_{overall} / (1 + RR_0)}
#' \deqn{\hat{\lambda}_T = RR_0 \times \hat{\lambda}_C}
#'
#' 对于负二项模型，还需更新过度离散参数：
#' \deqn{T_{NB} = T_{Poisson} \times (1 + \hat{\lambda} / \hat{\theta})}
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' design <- ssr_design_count(
#'   lambda_control = 1.2, lambda_treatment = 0.8, power = 0.9
#' )
#' result <- ssr_blinded_count(design,
#'   total_events_interim = 200,
#'   total_exposure_interim = 180
#' )
#' result
#'
#' @export
ssr_blinded_count <- function(design,
                               total_events_interim,
                               total_exposure_interim,
                               dispersion_interim = NULL,
                               n_interim = NULL,
                               n_max = NULL) {

  if (!inherits(design, "ssr_design_count")) {
    stop("design 必须是由 ssr_design_count() 创建的设计对象")
  }
  validate_positive(total_events_interim, "total_events_interim")
  validate_positive(total_exposure_interim, "total_exposure_interim")

  if (is.null(n_max)) n_max <- design$n_max

  rr_design <- design$rate_ratio
  exposure_old <- design$exposure_per_group

  # 估计总体事件率
  lambda_overall_hat <- total_events_interim / total_exposure_interim

  # 反推两组事件率（假设原设计率比不变）
  lambda_c_new <- 2 * lambda_overall_hat / (1 + rr_design)
  lambda_t_new <- rr_design * lambda_c_new

  # 计算新暴露人年
  exposure_new <- exposure_count_formula(
    lambda_t = lambda_t_new, lambda_c = lambda_c_new,
    alpha = design$alpha, power = design$power,
    two.sided = design$two.sided
  )

  # 负二项校正
  if (design$model == "negative_binomial") {
    theta <- if (!is.null(dispersion_interim)) dispersion_interim else design$dispersion
    inflation <- 1 + lambda_overall_hat / theta
    exposure_new <- ceiling(exposure_new * inflation)
  }

  n_new <- ceiling(exposure_new / design$exposure_per_subject)

  decision <- "no_change"
  warnings <- list()

  if (n_new > design$n_per_group) {
    decision <- "increase"
    if (!is.null(n_max) && n_new > n_max) {
      n_new <- n_max
      warnings <- c(warnings, paste0("样本量已限制为最大值 ", n_max))
    }
  }

  if (total_events_interim < 30) {
    warnings <- c(warnings, "中期事件总数较少，事件率估计可能不稳定")
  }

  create_ssr_result(
    endpoint = "count",
    hypothesis = design$hypothesis,
    method = "盲态事件率再估计 (Blinded Rate Re-estimation)",
    design_original = list(
      n_per_group = design$n_per_group,
      exposure_per_group = exposure_old,
      lambda_control = design$lambda_control,
      lambda_treatment = design$lambda_treatment,
      rate_ratio = rr_design
    ),
    interim_summary = list(
      n_interim = n_interim %||% NA,
      total_events = total_events_interim,
      total_exposure = total_exposure_interim
    ),
    nuisance_estimates = list(
      lambda_overall_hat = lambda_overall_hat,
      lambda_control_updated = lambda_c_new,
      lambda_treatment_updated = lambda_t_new,
      dispersion_hat = dispersion_interim
    ),
    recommended_exposure = exposure_new,
    recommended_n = n_new,
    decision = decision,
    warnings = warnings
  )
}
