#' @title 生存终点盲态事件累积速度再估计
#' @description 在不揭盲的情况下，利用中期累计事件数和总人时信息，
#'   更新事件发生率估计，重新评估所需事件数、样本量或随访时间。
#'
#' @param design 由 \code{ssr_design_survival()} 创建的设计对象。
#' @param events_observed 中期累计事件数（两组合计）。
#' @param person_time_observed 中期累计总人时（如人月或人年）。
#' @param n_interim 中期已入组总样本量。
#' @param time_unit 时间单位：\code{"months"}（默认）或 \code{"years"}。
#' @param accrual_remaining 剩余入组时间（月），默认 NULL。
#' @param n_max 最大样本量，默认 NULL。
#' @param followup_max 最大随访延长时间（月），默认 NULL。
#'
#' @details
#' 盲态下不估计 HR，只估计总体事件率：
#' \deqn{\hat{\lambda}_{overall} = D_{observed} / T_{person\_time}}
#'
#' 根据更新后的事件率，预测达到目标事件数所需的额外人时：
#' \deqn{T_{additional} = (D_{target} - D_{observed}) / \hat{\lambda}_{overall}}
#'
#' 可通过以下方式之一调整：
#' - 增加入组人数
#' - 延长随访时间
#' - 推迟最终分析时间
#'
#' @references
#' Mehta C, Gao P, Bhatt DL, et al. Optimizing Trial Design.
#' \emph{Circulation}. 2009;119(4):597-605.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' design <- ssr_design_survival(hr = 0.75, median_control = 24,
#'                                accrual_duration = 18, followup_duration = 12,
#'                                power = 0.9)
#' # 中期累计 120 个事件，3000 人月
#' result <- ssr_blinded_survival(design,
#'   events_observed = 120,
#'   person_time_observed = 3000,
#'   time_unit = "months"
#' )
#' result
#'
#' @export
ssr_blinded_survival <- function(design,
                                  events_observed,
                                  person_time_observed,
                                  n_interim = NULL,
                                  time_unit = "months",
                                  accrual_remaining = NULL,
                                  n_max = NULL,
                                  followup_max = NULL) {

  if (!inherits(design, "ssr_design_survival")) {
    stop("design 必须是由 ssr_design_survival() 创建的设计对象")
  }
  validate_positive(events_observed, "events_observed（中期事件数）")
  validate_positive(person_time_observed, "person_time_observed（总人时）")

  if (is.null(n_max)) n_max <- design$n_max
  if (is.null(followup_max)) followup_max <- NULL

  target_events <- design$events_target

  # 估计总体事件率
  lambda_hat <- events_observed / person_time_observed

  # 预测所需额外人时
  remaining_events <- max(0, target_events - events_observed)
  additional_person_time <- if (lambda_hat > 0) {
    remaining_events / lambda_hat
  } else {
    Inf
  }

  # 推荐方案
  warnings <- list()
  decision <- "no_change"
  recommended_events <- target_events
  additional_followup <- NULL
  additional_patients <- NULL

  # 事件累积速度评估
  if (!is.null(design$accrual_duration) && !is.null(design$followup_duration)) {
    # 与原设计预期对比
    planned_lambda <- if (!is.null(design$lambda_control)) {
      (design$lambda_control + design$lambda_treatment) / 2
    } else NULL

    if (!is.null(planned_lambda) && lambda_hat < planned_lambda * 0.7) {
      decision <- "extend_followup"
      # 估算需要延长多少
      if (additional_person_time > person_time_observed * 0.5) {
        additional_followup <- ceiling(
          (additional_person_time - person_time_observed * 0.5) / (n_interim %||% design$n_required)
        )
        if (!is.null(followup_max) && additional_followup > followup_max) {
          additional_followup <- followup_max
          decision <- "increase"
          n_additional <- ceiling(
            (additional_person_time - (n_interim %||% 0) * followup_max * lambda_hat) /
              (followup_max * lambda_hat)
          )
          additional_patients <- max(0, n_additional)
        }
      }
    } else if (events_observed < target_events * 0.3) {
      decision <- "extend_followup"
    }
  }

  if (events_observed < 50) {
    warnings <- c(warnings, "中期事件数较少，事件率估计可能不稳定")
  }

  create_ssr_result(
    endpoint = "survival",
    hypothesis = design$hypothesis,
    method = "盲态事件累积速度再估计 (Blinded Event Rate Re-estimation)",
    design_original = list(
      events_target = target_events,
      events_max = design$events_max,
      n_required = design$n_required
    ),
    interim_summary = list(
      n_interim = n_interim %||% NA,
      events_observed = events_observed,
      person_time_observed = person_time_observed,
      information_fraction = events_observed / target_events
    ),
    nuisance_estimates = list(
      lambda_hat = lambda_hat,
      events_remaining = remaining_events,
      additional_person_time_needed = additional_person_time
    ),
    recommended_events = recommended_events,
    recommended_n = list(
      n_total_current = n_interim,
      additional_patients = additional_patients,
      additional_followup_months = additional_followup
    ),
    decision = decision,
    warnings = warnings
  )
}
