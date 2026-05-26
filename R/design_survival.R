#' @title 生存/时间-事件终点试验设计
#' @description 创建生存终点（如OS、PFS、DFS等）临床试验的设计对象。
#'   生存终点的核心通常不是总样本量，而是所需事件数。
#'
#' @param hr 预期风险比（hazard ratio），试验组相对于对照组。优效性时 HR < 1。
#' @param median_control 对照组中位生存时间（月）。
#' @param median_treatment 试验组中位生存时间（月）。若为 NULL，则由 hr 和 median_control 计算。
#' @param alpha 显著性水平，默认 0.025。
#' @param power 把握度，默认 0.9。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param allocation 分配比例，默认 c(1, 1)。
#' @param hypothesis 假设类型，默认 \code{"superiority"}。
#' @param margin 非劣效界值（HR尺度），如 margin=1.3 表示非劣效HR界值为1.3。
#' @param accrual_duration 入组持续时间（月）。
#' @param followup_duration 随访持续时间（月），入组结束后的额外随访。
#' @param dropout_rate 删失/脱落率（月率），默认 0。
#' @param events_max 最大允许事件数，默认 NULL。
#' @param n_max 最大允许样本量，默认 NULL。
#' @param test 检验方法：\code{"logrank"}（默认）、\code{"cox"}、\code{"weighted_logrank"}。
#'
#' @details
#' log-rank 检验下所需总事件数的近似公式：
#' \deqn{D = \frac{(z_{1-\alpha/2} + z_{1-\beta})^2}{(\log HR)^2 \cdot r_1 \cdot r_2}}
#'
#' 总样本量取决于事件发生率、入组速度和随访时间：
#' \deqn{N = D / P(\text{event})}
#' 其中事件概率由入组分布、生存分布和删失分布共同决定。
#'
#' @references
#' Schoenfeld DA. Sample-size formula for the proportional-hazards regression
#' model. \emph{Biometrics}. 1983;39(2):499-503.
#'
#' Freedman LS. Tables of the number of patients required in clinical trials
#' using the logrank test. \emph{Stat Med}. 1982;1(2):121-129.
#'
#' @return \code{ssr_design} 对象。
#'
#' @examples
#' # OS 研究：HR=0.75，对照组中位生存24月
#' design <- ssr_design_survival(
#'   hr = 0.75, median_control = 24,
#'   accrual_duration = 18, followup_duration = 12,
#'   power = 0.9
#' )
#' design
#'
#' @export
ssr_design_survival <- function(hr,
                                 median_control = NULL,
                                 median_treatment = NULL,
                                 alpha = 0.025,
                                 power = 0.9,
                                 two.sided = TRUE,
                                 allocation = c(1, 1),
                                 hypothesis = "superiority",
                                 margin = NULL,
                                 accrual_duration = NULL,
                                 followup_duration = NULL,
                                 dropout_rate = 0,
                                 events_max = NULL,
                                 n_max = NULL,
                                 test = "logrank") {

  validate_positive(hr, "hr（风险比）")
  validate_probability(1 - alpha, "1 - alpha")
  validate_probability(power, "power")
  validate_hypothesis(hypothesis)

  valid_tests <- c("logrank", "cox", "weighted_logrank")
  if (!test %in% valid_tests) stop(paste0("test 必须是: ", paste(valid_tests, collapse = ", ")))

  # 计算所需事件数
  if (hypothesis == "superiority") {
    events_required <- events_survival_formula(
      hr = hr, alpha = alpha, power = power,
      two.sided = two.sided, allocation = allocation
    )
  } else if (hypothesis == "noninferiority") {
    if (is.null(margin) || margin <= 1) stop("非劣效界值 margin (HR) 必须 > 1")
    hr_eff <- log(margin) - log(hr)
    if (hr_eff <= 0) stop("在给定 margin 下无法达到非劣效把握度")
    za <- z_alpha(alpha, two.sided = FALSE)
    zb <- z_power(power)
    r1 <- allocation[1] / sum(allocation)
    r2 <- allocation[2] / sum(allocation)
    events_required <- ceiling((za + zb)^2 / (hr_eff^2 * r1 * r2))
    two.sided <- FALSE
  }

  # 计算对照组和试验组的事件率
  lambda_c <- if (!is.null(median_control)) log(2) / median_control else NULL
  lambda_t <- if (!is.null(median_treatment)) {
    log(2) / median_treatment
  } else if (!is.null(lambda_c)) {
    lambda_c * hr
  } else {
    NULL
  }

  # 估计所需样本量（如果提供了入组和随访信息）
  n_required <- NULL
  if (!is.null(accrual_duration) && !is.null(followup_duration) && !is.null(lambda_c)) {
    r1 <- allocation[1] / sum(allocation)
    r2 <- allocation[2] / sum(allocation)

    # 简化估计：均匀入组 + 指数分布
    lambda_overall <- r1 * lambda_t + r2 * lambda_c
    dropout_lambda <- if (dropout_rate > 0) -log(1 - dropout_rate) / 12 else 0

    # 事件概率近似
    total_study_time <- accrual_duration + followup_duration
    p_event <- 1 - (1 / (lambda_overall * accrual_duration)) *
      (exp(-lambda_overall * followup_duration) -
         exp(-lambda_overall * total_study_time))

    if (dropout_lambda > 0) {
      p_event <- p_event * lambda_overall / (lambda_overall + dropout_lambda)
    }

    if (p_event > 0) {
      n_required <- ceiling(events_required / p_event)
    }
  }

  design <- structure(
    list(
      endpoint = "survival",
      hypothesis = hypothesis,
      hr = hr,
      median_control = median_control,
      median_treatment = median_treatment,
      lambda_control = lambda_c,
      lambda_treatment = lambda_t,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      margin = margin,
      accrual_duration = accrual_duration,
      followup_duration = followup_duration,
      dropout_rate = dropout_rate,
      test = test,
      events_target = events_required,
      events_max = events_max,
      n_required = n_required,
      n_max = n_max
    ),
    class = c("ssr_design_survival", "ssr_design")
  )

  design
}

#' @export
print.ssr_design_survival <- function(x, ...) {
  cat("\n试验设计 (Trial Design) - 生存终点\n")
  cat("------------------------------------\n")
  cat(sprintf("  终点类型       : 生存/时间-事件终点\n"))
  cat(sprintf("  假设类型       : %s\n", x$hypothesis))
  cat(sprintf("  风险比 (HR)    : %.3f\n", x$hr))
  if (!is.null(x$median_control)) {
    cat(sprintf("  对照组中位生存 : %.1f 月\n", x$median_control))
  }
  if (!is.null(x$median_treatment)) {
    cat(sprintf("  试验组中位生存 : %.1f 月\n", x$median_treatment))
  }
  cat(sprintf("  显著性水平     : %.4f (%s)\n", x$alpha,
              ifelse(x$two.sided, "双侧", "单侧")))
  cat(sprintf("  把握度         : %.1f%%\n", x$power * 100))
  cat(sprintf("  检验方法       : %s\n", x$test))
  cat(sprintf("  所需事件数     : %d\n", x$events_target))
  if (!is.null(x$n_required)) {
    cat(sprintf("  所需样本量     : %d\n", x$n_required))
  }
  if (!is.null(x$accrual_duration)) {
    cat(sprintf("  入组时间       : %.1f 月\n", x$accrual_duration))
  }
  if (!is.null(x$followup_duration)) {
    cat(sprintf("  额外随访       : %.1f 月\n", x$followup_duration))
  }
  if (!is.null(x$events_max)) {
    cat(sprintf("  最大事件数     : %d\n", x$events_max))
  }
  if (!is.null(x$n_max)) {
    cat(sprintf("  最大样本量     : %d\n", x$n_max))
  }
  cat("\n")
  invisible(x)
}
