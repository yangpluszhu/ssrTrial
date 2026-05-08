#' @title SSR 结果类定义
#' @description 定义 ssrTrial 包的统一输出对象类 \code{ssr_result}，
#'   以及对应的 \code{print}、\code{summary} 方法。
#' @name ssr_result
#' @aliases print.ssr_result summary.ssr_result
#' @exportClass ssr_result
NULL

#' 创建 ssr_result 对象
#' @param endpoint 终点类型
#' @param hypothesis 假设类型
#' @param method 使用的方法
#' @param design_original 原始设计参数列表
#' @param interim_summary 中期数据摘要
#' @param nuisance_estimates 干扰参数估计
#' @param treatment_effect_estimates 治疗效应估计
#' @param conditional_power 条件把握度
#' @param recommended_n 推荐样本量
#' @param recommended_events 推荐事件数
#' @param recommended_exposure 推荐暴露人年
#' @param decision 决策
#' @param warnings 警告信息列表
#' @param audit_trail 审计追踪信息
#' @return ssr_result 对象
#' @keywords internal
create_ssr_result <- function(endpoint,
                               hypothesis,
                               method,
                               design_original = NULL,
                               interim_summary = NULL,
                               nuisance_estimates = NULL,
                               treatment_effect_estimates = NULL,
                               conditional_power = NULL,
                               recommended_n = NULL,
                               recommended_events = NULL,
                               recommended_exposure = NULL,
                               decision = NULL,
                               warnings = list(),
                               audit_trail = NULL) {

  result <- structure(
    list(
      endpoint = endpoint,
      hypothesis = hypothesis,
      method = method,
      design_original = design_original,
      interim_summary = interim_summary,
      nuisance_estimates = nuisance_estimates,
      treatment_effect_estimates = treatment_effect_estimates,
      conditional_power = conditional_power,
      recommended_n = recommended_n,
      recommended_events = recommended_events,
      recommended_exposure = recommended_exposure,
      decision = decision,
      decision_label = if (!is.null(decision)) format_decision(decision) else "分析完成",
      warnings = warnings,
      audit_trail = audit_trail %||% list(
        timestamp = timestamp_now(),
        package_version = tryCatch(as.character(packageVersion("ssrTrial")), error = function(e) "dev"),
        r_version = R.version.string
      )
    ),
    class = "ssr_result"
  )

  result
}

#' @title 打印 ssr_result 对象
#' @description 以简洁格式打印样本量再估计的结果摘要。
#' @param x ssr_result 对象
#' @param ... 额外参数（忽略）
#' @return 无返回值，打印到控制台
#' @export
#' @examples
#' design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#' result <- ssr_blinded_continuous(design, sigma_interim = 15)
#' print(result)
print.ssr_result <- function(x, ...) {
  cat("============================================================\n")
  cat("         样本量再估计结果 (Sample Size Re-estimation)       \n")
  cat("============================================================\n\n")

  endpoint_labels <- c(
    continuous = "连续型终点 (Continuous)",
    binary = "二分类终点 (Binary)",
    survival = "生存/时间-事件终点 (Survival)",
    count = "计数型终点 (Count)",
    ordinal = "有序分类终点 (Ordinal)",
    longitudinal = "纵向/重复测量终点 (Longitudinal)"
  )

  hypothesis_labels <- c(
    superiority = "优效性检验",
    noninferiority = "非劣效检验",
    equivalence = "等效性检验"
  )

  cat(sprintf("  终点类型       : %s\n",
              endpoint_labels[x$endpoint] %||% x$endpoint))
  cat(sprintf("  假设类型       : %s\n",
              hypothesis_labels[x$hypothesis] %||% x$hypothesis))
  cat(sprintf("  SSR方法        : %s\n\n", x$method))

  # 原始设计信息
  if (!is.null(x$design_original)) {
    cat("  [原始设计]\n")
    des <- x$design_original
    if (!is.null(des$n_per_group)) {
      cat(sprintf("    原始每组样本量   : %d\n", des$n_per_group))
    }
    if (!is.null(des$n_total)) {
      cat(sprintf("    原始总样本量     : %d\n", des$n_total))
    }
    if (!is.null(des$events_target)) {
      cat(sprintf("    目标事件数       : %d\n", des$events_target))
    }
    if (!is.null(des$exposure_per_group)) {
      cat(sprintf("    每组暴露人年     : %.1f\n", des$exposure_per_group))
    }
    cat("\n")
  }

  # 中期估计信息
  if (!is.null(x$nuisance_estimates)) {
    cat("  [中期参数估计]\n")
    ne <- x$nuisance_estimates
    for (nm in names(ne)) {
      val <- ne[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        cat(sprintf("    %-18s: %.4f\n", nm, val))
      }
    }
    cat("\n")
  }

  # 治疗效应估计
  if (!is.null(x$treatment_effect_estimates)) {
    cat("  [治疗效应估计]\n")
    te <- x$treatment_effect_estimates
    for (nm in names(te)) {
      val <- te[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        cat(sprintf("    %-18s: %.4f\n", nm, val))
      }
    }
    cat("\n")
  }

  # 条件把握度
  if (!is.null(x$conditional_power)) {
    cat("  [条件把握度]\n")
    cp <- x$conditional_power
    if (is.list(cp)) {
      for (nm in names(cp)) {
        val <- cp[[nm]]
        if (is.numeric(val) && length(val) == 1) {
          cat(sprintf("    %-18s: %.2f%%\n", nm, val * 100))
        }
      }
    } else if (is.numeric(cp)) {
      cat(sprintf("    条件把握度        : %.2f%%\n", cp * 100))
    }
    cat("\n")
  }

  # 推荐调整
  cat("  [推荐调整]\n")
  if (!is.null(x$recommended_n)) {
    if (is.list(x$recommended_n)) {
      for (nm in names(x$recommended_n)) {
        val <- x$recommended_n[[nm]]
        if (is.numeric(val)) cat(sprintf("    %-18s: %s\n", nm, val))
      }
    } else {
      cat(sprintf("    推荐每组样本量     : %d\n", x$recommended_n))
    }
  }
  if (!is.null(x$recommended_events)) {
    cat(sprintf("    推荐目标事件数     : %d\n", x$recommended_events))
  }
  if (!is.null(x$recommended_exposure)) {
    cat(sprintf("    推荐每组暴露人年   : %.1f\n", x$recommended_exposure))
  }
  cat(sprintf("    决策               : %s\n", x$decision_label))
  cat("\n")

  # 警告
  if (length(x$warnings) > 0) {
    cat("  [警告]\n")
    for (w in x$warnings) {
      cat(sprintf("    ! %s\n", w))
    }
    cat("\n")
  }

  cat("============================================================\n")
  invisible(x)
}

#' @title ssr_result 的详细摘要
#' @description 输出样本量再估计的详细分析报告，包括所有参数、计算过程和敏感性分析。
#' @param object ssr_result 对象
#' @param ... 额要参数（忽略）
#' @return 无返回值，打印到控制台
#' @export
#' @examples
#' design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#' result <- ssr_blinded_continuous(design, sigma_interim = 15)
#' summary(result)
summary.ssr_result <- function(object, ...) {
  x <- object

  cat("\n")
  cat("************************************************************\n")
  cat("        样本量再估计详细报告 (Detailed SSR Report)         \n")
  cat("************************************************************\n\n")

  # 基本信息部分
  print(x)

  # 审计追踪
  if (!is.null(x$audit_trail)) {
    cat("\n  [审计追踪]\n")
    at <- x$audit_trail
    if (!is.null(at$timestamp)) cat(sprintf("    分析时间        : %s\n", at$timestamp))
    if (!is.null(at$package_version)) cat(sprintf("    包版本          : %s\n", at$package_version))
    if (!is.null(at$r_version)) cat(sprintf("    R版本           : %s\n", at$r_version))
    if (!is.null(at$seed)) cat(sprintf("    随机种子        : %s\n", at$seed))
  }

  cat("\n************************************************************\n\n")
  invisible(x)
}

#' Null 合并操作符
#' @keywords internal
`%||%` <- function(x, y) if (is.null(x)) y else x
