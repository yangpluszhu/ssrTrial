#' @title 绘制 ssr_result 图形
#' @description 为样本量再估计结果提供多种图形输出，包括条件把握度曲线、
#'   Promising Zone 决策图、事件累积预测等。
#'
#' @param x \code{ssr_result} 对象。
#' @param type 图形类型：
#'   \describe{
#'     \item{"cp_curve"}{条件把握度 vs 样本量/事件数曲线}
#'     \item{"promising_zone"}{Promising Zone 决策图}
#'     \item{"variance_sensitivity"}{方差敏感性分析}
#'     \item{"bounds"}{组序贯边界图}
#'   }
#' @param ... 额外参数传递给底层绘图函数。
#' @importFrom graphics plot legend text lines abline points rect axis box
#'
#' @return 图形对象（ggplot 或 base R）。
#'
#' @examples
#' design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#' result <- ssr_blinded_continuous(design, sigma_interim = 15)
#'
#' # 方差敏感性图
#' \dontrun{
#' plot(result, type = "variance_sensitivity")
#' }
#'
#' @export
plot.ssr_result <- function(x, type = "cp_curve", ...) {

  if (type == "cp_curve") {
    plot_cp_curve(x, ...)
  } else if (type == "promising_zone") {
    plot_promising_zone(x, ...)
  } else if (type == "variance_sensitivity") {
    plot_variance_sensitivity(x, ...)
  } else if (type == "bounds") {
    plot_gs_bounds(x, ...)
  } else {
    stop(paste0("不支持的图形类型: ", type))
  }
}

#' 条件把握度曲线
#' @keywords internal
plot_cp_curve <- function(result, ...) {
  # 基于 z_interim 和信息比例，绘制不同最终样本量/事件数下的 CP
  cp_info <- result$conditional_power

  if (is.null(cp_info) || is.null(cp_info$z_interim)) {
    cat("无法绘制条件把握度曲线：缺少必要的中期统计量信息\n")
    return(invisible(NULL))
  }

  z_int <- cp_info$z_interim
  t <- cp_info$information_fraction

  if (is.null(t) || is.null(z_int)) {
    cat("无法绘制条件把握度曲线：缺少信息比例或中期Z值\n")
    return(invisible(NULL))
  }

  # 不同最终信息量下的CP
  n_range <- seq(1.1, 2.5, by = 0.05)
  t_new <- t / n_range  # 信息比例随最终样本量增加而减小

  # 假设未来效应等于设计效应
  alpha_val <- 0.025
  za <- qnorm(1 - alpha_val)

  cp_vals <- sapply(seq_along(n_range), function(i) {
    threshold <- (za - sqrt(t_new[i]) * z_int) / sqrt(1 - t_new[i])
    1 - pnorm(threshold)
  })

  n_labels <- round(n_range * 200)  # 假设基准200例

  # 使用 base R 绘图（不依赖 ggplot2）
  plot(n_range, cp_vals,
    type = "l", lwd = 2, col = "#2166AC",
    xlab = "最终样本量倍数（相对中期）",
    ylab = "条件把握度",
    main = "条件把握度 vs 最终样本量",
    ylim = c(0, 1)
  )

  abline(h = 0.8, lty = 2, col = "green4")
  abline(h = 0.2, lty = 2, col = "red")
  abline(h = 0.5, lty = 3, col = "gray50")

  legend("bottomright",
    legend = c("CP曲线", "有利区 (80%)", "无望区 (20%)", "中等 (50%)"),
    lty = c(1, 2, 2, 3),
    col = c("#2166AC", "green4", "red", "gray50"),
    lwd = c(2, 1, 1, 1)
  )
}

#' Promising Zone 决策图
#' @keywords internal
plot_promising_zone <- function(result, ...) {
  cp_info <- result$conditional_power

  if (is.null(cp_info)) {
    cat("无法绘制 Promising Zone 图：缺少条件把握度信息\n")
    return(invisible(NULL))
  }

  lower <- cp_info$lower_bound %||% 0.2
  upper <- cp_info$upper_bound %||% 0.8
  cp_val <- cp_info$cp

  # 绘制区域图
  plot(c(0, 1), c(0, 1), type = "n",
    xlab = "", ylab = "条件把握度",
    main = "Promising Zone 决策图",
    axes = FALSE
  )

  # 区域着色
  rect(0, 0, 1, lower, col = "#FFCCCC", border = NA)
  rect(0, lower, 1, upper, col = "#FFFFCC", border = NA)
  rect(0, upper, 1, 1, col = "#CCFFCC", border = NA)

  # 标记当前 CP
  abline(h = cp_val, lwd = 2, col = "blue")
  points(0.5, cp_val, pch = 19, cex = 2, col = "blue")

  # 标签
  text(0.5, lower / 2, "无望区\n(停止/不增加)", cex = 1.2)
  text(0.5, (lower + upper) / 2, "有希望区\n(增加样本量)", cex = 1.2)
  text(0.5, (upper + 1) / 2, "有利区\n(维持原计划)", cex = 1.2)

  text(0.7, cp_val + 0.03, paste0("当前 CP = ", round(cp_val * 100, 1), "%"),
    col = "blue", cex = 1.1, font = 2
  )

  abline(h = lower, lty = 2)
  abline(h = upper, lty = 2)
  axis(2)
  box()
}

#' 方差敏感性分析图
#' @keywords internal
plot_variance_sensitivity <- function(result, ...) {
  des <- result$design_original
  if (is.null(des) || is.null(des$sigma_design)) {
    cat("无法绘制方差敏感性图\n")
    return(invisible(NULL))
  }

  sigma_d <- des$sigma_design
  n_old <- des$n_per_group

  sigma_range <- seq(sigma_d * 0.7, sigma_d * 1.5, length.out = 50)
  n_range <- ceiling(n_old * (sigma_range / sigma_d)^2)

  plot(sigma_range, n_range,
    type = "l", lwd = 2, col = "#B2182B",
    xlab = "标准差估计",
    ylab = "每组所需样本量",
    main = "样本量 vs 标准差（敏感性分析）"
  )

  abline(v = sigma_d, lty = 2, col = "gray50")
  abline(h = n_old, lty = 2, col = "gray50")

  # 标记设计值和当前估计
  points(sigma_d, n_old, pch = 19, cex = 1.5, col = "black")
  text(sigma_d, n_old + n_old * 0.05, paste0("设计值: sigma=", sigma_d, ", n=", n_old),
    cex = 0.9
  )

  if (!is.null(result$nuisance_estimates$sigma_hat)) {
    sigma_hat <- result$nuisance_estimates$sigma_hat
    n_hat <- ceiling(n_old * (sigma_hat / sigma_d)^2)
    points(sigma_hat, n_hat, pch = 17, cex = 1.5, col = "red")
    text(sigma_hat, n_hat + n_old * 0.05,
      paste0("中期估计: sigma=", round(sigma_hat, 1), ", n=", n_hat),
      cex = 0.9, col = "red"
    )
  }
}

#' 组序贯边界图
#' @keywords internal
plot_gs_bounds <- function(result, ...) {
  bounds <- result$treatment_effect_estimates$bounds_table
  if (is.null(bounds)) {
    cat("无法绘制边界图：缺少组序贯边界信息\n")
    return(invisible(NULL))
  }

  plot(bounds$information_time, bounds$efficacy_bound,
    type = "b", pch = 19, lwd = 2, col = "#2166AC",
    xlab = "信息时间",
    ylab = "Z 统计量边界",
    main = "组序贯设计边界",
    ylim = range(c(bounds$efficacy_bound,
                    if (!is.null(bounds$futility_bound)) bounds$futility_bound else 0))
  )

  abline(h = 0, lty = 3, col = "gray50")

  if (!is.null(bounds$futility_bound)) {
    lines(bounds$information_time, bounds$futility_bound,
      type = "b", pch = 19, lwd = 2, col = "#B2182B"
    )
    legend("topright",
      legend = c("疗效边界", "无效性边界"),
      lty = 1, pch = 19, col = c("#2166AC", "#B2182B"), lwd = 2
    )
  } else {
    legend("topright",
      legend = c("疗效边界"),
      lty = 1, pch = 19, col = c("#2166AC"), lwd = 2
    )
  }
}
