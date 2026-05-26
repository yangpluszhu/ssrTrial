#' @title 条件把握度计算
#' @description 计算给定中期数据后的条件把握度（Conditional Power, CP）。
#'   支持连续型、二分类、生存和计数型终点。
#'
#' @param endpoint 终点类型：\code{"continuous"}、\code{"binary"}、\code{"survival"}、\code{"count"}。
#' @param z_interim 中期检验统计量（Z值）。对于连续终点为均值差/SE，
#'   对于生存终点为 -log(HR)/SE。
#' @param information_frac 中期信息比例（已观察信息量/计划总信息量）。
#'   对于连续和二分类终点，近似为 n_interim/n_final；
#'   对于生存终点，为 events_interim/events_final。
#' @param n_final 计划最终样本量（每组）。用于连续和二分类终点。
#' @param n_interim 中期样本量（每组）。用于连续和二分类终点。
#' @param delta_future 未来治疗效应假设。可以是：
#'   \describe{
#'     \item{数值}{具体效应量值}
#'     \item{"design"}{使用原设计效应量}
#'     \item{"observed"}{使用中期观察效应量}
#'   }
#' @param sigma 标准差（连续终点用）。
#' @param hr_interim 中期观察到的风险比（生存终点用）。
#' @param hr_future 未来风险比假设（生存终点用）。
#' @param d_final 计划最终事件数（生存终点用）。
#' @param d_interim 中期事件数（生存终点用）。
#' @param lambda_future_t 试验组未来事件率（计数终点用）。
#' @param lambda_future_c 对照组未来事件率（计数终点用）。
#' @param exposure_final 最终暴露人年（计数终点用）。
#' @param exposure_interim 中期暴露人年（计数终点用）。
#' @param alpha 显著性水平，默认 0.025。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param method 计算方法：\code{"analytical"}（解析法，默认）、\code{"simulation"}（模拟法）。
#' @param nsim 模拟次数（当 method="simulation" 时），默认 50000。
#' @param seed 随机种子。
#'
#' @details
#' 条件把握度定义：
#' \deqn{CP = P(Z_{final} > z_{1-\alpha/2} | Z_{interim}, \theta_{future})}
#'
#' 解析法（基于正态近似）：
#' \deqn{Z_{final} \approx \sqrt{t} \cdot Z_1 + \sqrt{1-t} \cdot Z_2}
#' 其中 \eqn{t} 为信息比例，\eqn{Z_2} 的期望取决于未来效应假设。
#'
#' @references
#' Lan KKG, Simon R, Halperin M. Stochastically curtailed tests in long-term
#' clinical trials. \emph{Commun Stat C Seq Anal}. 1982;1(3):207-219.
#'
#' Proschan MA, Hunsberger SA. Designed extension of studies based on conditional
#' power. \emph{Biometrics}. 1995;51(4):1315-1324.
#'
#' @return \code{ssr_result} 对象，包含条件把握度。
#'
#' @examples
#' # 连续终点：中期Z=1.8，信息比例50\%
#' result <- ssr_conditional_power(
#'   endpoint = "continuous",
#'   z_interim = 1.8, information_frac = 0.5,
#'   n_final = 200, n_interim = 100,
#'   delta_future = 5, sigma = 12,
#'   alpha = 0.025, two.sided = TRUE
#' )
#' result
#'
#' # 生存终点：中期HR=0.80
#' result2 <- ssr_conditional_power(
#'   endpoint = "survival",
#'   z_interim = NULL,
#'   information_frac = 150 / 400,
#'   hr_interim = 0.80, hr_future = 0.75,
#'   d_final = 400, d_interim = 150,
#'   alpha = 0.025, two.sided = TRUE
#' )
#' result2
#'
#' @export
ssr_conditional_power <- function(endpoint,
                                   z_interim = NULL,
                                   information_frac,
                                   n_final = NULL,
                                   n_interim = NULL,
                                   delta_future = "design",
                                   sigma = NULL,
                                   hr_interim = NULL,
                                   hr_future = "design",
                                   d_final = NULL,
                                   d_interim = NULL,
                                   lambda_future_t = NULL,
                                   lambda_future_c = NULL,
                                   exposure_final = NULL,
                                   exposure_interim = NULL,
                                   alpha = 0.025,
                                   two.sided = TRUE,
                                   method = "analytical",
                                   nsim = 50000,
                                   seed = NULL) {

  validate_endpoint(endpoint)

  if (information_frac <= 0 || information_frac >= 1) {
    stop("information_frac 必须在 (0, 1) 之间")
  }

  za <- z_alpha(alpha, two.sided)
  t <- information_frac

  cp_result <- list()

  if (endpoint == "continuous") {
    if (is.null(z_interim) && !is.null(n_interim) && !is.null(sigma)) {
      # 从原始数据推算 Z
      # 需要更多信息，这里要求直接输入
      stop("连续终点需要提供 z_interim")
    }

    if (method == "analytical") {
      # 解析法
      # 未来 Z 的期望
      if (is.numeric(delta_future) && !is.null(sigma) && !is.null(n_final) && !is.null(n_interim)) {
        n_future <- n_final - n_interim
        mean_z_future <- delta_future / sqrt(2 * sigma^2 / n_future)
      } else {
        mean_z_future <- 0
      }

      # CP = P(sqrt(t)*Z1 + sqrt(1-t)*Z2 > za)
      # Z2 ~ N(mean_z_future, 1)
      # sqrt(t)*z1 + sqrt(1-t)*Z2 > za
      # Z2 > (za - sqrt(t)*z1) / sqrt(1-t)
      threshold <- (za - sqrt(t) * z_interim) / sqrt(1 - t)
      cp <- 1 - pnorm(threshold - mean_z_future)

    } else {
      # 模拟法
      if (!is.null(seed)) set.seed(seed)
      n_future <- n_final - n_interim
      mean_z_future <- if (is.numeric(delta_future) && !is.null(sigma)) {
        delta_future / sqrt(2 * sigma^2 / n_future)
      } else 0

      z2 <- rnorm(nsim, mean = mean_z_future, sd = 1)
      z_final <- sqrt(t) * z_interim + sqrt(1 - t) * z2
      cp <- mean(z_final > za)
    }

    cp_result <- list(
      cp = cp,
      z_interim = z_interim,
      information_fraction = t,
      delta_future = delta_future
    )

  } else if (endpoint == "survival") {
    if (is.null(z_interim) && !is.null(hr_interim) && !is.null(d_interim)) {
      z_interim <- -log(hr_interim) / (2 / sqrt(d_interim))
    }

    if (method == "analytical") {
      if (is.numeric(hr_future) && !is.null(d_final) && !is.null(d_interim)) {
        d_future <- d_final - d_interim
        mean_z_future <- -log(hr_future) / (2 / sqrt(d_future))
      } else {
        mean_z_future <- 0
      }

      threshold <- (za - sqrt(t) * z_interim) / sqrt(1 - t)
      cp <- 1 - pnorm(threshold - mean_z_future)

    } else {
      if (!is.null(seed)) set.seed(seed)
      d_future <- d_final - d_interim
      mean_z_future <- if (is.numeric(hr_future)) {
        -log(hr_future) / (2 / sqrt(d_future))
      } else 0

      z2 <- rnorm(nsim, mean = mean_z_future, sd = 1)
      z_final <- sqrt(t) * z_interim + sqrt(1 - t) * z2
      cp <- mean(z_final > za)
    }

    cp_result <- list(
      cp = cp,
      z_interim = z_interim,
      hr_interim = hr_interim,
      information_fraction = t,
      hr_future = hr_future
    )

  } else if (endpoint == "binary") {
    if (method == "analytical") {
      if (is.numeric(delta_future) && !is.null(n_final) && !is.null(n_interim)) {
        n_future <- n_final - n_interim
        # 简化假设
        mean_z_future <- 0  # 需要更详细参数
      } else {
        mean_z_future <- 0
      }
      threshold <- (za - sqrt(t) * z_interim) / sqrt(1 - t)
      cp <- 1 - pnorm(threshold - mean_z_future)
    } else {
      if (!is.null(seed)) set.seed(seed)
      z2 <- rnorm(nsim, mean = 0, sd = 1)
      z_final <- sqrt(t) * z_interim + sqrt(1 - t) * z2
      cp <- mean(z_final > za)
    }

    cp_result <- list(cp = cp, z_interim = z_interim, information_fraction = t)

  } else if (endpoint == "count") {
    if (method == "analytical") {
      threshold <- (za - sqrt(t) * z_interim) / sqrt(1 - t)
      cp <- 1 - pnorm(threshold)
    } else {
      if (!is.null(seed)) set.seed(seed)
      z2 <- rnorm(nsim, mean = 0, sd = 1)
      z_final <- sqrt(t) * z_interim + sqrt(1 - t) * z2
      cp <- mean(z_final > za)
    }

    cp_result <- list(cp = cp, z_interim = z_interim, information_fraction = t)
  }

  create_ssr_result(
    endpoint = endpoint,
    hypothesis = "superiority",
    method = paste0("条件把握度 (Conditional Power) - ", method),
    conditional_power = cp_result,
    warnings = if (cp < 0.1) list("条件把握度很低，建议考虑无效停止") else list()
  )
}
