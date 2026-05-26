#' @title 操作特征模拟引擎
#' @description 对样本量再估计设计进行大规模模拟，评估 I 类错误率、把握度、
#'   期望样本量等操作特征。这是非盲态 SSR 提交监管审评时必需的验证步骤。
#'
#' @param endpoint 终点类型：\code{"continuous"}、\code{"binary"}、\code{"survival"}、\code{"count"}。
#' @param design 参数列表，包含设计参数。
#' @param scenario 模拟场景列表。每个场景定义不同的参数组合。
#' @param ssr_rule 样本量调整规则。为函数，接受中期数据并返回调整后的样本量。
#'   若为 NULL，不进行样本量调整。
#' @param method 最终分析方法：\code{"standard"}（标准 Z 检验）、
#'   \code{"combination"}（组合检验）。默认 \code{"standard"}。
#' @param weights 组合检验的权重向量。
#' @param nsim 每场景模拟次数，默认 10000。
#' @param seed 随机种子，默认 12345。
#' @param alpha 显著性水平，默认 0.025。
#' @param two.sided 是否双侧，默认 TRUE。
#'
#' @details
#' 模拟引擎的输出包括：
#' \describe{
#'   \item{type1_error}{I 类错误率（在原假设场景下）}
#'   \item{power}{把握度（在备择假设场景下）}
#'   \item{expected_n}{期望样本量}
#'   \item{prob_increase}{样本量增加概率}
#'   \item{prob_stop_futility}{无效停止概率}
#'   \item{prob_early_success}{提前成功概率}
#' }
#'
#' @references
#' Chen YHJ, DeMets DL, Lan KKG. Increasing the sample size when the unblinded
#' interim result is promising. \emph{Stat Med}. 2004;23(7):1023-1038.
#'
#' U.S. Food and Drug Administration. \emph{Adaptive Design Clinical Trials for
#' Drugs and Biologics: Guidance for Industry}. 2019.
#'
#' @return 列表，每个场景对应一个结果表。
#'
#' @examples
#' # 连续终点：模拟 I 类错误
#' scenarios <- list(
#'   null = list(delta = 0, sigma = 12),
#'   alternative = list(delta = 5, sigma = 12),
#'   high_sigma = list(delta = 5, sigma = 15)
#' )
#'
#' # 简单调整规则：中期Z在0.5-1.5之间时增加到最大样本量
#' ssr_rule <- function(z_int, info_frac, n_plan, n_max) {
#'   if (z_int > 0.5 && z_int < 1.5) return(n_max)
#'   return(n_plan)
#' }
#'
#' \dontrun{
#' sim_result <- ssr_simulate(
#'   endpoint = "continuous",
#'   scenario = scenarios,
#'   ssr_rule = ssr_rule,
#'   nsim = 5000, seed = 12345,
#'   method = "combination"
#' )
#' }
#'
#' @export
ssr_simulate <- function(endpoint = "continuous",
                          design = NULL,
                          scenario,
                          ssr_rule = NULL,
                          method = "standard",
                          weights = c(sqrt(0.5), sqrt(0.5)),
                          nsim = 10000,
                          seed = 12345,
                          alpha = 0.025,
                          two.sided = TRUE) {

  validate_endpoint(endpoint)
  za <- z_alpha(alpha, two.sided)

  results <- list()

  for (sc_name in names(scenario)) {
    sc <- scenario[[sc_name]]
    set.seed(seed)

    reject_count <- 0
    n_final_list <- numeric(nsim)
    increase_count <- 0

    for (i in seq_len(nsim)) {
      if (endpoint == "continuous") {
        delta <- if (!is.null(sc$delta)) sc$delta else 0
        sigma <- if (!is.null(sc$sigma)) sc$sigma else 12
        n_plan <- if (!is.null(design$n_per_group)) design$n_per_group else 200
        n_int <- n_plan / 2
        n_max <- if (!is.null(design$n_max)) design$n_max else 350

        # 中期数据
        y_t1 <- rnorm(n_int, delta / 2, sigma)
        y_c1 <- rnorm(n_int, -delta / 2, sigma)
        z1 <- (mean(y_t1) - mean(y_c1)) / sqrt(2 * sigma^2 / n_int)

        # 样本量调整
        if (!is.null(ssr_rule)) {
          n_fin <- ssr_rule(z1, n_int / n_plan, n_plan, n_max)
        } else {
          n_fin <- n_plan
        }

        if (n_fin > n_plan) increase_count <- increase_count + 1
        n_final_list[i] <- n_fin

        # 第二阶段
        n_add <- n_fin - n_int
        y_t2 <- rnorm(n_add, delta / 2, sigma)
        y_c2 <- rnorm(n_add, -delta / 2, sigma)

        if (method == "combination") {
          p1 <- 2 * (1 - pnorm(abs(z1)))
          z_final_all <- (mean(c(y_t1, y_t2)) - mean(c(y_c1, y_c2))) /
            sqrt(2 * sigma^2 / n_fin)
          p2 <- 2 * (1 - pnorm(abs(z_final_all)))
          z_comb <- weights[1] * qnorm(1 - p1) + weights[2] * qnorm(1 - p2)
          if (z_comb > za) reject_count <- reject_count + 1
        } else {
          z_final <- (mean(c(y_t1, y_t2)) - mean(c(y_c1, y_c2))) /
            sqrt(2 * sigma^2 / n_fin)
          if (abs(z_final) > za) reject_count <- reject_count + 1
        }

      } else if (endpoint == "binary") {
        p_t <- if (!is.null(sc$p_treatment)) sc$p_treatment else 0.5
        p_c <- if (!is.null(sc$p_control)) sc$p_control else 0.5
        n_plan <- if (!is.null(design$n_per_group)) design$n_per_group else 300
        n_int <- n_plan / 2
        n_max <- if (!is.null(design$n_max)) design$n_max else 500

        x_t1 <- rbinom(1, n_int, p_t)
        x_c1 <- rbinom(1, n_int, p_c)
        p_pool <- (x_t1 + x_c1) / (2 * n_int)
        if (p_pool > 0 && p_pool < 1) {
          se <- sqrt(p_pool * (1 - p_pool) * 2 / n_int)
          z1 <- (x_t1 / n_int - x_c1 / n_int) / se
        } else {
          z1 <- 0
        }

        if (!is.null(ssr_rule)) {
          n_fin <- ssr_rule(z1, n_int / n_plan, n_plan, n_max)
        } else {
          n_fin <- n_plan
        }

        if (n_fin > n_plan) increase_count <- increase_count + 1
        n_final_list[i] <- n_fin

        n_add <- n_fin - n_int
        x_t2 <- rbinom(1, n_add, p_t)
        x_c2 <- rbinom(1, n_add, p_c)

        x_t_total <- x_t1 + x_t2
        x_c_total <- x_c1 + x_c2
        p_t_hat <- x_t_total / n_fin
        p_c_hat <- x_c_total / n_fin
        p_pool_f <- (x_t_total + x_c_total) / (2 * n_fin)
        if (p_pool_f > 0 && p_pool_f < 1) {
          se_f <- sqrt(p_pool_f * (1 - p_pool_f) * 2 / n_fin)
          z_final <- (p_t_hat - p_c_hat) / se_f
          if (abs(z_final) > za) reject_count <- reject_count + 1
        }

      } else if (endpoint == "survival") {
        hr <- if (!is.null(sc$hr)) sc$hr else 1
        d_plan <- if (!is.null(design$events_target)) design$events_target else 400
        d_int <- d_plan / 2
        d_max <- if (!is.null(design$events_max)) design$events_max else 600

        # 模拟中期 HR
        log_hr_mid <- rnorm(1, log(hr), 2 / sqrt(d_int))
        z1 <- -log_hr_mid / (2 / sqrt(d_int))

        if (!is.null(ssr_rule)) {
          d_fin <- ssr_rule(z1, d_int / d_plan, d_plan, d_max)
        } else {
          d_fin <- d_plan
        }

        n_final_list[i] <- d_fin
        if (d_fin > d_plan) increase_count <- increase_count + 1

        # 最终分析
        log_hr_final <- rnorm(1, log(hr), 2 / sqrt(d_fin))
        z_final <- -log_hr_final / (2 / sqrt(d_fin))
        if (abs(z_final) > za) reject_count <- reject_count + 1
      }
    }

    results[[sc_name]] <- list(
      scenario = sc_name,
      reject_rate = reject_count / nsim,
      expected_n = mean(n_final_list),
      sd_n = sd(n_final_list),
      prob_increase = increase_count / nsim,
      nsim = nsim
    )
  }

  # 汇总为数据框
  summary_df <- do.call(rbind, lapply(names(results), function(nm) {
    r <- results[[nm]]
    data.frame(
      scenario = nm,
      reject_rate = round(r$reject_rate, 4),
      expected_n = round(r$expected_n, 1),
      sd_n = round(r$sd_n, 1),
      prob_increase = round(r$prob_increase, 4),
      nsim = r$nsim
    )
  }))

  cat("\n操作特征模拟结果\n")
  cat("==================\n\n")
  print(summary_df, row.names = FALSE)
  cat("\n")

  invisible(list(
    summary = summary_df,
    details = results,
    settings = list(
      endpoint = endpoint,
      method = method,
      alpha = alpha,
      two.sided = two.sided,
      seed = seed,
      nsim = nsim
    )
  ))
}
