#' @title 有序分类终点试验设计
#' @description 创建有序分类终点（如mRS评分、WHO临床改善等级、Likert评分等）
#'   临床试验的设计对象。样本量通过模拟方法估计。
#'
#' @param prob_control 对照组各等级概率向量。如 \code{c(0.08, 0.18, 0.30, 0.27, 0.17)}。
#' @param prob_treatment 试验组各等级概率向量。
#' @param common_odds_ratio 共同优势比（common odds ratio）。若提供，则基于对照组分布和
#'   优势比生成试验组分布。
#' @param test 检验方法：\code{"wilcoxon"}（Wilcoxon秩和检验，默认）、
#'   \code{"proportional_odds"}（比例优势模型）。
#' @param alpha 显著性水平，默认 0.025。
#' @param power 把握度，默认 0.9。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param allocation 分配比例，默认 c(1, 1)。
#' @param n_max 最大样本量，默认 NULL。
#' @param nsim 模拟次数，默认 10000。
#' @param seed 随机种子，默认 NULL。
#'
#' @details
#' 有序分类终点没有简单的闭式样本量公式，通常通过模拟方法估计。
#'
#' 概率优越性（probability of superiority）定义为：
#' \deqn{PS = P(Y_T < Y_C) + 0.5 \times P(Y_T = Y_C)}
#'
#' 若分数越低越好，则 PS > 0.5 表示试验组更优。
#'
#' @references
#' Whitehead J. Sample size calculations for ordered categorical data.
#' \emph{Stat Med}. 1993;12(24):2257-2271.
#'
#' @return \code{ssr_design} 对象。
#'
#' @examples
#' # mRS 评分设计：5个等级，越低越好
#' prob_c <- c(0.08, 0.18, 0.30, 0.27, 0.17)
#' prob_t <- c(0.13, 0.24, 0.30, 0.22, 0.11)
#'
#' design <- ssr_design_ordinal(
#'   prob_control = prob_c,
#'   prob_treatment = prob_t,
#'   power = 0.9, nsim = 5000
#' )
#' design
#'
#' @export
ssr_design_ordinal <- function(prob_control,
                                prob_treatment = NULL,
                                common_odds_ratio = NULL,
                                test = "wilcoxon",
                                alpha = 0.025,
                                power = 0.9,
                                two.sided = TRUE,
                                allocation = c(1, 1),
                                n_max = NULL,
                                nsim = 10000,
                                seed = NULL) {

  if (abs(sum(prob_control) - 1) > 1e-6) stop("prob_control 之和必须为 1")

  if (is.null(prob_treatment) && !is.null(common_odds_ratio)) {
    # 基于 common odds ratio 生成试验组分布
    prob_treatment <- prob_control * common_odds_ratio
    prob_treatment <- prob_treatment / sum(prob_treatment)
  }

  if (is.null(prob_treatment)) stop("必须提供 prob_treatment 或 common_odds_ratio")
  if (abs(sum(prob_treatment) - 1) > 1e-6) stop("prob_treatment 之和必须为 1")
  if (length(prob_control) != length(prob_treatment)) stop("两组概率向量长度必须相同")

  valid_tests <- c("wilcoxon", "proportional_odds")
  if (!test %in% valid_tests) stop(paste0("test 必须是: ", paste(valid_tests, collapse = ", ")))

  # 计算概率优越性
  ps <- prob_superiority_calc(prob_treatment, prob_control)

  # 通过模拟确定样本量
  if (!is.null(seed)) set.seed(seed)

  k <- length(prob_control)
  n_per_group <- NULL

  # 搜索样本量
  candidate_n <- seq(50, 1000, by = 25)

  for (n_cand in candidate_n) {
    pvals <- replicate(nsim, {
      y_t <- sample(seq_len(k), n_cand, replace = TRUE, prob = prob_treatment)
      y_c <- sample(seq_len(k), n_cand, replace = TRUE, prob = prob_control)

      if (test == "wilcoxon") {
        wilcox.test(y_t, y_c, alternative = "less", exact = FALSE)$p.value
      } else {
        dat <- data.frame(
          y = ordered(c(y_t, y_c)),
          trt = rep(c(1, 0), each = n_cand)
        )
        fit <- tryCatch(
          MASS::polr(y ~ trt, data = dat, Hess = TRUE),
          error = function(e) NULL
        )
        if (is.null(fit)) return(1)
        coef_fit <- coef(fit)["trt"]
        se_fit <- sqrt(vcov(fit)["trt", "trt"])
        if (is.na(se_fit) || se_fit == 0) return(1)
        z_stat <- coef_fit / se_fit
        2 * (1 - pnorm(abs(z_stat)))
      }
    })

    emp_power <- mean(pvals < alpha)
    if (emp_power >= power) {
      n_per_group <- n_cand
      break
    }
  }

  if (is.null(n_per_group)) {
    n_per_group <- max(candidate_n)
    warning("在搜索范围内未达到目标把握度，请增大 n_max 或调整效应量")
  }

  design <- structure(
    list(
      endpoint = "ordinal",
      hypothesis = "superiority",
      prob_control = prob_control,
      prob_treatment = prob_treatment,
      n_categories = k,
      common_odds_ratio = common_odds_ratio,
      probability_superiority = ps,
      test = test,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      n_per_group = n_per_group,
      n_total = n_per_group * 2,
      n_max = n_max,
      nsim = nsim
    ),
    class = c("ssr_design_ordinal", "ssr_design")
  )

  design
}

#' @export
print.ssr_design_ordinal <- function(x, ...) {
  cat("\n试验设计 (Trial Design) - 有序分类终点\n")
  cat("----------------------------------------\n")
  cat(sprintf("  等级数         : %d\n", x$n_categories))
  cat(sprintf("  检验方法       : %s\n", x$test))
  cat(sprintf("  概率优越性     : %.3f\n", x$probability_superiority))
  if (!is.null(x$common_odds_ratio)) {
    cat(sprintf("  共同优势比     : %.3f\n", x$common_odds_ratio))
  }
  cat(sprintf("  每组样本量     : %d\n", x$n_per_group))
  cat(sprintf("  模拟次数       : %d\n", x$nsim))
  cat("\n  对照组等级分布 : ")
  cat(sprintf("%.2f ", x$prob_control), "\n")
  cat("  试验组等级分布 : ")
  cat(sprintf("%.2f ", x$prob_treatment), "\n")
  cat("\n")
  invisible(x)
}
