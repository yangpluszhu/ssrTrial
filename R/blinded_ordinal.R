#' @title 有序分类终点盲态等级分布再估计
#' @description 在不揭盲的情况下，利用中期数据更新总体各等级比例，
#'   并基于模拟方法重新评估所需样本量。
#'
#' @param design 由 \code{ssr_design_ordinal()} 创建的设计对象。
#' @param overall_probs_interim 中期盲态各等级总体比例向量。
#' @param n_interim 中期已入组总样本量。
#' @param n_max 每组最大样本量，默认 NULL。
#' @param nsim 模拟次数，默认 5000。
#' @param seed 随机种子，默认 NULL。
#'
#' @details
#' 盲态下不比较组间差异，只更新总体等级分布：
#' \deqn{\hat{p}_1, \hat{p}_2, \ldots, \hat{p}_K}
#'
#' 假设原设计效应量（如共同优势比或等级分布移动模式）保持不变，
#' 结合更新后的总体分布，通过模拟重新估计所需样本量。
#'
#' @references
#' Whitehead J. Sample size calculations for ordered categorical data.
#' \emph{Stat Med}. 1993;12(24):2257-2271.
#'
#' @return \code{ssr_result} 对象。
#'
#' @examples
#' prob_c <- c(0.08, 0.18, 0.30, 0.27, 0.17)
#' prob_t <- c(0.13, 0.24, 0.30, 0.22, 0.11)
#' design <- ssr_design_ordinal(prob_control = prob_c, prob_treatment = prob_t,
#'                                power = 0.9, nsim = 3000)
#'
#' # 中期总体分布
#' probs_overall <- c(0.10, 0.21, 0.30, 0.25, 0.14)
#' result <- ssr_blinded_ordinal(design, overall_probs_interim = probs_overall,
#'                                nsim = 2000)
#' result
#'
#' @export
ssr_blinded_ordinal <- function(design,
                                 overall_probs_interim,
                                 n_interim = NULL,
                                 n_max = NULL,
                                 nsim = 5000,
                                 seed = NULL) {

  if (!inherits(design, "ssr_design_ordinal")) {
    stop("design 必须是由 ssr_design_ordinal() 创建的设计对象")
  }

  if (abs(sum(overall_probs_interim) - 1) > 1e-6) {
    stop("overall_probs_interim 之和必须为 1")
  }

  if (length(overall_probs_interim) != design$n_categories) {
    stop("中期等级数与设计不一致")
  }

  if (is.null(n_max)) n_max <- design$n_max

  n_old <- design$n_per_group

  # 基于总体分布和原设计效应量推断两组分布
  # 简化方法：假设原设计的两组分布模式不变，按比例调整
  prob_c_design <- design$prob_control
  prob_t_design <- design$prob_treatment

  # 计算设计中的分布移动方向
  prob_c_new <- overall_probs_interim + (prob_c_design - (prob_c_design + prob_t_design) / 2)
  prob_t_new <- overall_probs_interim + (prob_t_design - (prob_c_design + prob_t_design) / 2)

  # 确保概率有效
  prob_c_new <- pmax(prob_c_new, 1e-6)
  prob_t_new <- pmax(prob_t_new, 1e-6)
  prob_c_new <- prob_c_new / sum(prob_c_new)
  prob_t_new <- prob_t_new / sum(prob_t_new)

  # 通过模拟确定新样本量
  if (!is.null(seed)) set.seed(seed)

  k <- length(prob_c_new)
  alpha <- design$alpha
  n_new <- NULL

  candidate_n <- seq(50, 1000, by = 25)
  for (n_cand in candidate_n) {
    pvals <- replicate(nsim, {
      y_t <- sample(seq_len(k), n_cand, replace = TRUE, prob = prob_t_new)
      y_c <- sample(seq_len(k), n_cand, replace = TRUE, prob = prob_c_new)
      wilcox.test(y_t, y_c, alternative = "less", exact = FALSE)$p.value
    })
    if (mean(pvals < alpha) >= design$power) {
      n_new <- n_cand
      break
    }
  }

  if (is.null(n_new)) {
    n_new <- max(candidate_n)
    warning("在搜索范围内未达到目标把握度")
  }

  decision <- "no_change"
  warnings <- list()

  if (n_new > n_old) {
    decision <- "increase"
    if (!is.null(n_max) && n_new > n_max) {
      n_new <- n_max
      warnings <- c(warnings, paste0("样本量已限制为最大值 ", n_max))
    }
  }

  ps_new <- prob_superiority_calc(prob_t_new, prob_c_new)

  create_ssr_result(
    endpoint = "ordinal",
    hypothesis = design$hypothesis,
    method = "盲态等级分布再估计 (Blinded Distribution Re-estimation)",
    design_original = list(
      n_per_group = n_old,
      prob_control = prob_c_design,
      prob_treatment = prob_t_design
    ),
    interim_summary = list(
      n_interim = n_interim %||% NA,
      overall_probs = overall_probs_interim
    ),
    nuisance_estimates = list(
      prob_control_updated = prob_c_new,
      prob_treatment_updated = prob_t_new,
      probability_superiority = ps_new
    ),
    recommended_n = n_new,
    decision = decision,
    warnings = warnings
  )
}
