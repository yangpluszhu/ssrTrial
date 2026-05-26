#' @title 纵向/重复测量终点试验设计
#' @description 创建纵向终点（如多次HbA1c测量、ADAS-Cog评分、eGFR斜率等）
#'   临床试验的设计对象。
#'
#' @param delta 预期治疗差异（主要时间点的均值差或斜率差）。
#' @param sigma 残差标准差（基线调整后的标准差或 ANCOVA 残差标准差）。
#' @param correlation 访视间相关系数，默认 0.5。用于 MMRM 设计。
#' @param n_visits 访视次数（含基线），默认 3。
#' @param primary_visit 主要分析访视编号（从1开始），默认为末次访视。
#' @param model 分析模型：\code{"ancova"}（ANCOVA，默认）、\code{"mmrm"}（MMRM）、
#'   \code{"slope"}（斜率模型）。
#' @param baseline_r2 基线与终点的决定系数 R^2，用于 ANCOVA 设计。默认 0。
#' @param alpha 显著性水平，默认 0.025。
#' @param power 把握度，默认 0.9。
#' @param two.sided 是否双侧检验，默认 TRUE。
#' @param allocation 分配比例，默认 c(1, 1)。
#' @param hypothesis 假设类型。
#' @param dropout_rate 脱落率（末次访视前退出比例），默认 0。
#' @param dropout_pattern 脱落模式：\code{"uniform"}（均匀分布，默认）、\code{"increasing"}。
#' @param n_max 最大样本量，默认 NULL。
#'
#' @details
#' ANCOVA 模型下样本量基于残差方差：
#' \deqn{n = \frac{2 \sigma_{resid}^2 (z_\alpha + z_\beta)^2}{\Delta^2}}
#' 其中 \eqn{\sigma_{resid}^2 = \sigma^2 (1 - R^2)}，\eqn{R^2} 为基线解释度。
#'
#' MMRM 模型下有效样本量受访视间相关性和缺失模式影响。简化近似：
#' \deqn{n_{MMRM} \approx n_{ANCOVA} \times \frac{1}{\text{efficiency factor}}}
#'
#' @references
#' Mallinckrodt CH, Lane PW, Schnell D, Peng Y, Mancuso JP. Recommendations for
#' the primary analysis of continuous endpoints in longitudinal clinical trials.
#' \emph{Drug Inf J}. 2008;42(4):303-319.
#'
#' Lu K, Luo X, Chen PY. Sample size estimation for repeated measures analysis in
#' randomized clinical trials with missing data. \emph{Int J Biostat}.
#' 2008;4(1):Article 9.
#'
#' @return \code{ssr_design} 对象。
#'
#' @examples
#' # ANCOVA 设计：预期差值3，残差标准差6.5
#' design1 <- ssr_design_longitudinal(
#'   delta = 3, sigma = 6.5, model = "ancova",
#'   baseline_r2 = 0.3, power = 0.9
#' )
#' design1
#'
#' # MMRM 设计：4次访视，相关系数0.6
#' design2 <- ssr_design_longitudinal(
#'   delta = 2.5, sigma = 7, model = "mmrm",
#'   n_visits = 4, correlation = 0.6,
#'   dropout_rate = 0.15, power = 0.9
#' )
#'
#' @export
ssr_design_longitudinal <- function(delta,
                                     sigma,
                                     correlation = 0.5,
                                     n_visits = 3,
                                     primary_visit = NULL,
                                     model = "ancova",
                                     baseline_r2 = 0,
                                     alpha = 0.025,
                                     power = 0.9,
                                     two.sided = TRUE,
                                     allocation = c(1, 1),
                                     hypothesis = "superiority",
                                     dropout_rate = 0,
                                     dropout_pattern = "uniform",
                                     n_max = NULL) {

  validate_positive(delta, "delta")
  validate_positive(sigma, "sigma")
  if (correlation < 0 || correlation >= 1) stop("correlation 必须在 [0, 1) 之间")
  if (n_visits < 2) stop("n_visits 至少为 2")

  valid_models <- c("ancova", "mmrm", "slope")
  if (!model %in% valid_models) stop(paste0("model 必须是: ", paste(valid_models, collapse = ", ")))

  if (is.null(primary_visit)) primary_visit <- n_visits

  # 计算有效残差标准差
  if (model == "ancova") {
    sigma_resid <- sigma * sqrt(1 - baseline_r2)
  } else if (model == "mmrm") {
    # MMRM 有效信息量近似
    # 简化：假设复合对称相关结构
    sigma_resid <- sigma / sqrt(1 + (n_visits - 1) * correlation)
    sigma_resid <- sigma  # 回到简单近似，用sigma作为残差SD
    # MMRM 效率因子近似
    v <- n_visits
    rho <- correlation
    eff_factor <- (1 - rho) / (1 + (v - 1) * rho) * v
    sigma_resid <- sigma / sqrt(eff_factor)
  } else if (model == "slope") {
    # 斜率模型方差
    sigma_resid <- sigma * sqrt(12 / (n_visits * (n_visits^2 - 1)))
  }

  n_per_group <- n_continuous_formula(
    delta = delta, sigma = sigma_resid,
    alpha = alpha, power = power, two.sided = two.sided,
    allocation = allocation
  )

  # 考虑脱落率
  if (dropout_rate > 0) {
    # 有效样本比例
    if (dropout_pattern == "uniform") {
      avg_followup <- 1 - dropout_rate / 2
    } else {
      avg_followup <- 1 - dropout_rate * 0.6  # increasing pattern
    }
    n_per_group_adj <- ceiling(n_per_group / avg_followup)
  } else {
    n_per_group_adj <- n_per_group
  }

  n_randomized <- ceiling(n_per_group_adj / (1 - dropout_rate * 0.5))

  design <- structure(
    list(
      endpoint = "longitudinal",
      hypothesis = hypothesis,
      delta = delta,
      sigma = sigma,
      sigma_resid = sigma_resid,
      correlation = correlation,
      n_visits = n_visits,
      primary_visit = primary_visit,
      model = model,
      baseline_r2 = baseline_r2,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      dropout_rate = dropout_rate,
      dropout_pattern = dropout_pattern,
      n_per_group = n_per_group,
      n_per_group_adjusted = n_per_group_adj,
      n_per_group_randomized = n_randomized,
      n_total = n_randomized * 2,
      n_max = n_max
    ),
    class = c("ssr_design_longitudinal", "ssr_design")
  )

  design
}

#' @export
print.ssr_design_longitudinal <- function(x, ...) {
  cat("\n试验设计 (Trial Design) - 纵向终点\n")
  cat("------------------------------------\n")
  cat(sprintf("  分析模型       : %s\n", toupper(x$model)))
  cat(sprintf("  访视次数       : %d\n", x$n_visits))
  cat(sprintf("  主要分析访视   : %d\n", x$primary_visit))
  cat(sprintf("  预期治疗差异   : %.2f\n", x$delta))
  cat(sprintf("  终点标准差     : %.2f\n", x$sigma))
  cat(sprintf("  残差标准差     : %.2f\n", x$sigma_resid))
  if (x$model == "mmrm") {
    cat(sprintf("  访视间相关     : %.2f\n", x$correlation))
  }
  if (x$baseline_r2 > 0) {
    cat(sprintf("  基线R^2        : %.2f\n", x$baseline_r2))
  }
  cat(sprintf("  每组样本量     : %d\n", x$n_per_group))
  if (x$dropout_rate > 0) {
    cat(sprintf("  调整后样本量   : %d (脱落率 %.0f%%)\n",
                x$n_per_group_adjusted, x$dropout_rate * 100))
  }
  cat("\n")
  invisible(x)
}
