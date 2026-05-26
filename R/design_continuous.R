#' @title 连续型终点试验设计
#' @description 创建连续型终点（如血压变化、HbA1c变化、FEV1等）临床试验的
#'   样本量设计对象，支持优效性、非劣效和等效性检验。
#'
#' @param delta 预期治疗差异（均值差）。优效性时为预期差值，非劣效时为
#'   \code{delta - margin}，等效性时为预期差值。
#' @param sigma 终点标准差。设计时的假设值，可在期中通过盲态SSR更新。
#' @param alpha 显著性水平，默认 0.025（单侧）或 0.05（双侧）。
#' @param power 把握度，默认 0.9。
#' @param two.sided 逻辑值，是否双侧检验，默认 TRUE。
#' @param allocation 两组分配比例，默认 \code{c(1, 1)} 表示 1:1 随机。
#' @param hypothesis 假设类型：\code{"superiority"}（优效性）、
#'   \code{"noninferiority"}（非劣效）、\code{"equivalence"}（等效性）。
#' @param margin 非劣效或等效界值。非劣效时为正值界值，等效性时为对称界值。
#' @param dropout_rate 预期脱落率，默认 0（用于调整随机化样本量）。
#' @param n_max 每组最大允许样本量，默认 NULL 表示不限制。
#'
#' @details
#' 连续型终点两组比较的每组样本量公式（优效性）：
#' \deqn{n = \frac{\sigma^2 (z_{1-\alpha/2} + z_{1-\beta})^2}
#'   {\Delta^2} \left(\frac{1}{r_1} + \frac{1}{r_2}\right)}
#'
#' 非劣效检验的样本量公式：
#' \deqn{n = \frac{\sigma^2 (z_{1-\alpha} + z_{1-\beta})^2}
#'   {(\Delta - M)^2} \left(\frac{1}{r_1} + \frac{1}{r_2}\right)}
#' 其中 \eqn{M} 为非劣效界值。
#'
#' @references
#' Friedman LM, Furberg CD, DeMets DL, Reboussin DM, Granger CB.
#' \emph{Fundamentals of Clinical Trials}. 5th ed. Cham: Springer; 2015.
#'
#' @return 一个 \code{ssr_design} 对象（列表），包含以下元素：
#' \describe{
#'   \item{endpoint}{终点类型，\code{"continuous"}}
#'   \item{hypothesis}{假设类型}
#'   \item{delta}{预期治疗差异}
#'   \item{sigma}{设计标准差}
#'   \item{alpha}{显著性水平}
#'   \item{power}{把握度}
#'   \item{two.sided}{是否双侧}
#'   \item{allocation}{分配比例}
#'   \item{margin}{非劣效/等效界值}
#'   \item{dropout_rate}{脱落率}
#'   \item{n_per_group}{每组所需可评估样本量}
#'   \item{n_per_group_randomized}{考虑脱落后的每组随机化样本量}
#'   \item{n_total}{总样本量}
#'   \item{n_max}{最大允许样本量}
#' }
#'
#' @examples
#' # 优效性设计：预期均值差5，标准差12，90\%把握度
#' design1 <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#' design1
#'
#' # 非劣效设计：非劣效界值2，标准差10
#' design2 <- ssr_design_continuous(
#'   delta = 0, sigma = 10, hypothesis = "noninferiority",
#'   margin = 2, two.sided = FALSE, power = 0.8
#' )
#'
#' # 等效性设计
#' design3 <- ssr_design_continuous(
#'   delta = 0, sigma = 8, hypothesis = "equivalence",
#'   margin = 3, power = 0.8
#' )
#'
#' @export
ssr_design_continuous <- function(delta,
                                   sigma,
                                   alpha = 0.025,
                                   power = 0.9,
                                   two.sided = TRUE,
                                   allocation = c(1, 1),
                                   hypothesis = "superiority",
                                   margin = NULL,
                                   dropout_rate = 0,
                                   n_max = NULL) {

  # 输入验证
  validate_positive(sigma, "sigma（标准差）")
  validate_probability(1 - alpha, "1 - alpha")
  validate_probability(power, "power（把握度）")
  if (dropout_rate < 0 || dropout_rate >= 1) stop("dropout_rate 必须在 [0, 1) 之间")
  validate_hypothesis(hypothesis)

  # 根据假设类型计算有效效应量
  if (hypothesis == "superiority") {
    validate_positive(delta, "delta（优效性检验的预期治疗差异）")
    effect_delta <- delta

  } else if (hypothesis == "noninferiority") {
    if (is.null(margin) || margin <= 0) stop("非劣效检验需要指定正值 margin")
    effect_delta <- abs(delta) + margin
    two.sided <- FALSE

  } else if (hypothesis == "equivalence") {
    if (is.null(margin) || margin <= 0) stop("等效性检验需要指定正值 margin")
    effect_delta <- margin - abs(delta)
    if (effect_delta <= 0) stop("等效性检验中 margin 必须大于 |delta|")
  }

  n_per_group <- n_continuous_formula(
    delta = effect_delta, sigma = sigma,
    alpha = alpha, power = power, two.sided = two.sided,
    allocation = allocation
  )

  # 考虑脱落率
  n_randomized <- if (dropout_rate > 0) {
    ceiling(n_per_group / (1 - dropout_rate))
  } else {
    n_per_group
  }

  n_total <- n_randomized * sum(allocation) / allocation[1]

  design <- structure(
    list(
      endpoint = "continuous",
      hypothesis = hypothesis,
      delta = delta,
      sigma = sigma,
      alpha = alpha,
      power = power,
      two.sided = two.sided,
      allocation = allocation,
      margin = margin,
      dropout_rate = dropout_rate,
      n_per_group = n_per_group,
      n_per_group_randomized = n_randomized,
      n_total = n_total * 2 / sum(allocation) * allocation[1],
      n_max = n_max
    ),
    class = c("ssr_design_continuous", "ssr_design")
  )

  design
}

#' @export
print.ssr_design <- function(x, ...) {
  cat("\n试验设计 (Trial Design)\n")
  cat("------------------------\n")

  endpoint_labels <- c(
    continuous = "连续型终点",
    binary = "二分类终点",
    survival = "生存终点",
    count = "计数型终点",
    ordinal = "有序分类终点",
    longitudinal = "纵向终点"
  )
  hypothesis_labels <- c(
    superiority = "优效性",
    noninferiority = "非劣效",
    equivalence = "等效性"
  )

  cat(sprintf("  终点类型     : %s\n", endpoint_labels[x$endpoint]))
  cat(sprintf("  假设类型     : %s\n", hypothesis_labels[x$hypothesis]))
  cat(sprintf("  显著性水平   : %.4f (%s)\n", x$alpha,
              ifelse(x$two.sided, "双侧", "单侧")))
  cat(sprintf("  把握度       : %.1f%%\n", x$power * 100))
  cat(sprintf("  分配比例     : %s\n", paste(x$allocation, collapse = ":")))

  if (x$endpoint == "continuous") {
    cat(sprintf("  预期治疗差异 : %.2f\n", x$delta))
    cat(sprintf("  标准差       : %.2f\n", x$sigma))
    if (!is.null(x$margin)) cat(sprintf("  界值         : %.2f\n", x$margin))
  }

  cat(sprintf("  每组样本量   : %d\n", x$n_per_group))
  if (x$dropout_rate > 0) {
    cat(sprintf("  随机化样本量 : %d (脱落率 %.0f%%)\n",
                x$n_per_group_randomized, x$dropout_rate * 100))
  }
  if (!is.null(x$n_max)) {
    cat(sprintf("  最大样本量   : %d\n", x$n_max))
  }
  cat("\n")
  invisible(x)
}
