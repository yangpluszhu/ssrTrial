#' @title 生成样本量再估计报告
#' @description 为 ssr_result 对象生成格式化的分析报告，支持 HTML 和纯文本格式。
#'
#' @param result \code{ssr_result} 对象。
#' @param format 输出格式：\code{"text"}（纯文本，默认）、\code{"html"}。
#' @param file 输出文件路径。若为 NULL，输出到控制台。
#' @param title 报告标题，默认 "样本量再估计分析报告"。
#' @param include_details 是否包含详细参数，默认 TRUE。
#'
#' @return 无返回值，输出报告到控制台或文件。
#'
#' @examples
#' design <- ssr_design_continuous(delta = 5, sigma = 12, power = 0.9)
#' result <- ssr_blinded_continuous(design, sigma_interim = 15)
#'
#' # 输出到控制台
#' ssr_report(result)
#'
#' # 输出到 HTML 文件
#' \dontrun{
#' ssr_report(result, format = "html", file = "ssr_report.html")
#' }
#'
#' @export
ssr_report <- function(result, format = "text", file = NULL,
                        title = "样本量再估计分析报告",
                        include_details = TRUE) {

  if (!inherits(result, "ssr_result")) {
    stop("result 必须是 ssr_result 对象")
  }

  if (format == "html") {
    report_html(result, file, title, include_details)
  } else {
    report_text(result, file, title, include_details)
  }
}

#' 纯文本报告
#' @keywords internal
report_text <- function(result, file, title, include_details) {

  lines <- character()

  lines <- c(lines, "")
  lines <- c(lines, paste(rep("=", 60), collapse = ""))
  lines <- c(lines, paste0("  ", title))
  lines <- c(lines, paste(rep("=", 60), collapse = ""))
  lines <- c(lines, "")

  # 基本信息
  endpoint_labels <- c(
    continuous = "连续型终点", binary = "二分类终点",
    survival = "生存终点", count = "计数型终点",
    ordinal = "有序分类终点", longitudinal = "纵向终点",
    general = "通用"
  )

  lines <- c(lines, "【基本信息】")
  lines <- c(lines, sprintf("  终点类型       : %s", endpoint_labels[result$endpoint]))
  lines <- c(lines, sprintf("  假设类型       : %s", result$hypothesis))
  lines <- c(lines, sprintf("  分析方法       : %s", result$method))
  lines <- c(lines, sprintf("  分析时间       : %s", result$audit_trail$timestamp))
  lines <- c(lines, "")

  # 原始设计
  if (include_details && !is.null(result$design_original)) {
    lines <- c(lines, "【原始设计参数】")
    des <- result$design_original
    for (nm in names(des)) {
      val <- des[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        lines <- c(lines, sprintf("  %-18s: %s", nm, format(val, digits = 4)))
      } else if (is.character(val) || is.logical(val)) {
        lines <- c(lines, sprintf("  %-18s: %s", nm, val))
      }
    }
    lines <- c(lines, "")
  }

  # 中期数据摘要
  if (include_details && !is.null(result$interim_summary)) {
    lines <- c(lines, "【中期数据摘要】")
    is <- result$interim_summary
    for (nm in names(is)) {
      val <- is[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        lines <- c(lines, sprintf("  %-18s: %s", nm, format(val, digits = 4)))
      }
    }
    lines <- c(lines, "")
  }

  # 干扰参数估计
  if (include_details && !is.null(result$nuisance_estimates)) {
    lines <- c(lines, "【中期参数估计】")
    ne <- result$nuisance_estimates
    for (nm in names(ne)) {
      val <- ne[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        lines <- c(lines, sprintf("  %-18s: %.4f", nm, val))
      }
    }
    lines <- c(lines, "")
  }

  # 条件把握度
  if (!is.null(result$conditional_power)) {
    lines <- c(lines, "【条件把握度】")
    cp <- result$conditional_power
    if (is.list(cp)) {
      for (nm in names(cp)) {
        val <- cp[[nm]]
        if (is.numeric(val) && length(val) == 1) {
          lines <- c(lines, sprintf("  %-18s: %.2f%%", nm, val * 100))
        } else if (is.character(val)) {
          lines <- c(lines, sprintf("  %-18s: %s", nm, val))
        }
      }
    }
    lines <- c(lines, "")
  }

  # 推荐调整
  lines <- c(lines, "【推荐调整】")
  if (!is.null(result$recommended_n)) {
    if (is.list(result$recommended_n)) {
      for (nm in names(result$recommended_n)) {
        val <- result$recommended_n[[nm]]
        if (!is.null(val) && !is.na(val)) {
          lines <- c(lines, sprintf("  %-18s: %s", nm, val))
        }
      }
    } else {
      lines <- c(lines, sprintf("  推荐每组样本量   : %d", result$recommended_n))
    }
  }
  if (!is.null(result$recommended_events)) {
    lines <- c(lines, sprintf("  推荐目标事件数   : %d", result$recommended_events))
  }
  if (!is.null(result$recommended_exposure)) {
    lines <- c(lines, sprintf("  推荐每组暴露人年 : %.1f", result$recommended_exposure))
  }
  lines <- c(lines, sprintf("  决策             : %s", result$decision_label))
  lines <- c(lines, "")

  # 警告
  if (length(result$warnings) > 0) {
    lines <- c(lines, "【警告】")
    for (w in result$warnings) {
      lines <- c(lines, sprintf("  ! %s", w))
    }
    lines <- c(lines, "")
  }

  # 审计
  if (include_details) {
    lines <- c(lines, "【审计追踪】")
    at <- result$audit_trail
    for (nm in names(at)) {
      lines <- c(lines, sprintf("  %-18s: %s", nm, at[[nm]]))
    }
    lines <- c(lines, "")
  }

  lines <- c(lines, paste(rep("=", 60), collapse = ""))

  report_text <- paste(lines, collapse = "\n")

  if (!is.null(file)) {
    writeLines(report_text, file, useBytes = TRUE)
    cat(sprintf("报告已保存至: %s\n", file))
  } else {
    cat(report_text)
  }

  invisible(result)
}

#' HTML 报告
#' @keywords internal
report_html <- function(result, file, title, include_details) {
  html_lines <- character()

  html_lines <- c(html_lines, "<!DOCTYPE html>")
  html_lines <- c(html_lines, "<html><head><meta charset='UTF-8'>")
  html_lines <- c(html_lines, "<style>")
  html_lines <- c(html_lines, "body { font-family: 'Microsoft YaHei', sans-serif; margin: 40px; }")
  html_lines <- c(html_lines, "h1 { color: #2166AC; border-bottom: 2px solid #2166AC; }")
  html_lines <- c(html_lines, "h2 { color: #333; margin-top: 30px; }")
  html_lines <- c(html_lines, "table { border-collapse: collapse; width: 100%; }")
  html_lines <- c(html_lines, "td, th { border: 1px solid #ddd; padding: 8px; text-align: left; }")
  html_lines <- c(html_lines, "th { background-color: #2166AC; color: white; }")
  html_lines <- c(html_lines, ".warning { color: #B2182B; font-weight: bold; }")
  html_lines <- c(html_lines, "</style></head><body>")

  html_lines <- c(html_lines, paste0("<h1>", title, "</h1>"))
  html_lines <- c(html_lines, paste0("<p>分析时间: ", result$audit_trail$timestamp, "</p>"))

  html_lines <- c(html_lines, "<h2>基本信息</h2>")
  html_lines <- c(html_lines, "<table>")
  html_lines <- c(html_lines, row_html("终点类型", result$endpoint))
  html_lines <- c(html_lines, row_html("假设类型", result$hypothesis))
  html_lines <- c(html_lines, row_html("分析方法", result$method))
  html_lines <- c(html_lines, row_html("决策", result$decision_label))
  html_lines <- c(html_lines, "</table>")

  if (!is.null(result$conditional_power) && is.list(result$conditional_power)) {
    html_lines <- c(html_lines, "<h2>条件把握度</h2>")
    html_lines <- c(html_lines, "<table>")
    for (nm in names(result$conditional_power)) {
      val <- result$conditional_power[[nm]]
      if (is.numeric(val) && length(val) == 1) {
        html_lines <- c(html_lines, row_html(nm, paste0(round(val * 100, 2), "%")))
      }
    }
    html_lines <- c(html_lines, "</table>")
  }

  if (length(result$warnings) > 0) {
    html_lines <- c(html_lines, "<h2>警告</h2><ul>")
    for (w in result$warnings) {
      html_lines <- c(html_lines, paste0("<li class='warning'>", w, "</li>"))
    }
    html_lines <- c(html_lines, "</ul>")
  }

  html_lines <- c(html_lines, "</body></html>")

  html_content <- paste(html_lines, collapse = "\n")

  if (!is.null(file)) {
    writeLines(html_content, file, useBytes = TRUE)
    cat(sprintf("HTML 报告已保存至: %s\n", file))
  } else {
    cat(html_content)
  }

  invisible(result)
}

#' HTML 行生成
#' @keywords internal
row_html <- function(name, value) {
  paste0("<tr><td>", name, "</td><td>", value, "</td></tr>")
}
