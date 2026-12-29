# R/core/21_report_info_panel.R
#
# The collapsible information panel of the HTML reports.


#' Write an expandable information panel (blue "i", native <details>)
#'
#' Secondary explanation, one click away, with no JavaScript: <details> is
#' collapsed until opened and works offline, with the keyboard and with screen
#' readers. The summary carries a text label, not only the icon. Essential
#' caveats belong in visible text beside a panel, never only inside one.
#'
#' The markup is the same for every report; \code{class} names the stylesheet
#' rules a report writes for its own panels.
#'
#' @param title Short label shown after the icon (plain text, escaped).
#' @param body  Markdown or HTML text of the panel (character, pasted together).
#' @param class CSS class of the \code{<details>} element; the icon gets
#'   \code{<class>-icon}.
#' @return Invisibly NULL; called for the HTML it writes.
#' @examples
#' report_info_panel("How to read it", "<p>Each point is one sample.</p>")
report_info_panel <- function(title, body, class = "info-panel") {
    cat(sprintf("<details class=\"%s\"><summary><span class=\"%s-icon\" aria-hidden=\"true\">&#9432;</span> %s</summary>\n\n",
                class, class, htmltools::htmlEscape(title)))
    cat(paste(body, collapse = ""))
    cat("\n\n</details>\n\n")
    invisible(NULL)
}
