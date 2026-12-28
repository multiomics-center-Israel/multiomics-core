#' Project Overview helpers
#'
#' Turn the configured project notes (`project.user_notes`) into the HTML
#' shown as the report's Project Overview. Notes are shown as written.

#' Project Overview HTML from the configured project notes
#'
#' The report-side reading of `project.user_notes`, which the config
#' templates document as "appears in report as Project Overview". Notes are
#' shown as written: HTML-escaped, with each line break kept.
#'
#' @param user_notes The `config$project$user_notes` value (a string, possibly
#'   spanning several lines, or `NULL`).
#' @return An HTML string, or `NULL` when there are no notes to show, so the
#'   caller can leave the section out rather than render it empty.
#' @examples
#' project_notes_html("Line one\nLine two")
#' project_notes_html("   ")  # NULL
project_notes_html <- function(user_notes) {
  if (!is.character(user_notes)) return(NULL)
  user_notes <- user_notes[!is.na(user_notes)]
  if (length(user_notes) == 0) return(NULL)
  # A YAML list of lines is one note; Windows line endings would leave a stray
  # carriage return before every <br>.
  notes <- trimws(gsub("\r\n?", "\n", paste(user_notes, collapse = "\n")))
  if (!nzchar(notes)) return(NULL)
  wrap_notes_html(notes)
}

#' Wrap plain text notes into styled HTML
#'
#' @param text Plain text to wrap
#' @return HTML string
wrap_notes_html <- function(text) {
  # Convert newlines to <br> for display
  html_text <- gsub("\n", "<br>\n", htmltools::htmlEscape(text))
  sprintf(
    '<div class="project-overview-box" style="background:#f8f9fa; border-left:4px solid #4a90d9; padding:16px 20px; border-radius:6px; margin-bottom:20px; font-size:14px; line-height:1.7; color:#333;">%s</div>',
    html_text
  )
}
