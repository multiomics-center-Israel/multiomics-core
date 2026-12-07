# ==============================================================================
# 00_figure_export.R -- save every figure as SVG next to its PNG
# ------------------------------------------------------------------------------
# 2026-10-29: clients asked for editable figures. Every PNG the pipeline writes
# now also gets an .svg with the same name in the same folder, and each figure
# in the HTML reports gets a "Download SVG" link (files collected in
# <report folder>/Figures_SVG/).
#
# - ggsave_png_svg()  drop-in replacement for ggplot2::ggsave()
# - png_svg()/dev_off_svg()  replacements for grDevices::png()/dev.off()
# - enable_report_svg_export()  called from the setup chunk of the Rmd reports
#
# svglite gives editable text (recommended: renv::install("svglite")); without
# it grDevices::svg() is used (text becomes outlines). SVG failures only warn,
# they never stop the pipeline.
# ==============================================================================

.svg_device_fun <- function() {
  if (requireNamespace("svglite", quietly = TRUE)) {
    function(filename, width, height, ...) svglite::svglite(filename, width = width, height = height)
  } else {
    function(filename, width, height, ...) grDevices::svg(filename, width = width, height = height)
  }
}

.png_to_svg_path <- function(f) sub("\\.png$", ".svg", f, ignore.case = TRUE)

#' ggsave() that also writes an SVG when the target is a PNG
ggsave_png_svg <- function(filename, plot = ggplot2::last_plot(), ...) {
  res <- ggplot2::ggsave(filename = filename, plot = plot, ...)
  if (grepl("\\.png$", filename, ignore.case = TRUE)) {
    args <- list(...)
    args <- args[setdiff(names(args), c("device", "dpi", "type", "res", "filename", "plot", "bg"))]
    tryCatch(
      do.call(ggplot2::ggsave,
              c(list(filename = .png_to_svg_path(filename), plot = plot,
                     device = .svg_device_fun()), args)),
      error = function(e) warning("SVG export failed for ", basename(filename), ": ",
                                  conditionMessage(e), call. = FALSE))
  }
  invisible(res)
}

.svg_png_registry <- new.env(parent = emptyenv())

#' grDevices::png() that remembers the file so dev_off_svg() can add an SVG copy
png_svg <- function(filename, width = 480, height = 480, units = "px",
                    res = NA, ...) {
  grDevices::png(filename = filename, width = width, height = height,
                 units = units, res = res, ...)
  grDevices::dev.control("enable")
  to_in <- function(x) switch(units, "in" = x, cm = x / 2.54, mm = x / 25.4,
                              x / (if (is.na(res)) 72 else res))
  assign(as.character(grDevices::dev.cur()),
         list(file = filename, width = to_in(width), height = to_in(height)),
         envir = .svg_png_registry)
  invisible(grDevices::dev.cur())
}

#' dev.off() that first copies a png_svg() device to SVG
dev_off_svg <- function(which = grDevices::dev.cur()) {
  key <- as.character(which)
  if (exists(key, envir = .svg_png_registry, inherits = FALSE)) {
    info <- get(key, envir = .svg_png_registry)
    rm(list = key, envir = .svg_png_registry)
    tryCatch({
      grDevices::dev.set(which)
      grDevices::dev.copy(device = .svg_device_fun(),
                          filename = .png_to_svg_path(info$file),
                          width = info$width, height = info$height)
      grDevices::dev.off()
    }, error = function(e) warning("SVG export failed for ", basename(info$file), ": ",
                                   conditionMessage(e), call. = FALSE))
  }
  grDevices::dev.off(which)
}

#' Rmd reports: also render each chunk figure as SVG and add a download link
#'
#' Call in the setup chunk. SVGs are copied to <out_dir>/Figures_SVG and linked
#' relatively, so keep that folder next to the HTML when sending the report.
#' out_dir defaults to getOption("multiomics.report_out_dir") (set before
#' rmarkdown::render), else the knitting directory.
enable_report_svg_export <- function(out_dir = getOption("multiomics.report_out_dir"),
                                     subdir = "Figures_SVG") {
  if (is.null(out_dir) || !nzchar(out_dir)) out_dir <- getwd()
  svg_dir <- file.path(out_dir, subdir)
  dir.create(svg_dir, showWarnings = FALSE, recursive = TRUE)
  knitr::opts_chunk$set(dev = c("png", if (requireNamespace("svglite", quietly = TRUE)) "svglite" else "svg"))
  options(multiomics.svg_report_dir = svg_dir, multiomics.svg_report_subdir = subdir)
  .svg_link_names <<- new.env(parent = emptyenv())
  old_hook <- knitr::knit_hooks$get("plot")
  knitr::knit_hooks$set(plot = function(x, options) {
    out <- old_hook(x, options)
    if (length(x) == 1) out <- paste0(out, svg_download_link(x, prefix = options$label))
    out
  })
  invisible(svg_dir)
}

.svg_link_names <- new.env(parent = emptyenv())

#' HTML "Download SVG" link for a PNG that has a sibling .svg (else "")
#'
#' Copies the SVG into the report's Figures_SVG folder. Use after raw <img>
#' tags that bypass knitr's plot hook (e.g. embed_png()).
svg_download_link <- function(png_file, prefix = NULL) {
  svg_dir <- getOption("multiomics.svg_report_dir")
  subdir  <- getOption("multiomics.svg_report_subdir", "Figures_SVG")
  if (is.null(svg_dir) || length(png_file) != 1 || is.na(png_file) ||
      !grepl("\\.png$", png_file, ignore.case = TRUE)) return("")
  src <- .png_to_svg_path(png_file)
  if (!file.exists(src)) return("")
  nm <- basename(src)
  if (!is.null(prefix) && nzchar(prefix) && !grepl(prefix, nm, fixed = TRUE))
    nm <- paste0(gsub("[^A-Za-z0-9_.-]", "_", prefix), "_", nm)
  while (exists(nm, envir = .svg_link_names, inherits = FALSE))
    nm <- sub("\\.svg$", "_1.svg", nm)
  assign(nm, TRUE, envir = .svg_link_names)
  if (!isTRUE(file.copy(src, file.path(svg_dir, nm), overwrite = TRUE))) return("")
  paste0("\n\n<p class=\"svg-download\" style=\"margin:-6px 0 14px;font-size:12px;\">",
         "<a href=\"", subdir, "/", utils::URLencode(nm), "\" download>",
         "&#11015; Download SVG</a></p>\n\n")
}
