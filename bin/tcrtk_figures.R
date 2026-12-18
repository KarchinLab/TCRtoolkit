#!/usr/bin/env Rscript
# Shared figure handling for the R reports (VDJ QC, T-cell integration, CoNGA, TCRi,
# consensus clustering, Master Summary). Sourced from each report's setup chunk:
#
#   tcrtk_src <- Sys.which("tcrtk_figures.R")
#   if (nzchar(tcrtk_src)) { source(tcrtk_src); tcrtk_figures_init(<figures dir>) }
#
# After init, every figure the report shows is ALSO written to <figures dir>, in report order:
#   NNN_<title>.html   interactive plotly figure, standalone (shared JS in figures/lib/)
#   NNN_<title>.json   the built plotly figure, for static export (tcrtk_export_figures.py)
#   NNN_<chunk>.png/.svg  static plots drawn by knitr (ggplot, ComplexHeatmap, base)
# and listed in <figures dir>/index.tsv. Interactive figures also get the publication
# template (fonts, thin axis lines with outside ticks, light grid, colour-blind-safe order):
# the house defaults only fill what a figure does not set, so they never override a
# figure's own choices. Nothing here can stop a report from rendering: every step is
# wrapped, and a failure only means that one file is missing.

TCRTK_PALETTE <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                   "#e87ba4", "#008300", "#6250d6", "#e34948")
TCRTK_FONT <- "Arial, Helvetica, sans-serif"

# Private, so sourcing this file never replaces a report's own %||%.
`%|tk|%` <- function(a, b) if (is.null(a)) b else a

.tcrtk <- new.env()
.tcrtk$dir <- NULL
.tcrtk$n <- 0L
.tcrtk$seen <- character(0)
.tcrtk$gg_interactive <- FALSE
.tcrtk$slugs <- list()

# House defaults, merged into the BUILT layout only where the figure has not set a value.
# (A plotly `template` would be the natural tool, but plotly's R layer flattens it into an
# array on the way to the page, and plotly.js then ignores it.)
.tcrtk_merge <- function(defaults, x) {
  if (is.null(x)) return(defaults)
  if (!is.list(x) || !is.list(defaults)) return(x)
  for (k in names(defaults)) {
    x[[k]] <- if (is.null(x[[k]])) defaults[[k]] else .tcrtk_merge(defaults[[k]], x[[k]])
  }
  x
}

tcrtk_apply_theme <- function(b) {
  ink <- "#1a1a1a"
  L <- b$x$layout %|tk|% list()
  axis <- list(showline = TRUE, linecolor = ink, linewidth = 1,
               ticks = "outside", ticklen = 4, tickwidth = 1, tickcolor = ink,
               gridcolor = "#ebebeb", zeroline = FALSE,
               tickfont = list(size = 11, color = ink))
  for (nm in grep("^[xy]axis[0-9]*$", names(L), value = TRUE)) {
    ax <- L[[nm]]
    if (is.list(ax) && !identical(ax$visible, FALSE)) L[[nm]] <- .tcrtk_merge(axis, ax)
  }
  if (is.character(L$title)) L$title <- list(text = L$title)
  if (is.list(L$title) && !is.null(L$title$text)) {
    L$title <- .tcrtk_merge(list(x = 0, xanchor = "left", xref = "paper",
                                 font = list(size = 15, color = ink)), L$title)
  }
  L <- .tcrtk_merge(list(
    font = list(family = TCRTK_FONT, size = 12, color = ink),
    paper_bgcolor = "white", plot_bgcolor = "white",
    hoverlabel = list(bgcolor = "white", bordercolor = "#bdbdbd", align = "left",
                      font = list(family = TCRTK_FONT, size = 12, color = ink)),
    legend = list(font = list(size = 11), bgcolor = "rgba(255,255,255,0)")
  ), L)
  b$x$layout <- L
  b
}

.tcrtk_slug <- function(x, default = "figure") {
  # Only the first line: these titles carry a "<br><span>subtitle</span>" that would
  # otherwise run into the file name.
  x <- sub("<br.*$", "", paste(x, collapse = " "))
  x <- gsub("<[^>]+>", " ", x)
  x <- tolower(gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x)))
  x <- substr(x, 1, 60)
  x <- if (!nzchar(x)) default else sub("_+$", "", x)
  # One chunk can draw several plots under the same label (TCRi draws four boxplot panels
  # from one chunk). The numeric prefix keeps the files distinct, but the names would not
  # say which is which, so repeats are numbered.
  n <- (.tcrtk$slugs[[x]] %|tk|% 0) + 1
  .tcrtk$slugs[[x]] <- n
  if (n > 1) paste0(x, "_", n) else x
}

.tcrtk_index <- function(n, title, files, kind) {
  f <- file.path(.tcrtk$dir, "index.tsv")
  title <- paste(title, collapse = " ")
  title <- trimws(gsub("\\s+", " ", gsub("<[^>]+>", " ", gsub("<br[^>]*>", " \u2014 ", title))))
  line <- paste(n, title, kind, paste(basename(files), collapse = ","), sep = "\t")
  if (!file.exists(f)) line <- c("figure\ttitle\tkind\tfiles", line)
  cat(line, file = f, sep = "\n", append = TRUE)
}

# Theme + save one plotly widget; returns the built, themed widget to print.
.tcrtk_plotly <- function(w) {
  if (!inherits(w, "plotly")) return(w)
  b <- tryCatch(plotly::plotly_build(w), error = function(e) NULL)
  if (is.null(b)) return(w)
  b <- tryCatch(tcrtk_apply_theme(b), error = function(e) b)
  if (is.null(.tcrtk$dir)) return(b)
  tryCatch({
    # plotly's own serializer, as used for the widget (plotly_json() reshapes the template)
    js <- as.character(utils::getFromNamespace("to_JSON", "plotly")(
      list(data = b$x$data, layout = b$x$layout)))
    key <- .tcrtk_key(js)
    if (key %in% .tcrtk$seen) return(b)
    .tcrtk$seen <- c(.tcrtk$seen, key)
    .tcrtk$n <- .tcrtk$n + 1L
    ttl <- b$x$layout$title
    ttl <- if (is.list(ttl)) ttl$text else ttl
    base <- file.path(.tcrtk$dir, sprintf("%03d_%s", .tcrtk$n, .tcrtk_slug(ttl)))
    writeLines(js, paste0(base, ".json"))
    sw <- b
    sw$sizingPolicy$browser$fill <- TRUE
    htmlwidgets::saveWidget(sw, paste0(base, ".html"), selfcontained = FALSE, libdir = "lib",
                            title = .tcrtk_slug(ttl))
    .tcrtk_index(.tcrtk$n, ttl, paste0(base, c(".html", ".json")), "interactive")
  }, error = function(e) NULL)
  b
}

.tcrtk_key <- function(s) {
  # cheap content key without extra packages: length + a sample of characters
  n <- nchar(s)
  paste(n, substr(s, 1, 200), substr(s, max(1, n - 200), n), sep = "|")
}

# ── Static ggplots -> interactive, when the container can ───────────────────
# TCELL_INTEGRATION, CONGA, TCRI and CONSENSUS_CLUSTERING draw ggplots because ggplotly()
# is broken in the image as shipped: plotly 4.10.4 predates ggplot2 4.x and every call dies
# with "subscript out of bounds" (verified in syedsazaidi/scratch-tcr, Dec 2026). Bumping R
# plotly to >= 4.11 fixes it, so this probes once at start-up and converts only if the
# conversion really works - the same reports stay exactly as they are until then.
#
# Only a plain single-panel ggplot is converted. Faceted plots and patchwork compositions
# convert poorly, so they stay static (and are still saved as PNG + SVG).
# Set TCRTK_INTERACTIVE_GGPLOT=0 to keep every ggplot static.
.tcrtk_ggplotly_works <- function() {
  if (!identical(Sys.getenv("TCRTK_INTERACTIVE_GGPLOT", "1"), "0") &&
      requireNamespace("plotly", quietly = TRUE) &&
      requireNamespace("ggplot2", quietly = TRUE)) {
    ok <- tryCatch({
      p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point()
      length(plotly::plotly_build(plotly::ggplotly(p))$x$data) > 0
    }, error = function(e) FALSE, warning = function(w) TRUE)
    isTRUE(ok)
  } else FALSE
}

.tcrtk_convertible <- function(x) {
  inherits(x, "ggplot") && !inherits(x, "patchwork") &&
    (is.null(x$facet) || inherits(x$facet, "FacetNull"))
}

.tcrtk_gg <- function(x) {
  w <- tryCatch(plotly::ggplotly(x), error = function(e) NULL)
  if (is.null(w)) return(NULL)
  ttl <- x$labels$title
  if (!is.null(ttl) && nzchar(ttl)) {
    w <- tryCatch(plotly::layout(w, title = list(text = ttl)), error = function(e) w)
  }
  w
}

# Walk a tag / tagList and theme + save every plotly widget inside it.
.tcrtk_walk <- function(x) {
  if (inherits(x, "plotly")) return(.tcrtk_plotly(x))
  if (inherits(x, "htmlwidget")) return(x)
  if (inherits(x, "shiny.tag")) {
    if (length(x$children)) x$children <- .tcrtk_walk(x$children)
    return(x)
  }
  if (is.list(x) && length(x)) {
    for (i in seq_along(x)) {
      v <- x[[i]]
      if (!is.null(v)) x[i] <- list(.tcrtk_walk(v))
    }
  }
  x
}


tcrtk_figures_init <- function(dir) {
  ok <- tryCatch({ dir.create(dir, recursive = TRUE, showWarnings = FALSE); TRUE },
                 error = function(e) FALSE)
  if (!ok) return(invisible(FALSE))
  .tcrtk$dir <- normalizePath(dir, mustWork = FALSE)
  .tcrtk$gg_interactive <- .tcrtk_ggplotly_works()
  # Written to a file, not message()d: these reports render with message: false, so a
  # message from a setup chunk is swallowed and never reaches the task log. This is the
  # file to read when asking why a figure is static, or has no SVG.
  tryCatch(writeLines(c(
    paste("R                 ", R.version.string),
    paste("ggplot2           ", as.character(utils::packageVersion("ggplot2"))),
    paste("plotly (R)        ", as.character(utils::packageVersion("plotly"))),
    paste("svglite           ", if (requireNamespace("svglite", quietly = TRUE))
                                  as.character(utils::packageVersion("svglite")) else "not installed"),
    paste("interactive ggplot", if (.tcrtk$gg_interactive) "yes" else
          "NO - ggplotly() fails here (needs R plotly >= 4.11 with ggplot2 4.x); ggplots stay static"),
    "",
    "Interactive figures are saved as .html + .json. SVG/PNG for them needs Python",
    "plotly + kaleido in this container; without it, convert the .json later with",
    "  tcrtk_export_figures.py <this directory>",
    "Static plots (ggplot, ComplexHeatmap) are always saved as PNG + SVG."),
    file.path(.tcrtk$dir, "_environment.txt")), error = function(e) NULL)

  if (requireNamespace("knitr", quietly = TRUE)) {
    kn <- asNamespace("knitr")
    if (requireNamespace("htmlwidgets", quietly = TRUE)) {
      wprint <- get("knit_print.htmlwidget", envir = asNamespace("htmlwidgets"))
      registerS3method("knit_print", "plotly", function(x, ...) {
        wprint(.tcrtk_plotly(x), ...)
      }, envir = kn)
      if (.tcrtk$gg_interactive) {
        gg_orig <- get0("knit_print.ggplot", envir = asNamespace("knitr"), inherits = FALSE)
        registerS3method("knit_print", "ggplot", function(x, ...) {
          w <- if (.tcrtk_convertible(x)) .tcrtk_gg(x) else NULL
          if (is.null(w)) {
            if (is.null(gg_orig)) knitr::normal_print(x) else gg_orig(x, ...)
          } else {
            wprint(.tcrtk_plotly(w), ...)
          }
        }, envir = kn)
      }
    }
    if (requireNamespace("htmltools", quietly = TRUE)) {
      for (cls in c("shiny.tag.list", "shiny.tag")) local({
        orig <- get0(paste0("knit_print.", cls), envir = asNamespace("htmltools"), inherits = FALSE)
        if (!is.null(orig)) {
          registerS3method("knit_print", cls, function(x, ...) orig(.tcrtk_walk(x), ...), envir = kn)
        }
      })
    }
    # Static plots knitr draws (ggplot, ComplexHeatmap, base graphics): copy each image file
    # into figures/ as it is written, plus an SVG when the chunk also produced one.
    orig_plot <- knitr::knit_hooks$get("plot")
    knitr::knit_hooks$set(plot = function(x, options) {
      tryCatch({
        src <- x[1]
        if (file.exists(src)) {
          .tcrtk$n <- .tcrtk$n + 1L
          lab <- options$fig.cap %|tk|% options$label %|tk|% "plot"
          base <- file.path(.tcrtk$dir, sprintf("%03d_%s", .tcrtk$n, .tcrtk_slug(lab)))
          ext <- tools::file_ext(src)
          files <- paste0(base, ".", ext)
          file.copy(src, files, overwrite = TRUE)
          svg <- sub(paste0("\\.", ext, "$"), ".svg", src)
          if (ext != "svg" && file.exists(svg)) {
            file.copy(svg, paste0(base, ".svg"), overwrite = TRUE)
            files <- c(files, paste0(base, ".svg"))
          }
          .tcrtk_index(.tcrtk$n, lab, files, "static")
        }
      }, error = function(e) NULL)
      orig_plot(x, options)
    })
    # Static plots: PNG at 200 dpi shown at normal size (dpi 100 x retina 2), plus an editable
    # vector SVG copy for publication where svglite is installed.
    devs <- if (requireNamespace("svglite", quietly = TRUE)) c("png", "svglite") else "png"
    knitr::opts_chunk$set(dev = devs, dpi = 100, fig.retina = 2)
  }
  invisible(TRUE)
}
