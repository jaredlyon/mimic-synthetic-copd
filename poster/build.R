#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(officer)
  library(flextable)
  library(systemfonts)
})

args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% "--placeholder")) stop("usage: build.R [--placeholder]", call. = FALSE)
script <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script) != 1L) stop("cannot locate build.R", call. = FALSE)
root <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", script), fixed = TRUE)))
out <- file.path(root, if ("--placeholder" %in% args) "out_placeholder" else "out")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
blue <- "0064A4"
gold <- "FFD200"
ink <- "1A1A1A"
fills <- c(PASS = "CDEBC5", FAIL = "F6C9C4", `NA` = "E6E6E6", WIP = "FFF1B8")
ids <- c("intro", "methods", "outputs", "data", "results_a", "results_b", "limits", "references")
figure_sizes <- list(pmse = c(10.5, 3.2), dist = c(10.5, 6.0), acf = c(5.1, 3.6), icc = c(5.1, 3.6))
table_headers <- list(
  passfail = c("arm", "patient_specific", "lab_specific", "slope_specific", "patient_pmse", "lab_pmse", "trajectory_pmse", "serial", "privacy"),
  privacy = c("arm", "synthetic_exact_share", "holdout_exact_share", "synthetic_nn_median", "holdout_nn_median", "verdict"),
  primary = c("arm", "patient_overlap", "patient_gap", "patient_sign", "patient_cart", "lab_overlap", "lab_gap", "lab_sign", "lab_cart", "score")
)
table_labels <- list(
  passfail = c("Arm", "Patient utility", "Lab utility", "Slope utility", "Patient pMSE", "Lab pMSE", "Trajectory pMSE", "Serial", "Non-copying"),
  privacy = c("Arm", "Exact match (syn)", "Exact match (holdout)", "NN median (syn)", "NN median (holdout)", "Verdict"),
  primary = c("Arm", "Patient overlap", "Patient max gap", "Patient sign", "Patient CART", "Lab overlap", "Lab max gap", "Lab sign", "Lab CART", "Score")
)
fail <- function(n, msg) stop(sprintf("content.md line %d: %s", n, msg), call. = FALSE)

parse_content <- function(lines) {
  # Strip comments without changing line numbers, including multiline comments.
  comment <- FALSE
  for (i in seq_along(lines)) {
    s <- lines[i]
    clean <- ""
    repeat {
      marker <- if (comment) "-->" else "<!--"
      at <- regexpr(marker, s, fixed = TRUE)[1]
      if (at < 0) {
        if (!comment) clean <- paste0(clean, s)
        break
      }
      if (!comment && at > 1) clean <- paste0(clean, substr(s, 1, at - 1))
      s <- substring(s, at + nchar(marker))
      comment <- !comment
    }
    lines[i] <- trimws(clean)
  }
  if (comment) fail(length(lines), "unclosed comment")
  if (!length(lines) || lines[1] != "---") fail(1, "expected front matter")
  close <- which(lines == "---")
  if (length(close) < 2) fail(length(lines), "unclosed front matter")
  close <- close[2]
  meta <- list()
  keys <- c("title", "authors", "affiliation", "team")
  if (close > 2) for (n in seq.int(2, close - 1)) {
    if (!nzchar(lines[n])) next
    m <- regmatches(lines[n], regexec("^([a-z_]+):[ ]*(.*)$", lines[n]))[[1]]
    if (!length(m) || !m[2] %in% keys) fail(n, "unknown front matter field")
    if (!is.null(meta[[m[2]]])) fail(n, paste("duplicate field", m[2]))
    if (!nzchar(m[3])) fail(n, paste("empty field", m[2]))
    meta[[m[2]]] <- m[3]
  }
  for (key in keys) if (is.null(meta[[key]])) fail(close, paste("missing field", key))
  sections <- list()
  current <- NULL
  para <- character()
  para_line <- 0L
  flush <- function() {
    if (length(para)) {
      sections[[current]]$items[[length(sections[[current]]$items) + 1L]] <<- list(type = "para", text = paste(para, collapse = " "), line = para_line)
      para <<- character()
    }
  }
  if (close < length(lines)) for (n in seq.int(close + 1, length(lines))) {
    s <- lines[n]
    if (!nzchar(s)) { flush(); next }
    if (grepl("^##", s)) {
      flush()
      m <- regmatches(s, regexec("^## ([a-z_]+) \\| (.+)$", s))[[1]]
      if (!length(m)) fail(n, "expected ## <id> | <Panel Title>")
      if (!m[2] %in% ids) fail(n, paste("unknown section id", m[2]))
      if (!is.null(sections[[m[2]]])) fail(n, paste("duplicate section id", m[2]))
      current <- m[2]
      sections[[current]] <- list(title = m[3], items = list(), line = n)
      next
    }
    if (is.null(current)) fail(n, "content before first section")
    item <- NULL
    if (grepl("^[->] ", s)) {
      item <- list(type = if (substr(s, 1, 1) == "-") "bullet" else "callout", text = substring(s, 3), line = n)
    } else if (grepl("\\{\\{|\\}\\}", s)) {
      {
        tokens <- regmatches(s, gregexpr("\\{\\{[^{}]+\\}\\}", s))[[1]]
        rest <- trimws(gsub("\\{\\{[^{}]+\\}\\}", "", s))
        if (!length(tokens) || nzchar(rest)) fail(n, "malformed content token")
        parsed <- lapply(tokens, function(token) {
          m <- regmatches(token, regexec("^\\{\\{(figure|table|diagram):([a-z_]+)[ ]*\\|[ ]*(.+)\\}\\}$", token))[[1]]
          if (!length(m)) fail(n, "malformed content token")
          kind <- m[2]; id <- m[3]; text <- trimws(m[4])
          allowed <- switch(kind, figure = names(figure_sizes), table = names(table_headers), diagram = c("pipeline", "grid"))
          if (!id %in% allowed) fail(n, paste("unknown", kind, "id", id))
          if (kind == "diagram") {
            labels <- trimws(strsplit(text, ";", fixed = TRUE)[[1]])
            if (any(!nzchar(labels)) || (id == "grid" && length(labels) != 6) || (id == "pipeline" && length(labels) < 2)) fail(n, "invalid diagram labels")
            return(list(id = id, labels = labels))
          }
          list(id = id, caption = text, kind = kind)
        })
        kinds <- vapply(tokens, function(t) sub("^\\{\\{([^:]+):.*", "\\1", t), "")
        if (length(tokens) > 1 && any(kinds != "figure")) fail(n, "only figures can share a line")
        item <- if (kinds[1] == "figure") list(type = "figures-row", figures = parsed, line = n) else c(list(type = kinds[1], line = n), parsed[[1]])
      }
    }
    if (is.null(item)) {
      if (!length(para)) para_line <- n
      para <- c(para, s)
    } else {
      flush()
      sections[[current]]$items[[length(sections[[current]]$items) + 1L]] <- item
    }
  }
  flush()
  missing <- setdiff(ids, names(sections))
  if (length(missing)) fail(length(lines), paste("missing section id", paste(missing, collapse = ", ")))
  list(meta = meta, sections = sections)
}

# The parser's rejection path stays checked without opening any data inputs.
parser_probe <- c("---", "title: T", "authors: A", "affiliation: U", "team: T", "---", "## invalid | Invalid")
parser_error <- tryCatch({parse_content(parser_probe); ""}, error = function(e) conditionMessage(e))
stopifnot(grepl("content.md line 7: unknown section id invalid", parser_error, fixed = TRUE))
content_path <- Sys.getenv("POSTER_CONTENT", unset = file.path(root, "content.md"))
content <- parse_content(readLines(content_path, warn = FALSE, encoding = "UTF-8"))

rscript <- file.path(R.home("bin"), "Rscript")
figure_args <- c(shQuote(file.path(root, "figures.R")), "--out", shQuote(out), if ("--placeholder" %in% args) "--placeholder")
if (system2(rscript, figure_args) != 0) stop("figures.R failed", call. = FALSE)

inline <- function(text, bold = FALSE, italic = FALSE) {
  chunks <- regmatches(text, gregexpr("\\*\\*[^*]+\\*\\*|\\*[^*]+\\*|[^*]+|\\*", text, perl = TRUE))[[1]]
  lapply(chunks, function(s) {
    b <- startsWith(s, "**") && endsWith(s, "**") && nchar(s) > 4
    it <- !b && startsWith(s, "*") && endsWith(s, "*") && nchar(s) > 2
    list(text = if (b) substr(s, 3, nchar(s) - 2) else if (it) substr(s, 2, nchar(s) - 1) else s, bold = bold || b, italic = italic || it)
  })
}
wrap <- function(text, width, pt, bold = FALSE, italic = FALSE) {
  runs <- inline(text, bold, italic)
  lines <- list(); line <- list(); used <- 0
  pending_space <- FALSE
  for (run in runs) {
    words <- regmatches(run$text, gregexpr("[[:space:]]+|[^[:space:]]+", run$text, perl = TRUE))[[1]]
    for (word in words) {
      if (grepl("^[[:space:]]+$", word)) { pending_space <- TRUE; next }
      value <- paste0(if (pending_space && length(line)) " " else "", word)
      w <- systemfonts::string_width(value, family = "Lato", size = pt, bold = run$bold, italic = run$italic, res = 72) / 72
      if (used + w > width && length(line)) {
        lines[[length(lines) + 1L]] <- line
        line <- list(); used <- 0; value <- word
        w <- systemfonts::string_width(word, family = "Lato", size = pt, bold = run$bold, italic = run$italic, res = 72) / 72
      }
      line[[length(line) + 1L]] <- list(text = value, bold = run$bold, italic = run$italic)
      used <- used + w
      pending_space <- FALSE
    }
  }
  if (length(line)) lines[[length(lines) + 1L]] <- line
  lines
}
line_height <- 1.15
text_height <- function(lines, pt) length(lines) * pt * line_height / 72

make_table <- function(id, width) {
  path <- file.path(out, "tables", paste0(id, ".csv"))
  tab <- read.csv(path, colClasses = "character", check.names = FALSE, na.strings = NULL, fileEncoding = "UTF-8")
  if (!identical(names(tab), table_headers[[id]])) stop(paste("invalid table header:", basename(path)), call. = FALSE)
  statuses <- c("PASS", "FAIL", "NA", "WIP")
  if (id == "passfail" && any(!unlist(tab[-1]) %in% statuses)) stop("invalid passfail.csv status", call. = FALSE)
  if (id == "primary" && any(!unlist(tab[2:9]) %in% statuses)) stop("invalid primary.csv status", call. = FALSE)
  if (id == "privacy" && any(!tab$verdict %in% c("PASS", "FAIL", "not evaluated", "WIP"))) stop("invalid privacy.csv verdict", call. = FALSE)
  ft <- flextable(tab)
  ft <- set_header_labels(ft, values = setNames(table_labels[[id]], names(tab)))
  ft <- font(ft, fontname = "Lato", part = "all")
  ft <- fontsize(ft, size = 18, part = "all")
  ft <- color(ft, color = paste0("#", ink), part = "all")
  ft <- bg(ft, bg = "#FFFFFF", part = "all")
  ft <- bg(ft, bg = paste0("#", blue), part = "header")
  ft <- color(ft, color = "#FFFFFF", part = "header")
  ft <- bold(ft, bold = TRUE, part = "header")
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- padding(ft, padding = 4, part = "all")
  ft <- border_remove(ft)
  ft <- border_inner(ft, border = fp_border(color = "#FFFFFF", width = 1), part = "all")
  cols <- c(2.1, rep((width - 2.1) / (ncol(tab) - 1), ncol(tab) - 1))
  ft <- flextable::width(ft, width = cols)
  cell_height <- function(row) max(0.38, max(vapply(seq_along(cols), function(j) text_height(wrap(row[[j]], cols[j] - 0.16, 18), 18), 0)) + 0.18)
  row_heights <- vapply(seq_len(nrow(tab)), function(i) cell_height(tab[i, ]), 0)
  header_h <- cell_height(as.list(table_labels[[id]]))
  for (i in seq_along(row_heights)) ft <- flextable::height(ft, i = i, height = row_heights[i], part = "body")
  ft <- height_all(ft, height = header_h, part = "header")
  ft <- hrule(ft, rule = "exact", part = "all")
  for (j in seq.int(2, ncol(tab))) for (status in names(fills)) {
    rows <- which(tab[[j]] == status | (status == "NA" & tab[[j]] == "not evaluated"))
    if (length(rows)) ft <- bg(ft, i = rows, j = j, bg = paste0("#", fills[[status]]), part = "body")
  }
  list(value = ft, height = header_h + sum(row_heights))
}

measure <- function(item, width, ref = FALSE) {
  type <- item$type
  if (type %in% c("para", "bullet", "callout")) {
    item$pt <- if (ref) 18 else 24
    item$lines <- wrap(paste0(if (type == "bullet") "•  " else "", item$text), width - if (type == "callout") 0.36 else 0, item$pt, bold = type == "callout")
    item$height <- text_height(item$lines, item$pt) + if (type == "callout") 0.30 else 0.10
  } else if (type == "figures-row") {
    count <- length(item$figures)
    fw <- (width - 0.18 * (count - 1)) / count
    item$figures <- lapply(item$figures, function(fig) {
      fig$width <- fw
      fig$height <- fw * figure_sizes[[fig$id]][2] / figure_sizes[[fig$id]][1]
      fig$lines <- wrap(fig$caption, fw, 18, italic = TRUE)
      fig
    })
    item$height <- max(vapply(item$figures, function(fig) fig$height + 0.05 + text_height(fig$lines, 18), 0)) + 0.12
  } else if (type == "table") {
    item$table <- make_table(item$id, width)
    item$lines <- wrap(item$caption, width, 18, italic = TRUE)
    item$height <- item$table$height + 0.06 + text_height(item$lines, 18) + 0.14
  } else if (type == "diagram") {
    item$height <- if (item$id == "pipeline") 1.7 else 3.7
  }
  item
}

ppt <- read_pptx()
layouts <- layout_summary(ppt)
blank <- which(tolower(layouts$layout) == "blank")[1]
if (is.na(blank)) stop("default template has no blank layout", call. = FALSE)
ppt <- add_slide(ppt, layout = layouts$layout[blank], master = layouts$master[blank])
shape <- function(x, y, w, h, fill, line = fill, geom = "rect", dashed = FALSE) {
  ppt <<- ph_with(ppt, value = empty_content(), location = ph_location(left = x, top = y, width = w, height = h, bg = paste0("#", fill), geom = geom, ln = sp_line(color = paste0("#", line), lwd = 1, lty = if (dashed) "dash" else "solid")))
}
text_lines <- function(lines, x, y, width, pt, color = ink, align = "left") {
  step <- pt * line_height / 72
  for (i in seq_along(lines)) {
    runs <- lapply(lines[[i]], function(run) ftext(run$text, fp_text(font.family = "Lato", font.size = pt, bold = run$bold, italic = run$italic, color = paste0("#", color))))
    para <- do.call(fpar, c(runs, list(fp_p = fp_par(text.align = align, padding = 0))))
    ppt <<- ph_with(ppt, value = para, location = ph_location(left = x, top = y + (i - 1) * step, width = width, height = step + 0.03))
  }
}
text <- function(value, x, y, width, pt, color = ink, bold = FALSE, align = "left", height = NULL) {
  lines <- wrap(value, width, pt, bold = bold)
  yy <- if (is.null(height)) y else y + max(0, (height - text_height(lines, pt)) / 2)
  text_lines(lines, x, yy, width, pt, color, align)
}
image <- function(path, x, y, width, height) {
  ppt <<- ph_with(ppt, external_img(path, width = width, height = height), location = ph_location(left = x, top = y, width = width, height = height), use_loc_size = TRUE)
}
diagram <- function(item, x, y, width) {
  if (item$id == "pipeline") {
    n <- length(item$labels); arrow <- 0.22; gap <- 0.1
    w <- (width - (n - 1) * (arrow + 2 * gap)) / n
    for (i in seq_len(n)) {
      xx <- x + (i - 1) * (w + arrow + 2 * gap)
      shape(xx, y + 0.1, w, 1.4, "FFFFFF", blue)
      text(item$labels[i], xx + 0.07, y + 0.1, w - 0.14, 20, height = 1.4, align = "center")
      if (i < n) shape(xx + w + gap, y + 0.65, arrow, 0.28, blue, geom = "rightArrow")
    }
  } else {
    row_w <- 2.3; gap <- 0.10; cw <- (width - row_w - 2 * gap) / 2
    shape(x + row_w + gap, y, cw, 0.62, blue)
    shape(x + row_w + 2 * gap + cw, y, cw, 0.62, blue)
    text("Independent labs", x + row_w + gap, y, cw, 20, "FFFFFF", TRUE, "center", 0.62)
    text("Repeated measures", x + row_w + 2 * gap + cw, y, cw, 20, "FFFFFF", TRUE, "center", 0.62)
    for (r in 1:2) {
      yy <- y + 0.72 + (r - 1) * 0.95
      shape(x, yy, row_w, 0.85, blue)
      text(c("Parametric", "Nonparametric")[r], x + 0.04, yy, row_w - 0.08, 20, "FFFFFF", TRUE, "center", 0.85)
      # A/C occupy the parametric row; B/D occupy the nonparametric row.
      for (c in 1:2) {
        idx <- matrix(c(1, 2, 3, 4), nrow = 2)[r, c]
        xx <- x + row_w + gap + (c - 1) * (cw + gap)
        shape(xx, yy, cw, 0.85, "FFFFFF", blue)
        text(item$labels[idx], xx + 0.1, yy, cw - 0.2, 20, height = 0.85, align = "center")
      }
    }
    # The two hybrids (E, F) share the gold bottom row.
    hw <- (width - gap) / 2
    for (k in 1:2) {
      shape(x + (k - 1) * (hw + gap), y + 2.7, hw, 0.8, gold, gold)
      text(item$labels[4 + k], x + (k - 1) * (hw + gap) + 0.1, y + 2.7, hw - 0.2, 20, bold = TRUE, align = "center", height = 0.8)
    }
  }
}
render_item <- function(item, x, y, width) {
  type <- item$type
  if (type %in% c("para", "bullet")) text_lines(item$lines, x, y, width, item$pt)
  else if (type == "callout") {
    shape(x, y, width, item$height - 0.08, gold)
    text_lines(item$lines, x + 0.18, y + 0.11, width - 0.36, item$pt)
  } else if (type == "figures-row") {
    xx <- x
    for (fig in item$figures) {
      image(file.path(out, "figures", paste0(fig$id, ".png")), xx, y, fig$width, fig$height)
      text_lines(fig$lines, xx, y + fig$height + 0.05, fig$width, 18)
      xx <- xx + fig$width + 0.18
    }
  } else if (type == "table") {
    ppt <<- ph_with(ppt, value = item$table$value, location = ph_location(left = x, top = y, width = width, height = item$table$height))
    text_lines(item$lines, x, y + item$table$height + 0.06, width, 18)
  } else if (type == "diagram") diagram(item, x, y, width)
}

# Header: 5 in band, seal on the left, the required 5 x 5 in team-number box flush top right.
header_band <- 5
team_box <- 5
header_x <- 5.0; header_w <- 36 - team_box - 0.4 - header_x
title_pt <- 60; author_pt <- 30; aff_pt <- 30
title_lines <- wrap(content$meta$title, header_w, title_pt, bold = TRUE)
author_lines <- wrap(content$meta$authors, header_w, author_pt)
aff_lines <- wrap(content$meta$affiliation, header_w, aff_pt)
header_height <- text_height(title_lines, title_pt) + text_height(author_lines, author_pt) + text_height(aff_lines, aff_pt) + 0.14
if (header_height > header_band - 0.3) stop("header text exceeds the 5 in band", call. = FALSE)
shape(0, 0, 36, 24, "EEF3F8")
shape(0, 0, 36, header_band, blue)
seal <- file.path(root, "assets", "logo_left.png")
if (!file.exists(seal)) stop("missing assets/logo_left.png", call. = FALSE)
image(seal, 0.6, (header_band - 4) / 2, 4, 4)
shape(36 - team_box, 0, team_box, team_box, "FFFFFF", blue)
text(content$meta$team, 36 - team_box, 0, team_box, 80, "000000", TRUE, "center", team_box)
hy <- (header_band - header_height) / 2
text_lines(title_lines, header_x, hy, header_w, title_pt, "FFFFFF", "center")
hy <- hy + text_height(title_lines, title_pt) + 0.06
text_lines(author_lines, header_x, hy, header_w, author_pt, "FFFFFF", "center")
hy <- hy + text_height(author_lines, author_pt) + 0.08
text_lines(aff_lines, header_x, hy, header_w, aff_pt, gold, "center")

columns <- list(left = c("intro", "methods", "outputs"), middle = c("data", "results_a"), right = c("results_b", "limits", "references"))
cw <- (36 - 1.2 - 0.9) / 3
body_inset <- 0.28
panel_gap <- 0.2
for (ci in seq_along(columns)) {
  sections <- lapply(columns[[ci]], function(id) {
    section <- content$sections[[id]]
    section$items <- lapply(section$items, measure, width = cw - 2 * body_inset, ref = id == "references")
    section$height <- 0.65 + 2 * body_inset + sum(vapply(section$items, function(item) item$height, 0))
    section
  })
  natural <- sum(vapply(sections, function(section) section$height, 0)) + panel_gap * (length(sections) - 1)
  available <- 23.4 - (header_band + 0.4)
  if (natural > available) cat(sprintf("WARN column %s overflows by %.2f in\n", names(columns)[ci], natural - available))
  sections[[length(sections)]]$height <- sections[[length(sections)]]$height + max(0, available - natural)
  x <- 0.6 + (ci - 1) * (cw + 0.45); y <- header_band + 0.4
  for (section in sections) {
    shape(x, y, cw, section$height, "FFFFFF", "FFFFFF")
    shape(x, y, cw, 0.65, blue, blue)
    text(section$title, x + 0.25, y + 0.025, cw - 0.5, 36, "FFFFFF", TRUE)
    yy <- y + 0.65 + body_inset
    for (item in section$items) {
      render_item(item, x + body_inset, yy, cw - 2 * body_inset)
      yy <- yy + item$height
    }
    y <- y + section$height + panel_gap
  }
}

pptx <- file.path(out, "poster.pptx")
print(ppt, target = pptx)
# Patch the default template's slide size after rendering; all placements are inches.
scratch <- tempfile("poster_pptx_")
dir.create(scratch)
utils::unzip(pptx, exdir = scratch)
xml_path <- file.path(scratch, "ppt", "presentation.xml")
xml <- readLines(xml_path, warn = FALSE, encoding = "UTF-8")
xml <- sub("<p:sldSz[^>]*/>", '<p:sldSz cx="32918400" cy="21945600"/>', xml)
if (!any(grepl('cx="32918400" cy="21945600"', xml, fixed = TRUE))) stop("slide size patch failed", call. = FALSE)
writeLines(xml, xml_path, useBytes = TRUE)
slide_path <- file.path(scratch, "ppt", "slides", "slide1.xml")
slide_xml <- readLines(slide_path, warn = FALSE, encoding = "UTF-8")
# Free shapes avoid LibreOffice/Canva suppressing empty placeholders or inheriting template styles.
slide_xml <- gsub("<p:ph\\b[^>]*/>", "", slide_xml, perl = TRUE)
# Wrapping is already measured; zero text insets prevent an extra wrap and overlapping lines.
slide_xml <- gsub("<a:bodyPr\\s*/>", '<a:bodyPr wrap="none" lIns="0" tIns="0" rIns="0" bIns="0"/>', slide_xml, perl = TRUE)
writeLines(slide_xml, slide_path, useBytes = TRUE)
unlink(pptx)
zip::zipr(pptx, files = list.files(scratch, all.files = TRUE, no.. = TRUE), root = scratch)
unlink(scratch, recursive = TRUE)

soffice <- Sys.which("soffice")
if (!nzchar(soffice)) {
  cat("WARN soffice not found; pptx only\n")
} else {
  pdf <- file.path(out, "poster.pdf")
  if (file.exists(pdf)) unlink(pdf)
  user <- Sys.getenv("USER", unset = Sys.info()[["user"]])
  profile <- paste0("-env:UserInstallation=file:///tmp/lo_poster_", gsub("[^A-Za-z0-9_-]", "_", user))
  # R's LD_LIBRARY_PATH shadows LibreOffice's bundled libraries on the build host.
  status <- system2("env", c("-u", "LD_LIBRARY_PATH", shQuote(soffice), "--headless", shQuote(profile), "--convert-to", "pdf", "--outdir", shQuote(out), shQuote(pptx)))
  if (status != 0 || !file.exists(pdf)) stop("soffice PDF conversion failed", call. = FALSE)
  pdftoppm <- Sys.which("pdftoppm")
  if (!nzchar(pdftoppm)) stop("pdftoppm not found", call. = FALSE)
  status <- system2("env", c("-u", "LD_LIBRARY_PATH", shQuote(pdftoppm), "-png", "-r", "40", "-singlefile", shQuote(pdf), shQuote(file.path(out, "preview"))))
  if (status != 0 || !file.exists(file.path(out, "preview.png"))) stop("preview conversion failed", call. = FALSE)
}
cat("BUILT ", pptx, "\n", sep = "")
