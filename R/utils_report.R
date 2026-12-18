# utils_report.R - standalone HTML reports (images embedded as base64) and plotting helpers.

PALETTE <- c(text = "#191919", muted = "#666666", grid = "#e6e6e6", R1 = "#257de0", R2 = "#f47230",
             s1 = "#257de0", s2 = "#f47230", s3 = "#00b894", s4 = "#f2a600", s5 = "#ee7fac", other = "#c9c9c9",
             bin1 = "#0f4a96", bin2 = "#338ced", bin3 = "#9dc8f7", bin4 = "#e6e6e6")
SEQ_RAMP <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e", "#c9c9c9")
SERIES <- unname(PALETTE[c("s1", "s2", "s3", "s4", "s5")])

b64 <- function(path) {
  r <- readBin(path, "raw", file.info(path)$size); tbl <- c(LETTERS, letters, 0:9, "+", "/")
  pad <- (3L - length(r) %% 3L) %% 3L; i <- as.integer(c(r, as.raw(rep(0L, pad)))); m <- matrix(i, nrow = 3L)
  n <- m[1, ] * 65536L + m[2, ] * 256L + m[3, ]
  ch <- tbl[as.vector(rbind(n %/% 262144L, (n %/% 4096L) %% 64L, (n %/% 64L) %% 64L, n %% 64L)) + 1L]
  if (pad) ch[(length(ch) - pad + 1L):length(ch)] <- "="
  paste(ch, collapse = "")
}

esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
fmt <- function(x, d = 0) formatC(x, format = "f", digits = d, big.mark = ",")
pct <- function(x, d = 2) ifelse(is.na(x), "", paste0(formatC(100 * x, format = "f", digits = d), "%"))

# Robust z-score: (value - median) / MAD; zero when MAD is zero or undefined.
robust_z <- function(x) {
  m <- stats::median(x, na.rm = TRUE); s <- stats::mad(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - m) / s
}

html_table <- function(d, digits = 4) {
  if (is.null(d) || !nrow(d)) return("<p class='muted'>None.</p>")
  num <- vapply(d, is.numeric, TRUE)
  cells <- vapply(d, function(v) if (is.numeric(v)) ifelse(is.na(v), "", format(v, big.mark = ",", digits = digits, scientific = FALSE, trim = TRUE))
                  else ifelse(is.na(v), "", esc(as.character(v))), character(nrow(d)))
  if (is.null(dim(cells))) cells <- matrix(cells, nrow = 1L)
  th <- paste0("<th", ifelse(num, " class='n'", ""), ">", esc(names(d)), "</th>", collapse = "")
  tr <- apply(cells, 1, function(r) paste0("<tr>", paste0("<td", ifelse(num, " class='n'", ""), ">", r, "</td>", collapse = ""), "</tr>"))
  paste0("<div class='tw'><table><thead><tr>", th, "</tr></thead><tbody>", paste(tr, collapse = ""), "</tbody></table></div>")
}

html_img <- function(path, alt) sprintf("<figure><img alt='%s' src='data:image/png;base64,%s'/></figure>", esc(alt), b64(path))

html_page <- function(title, subtitle, body) {
  c("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>", esc(title), "</title><style>",
    "body{font-family:-apple-system,Helvetica,Arial,sans-serif;color:#191919;max-width:1150px;margin:2em auto;padding:0 1em;line-height:1.45}",
    "h1{font-size:1.5em}h2{font-size:1.15em;margin-top:2em;border-bottom:1px solid #e6e6e6}h3{font-size:1em}table{border-collapse:collapse;font-size:12px}",
    "td,th{padding:3px 8px;border-bottom:1px solid #eee;text-align:left;vertical-align:top}th{background:#f6f6f6}.n{text-align:right;font-variant-numeric:tabular-nums}",
    ".tw{overflow-x:auto}.muted{color:#666}.banner{padding:.6em 1em;border-left:4px solid #dc3c3d;background:#fdf0f0}.ok{border-left-color:#0aac23;background:#f0faf2}",
    "figure{margin:1em 0}img{max-width:100%}code{background:#f3f3f3;padding:0 3px}li{margin:.3em 0}</style></head><body>",
    "<h1>", esc(title), "</h1>", "<p class='muted'>", subtitle, "</p>", body, "</body></html>")
}

base_par <- function(mar = c(4.2, 4.8, 2.6, 1)) {
  graphics::par(mar = mar, col.axis = PALETTE[["muted"]], col.lab = PALETTE[["text"]], col.main = PALETTE[["text"]],
                fg = PALETTE[["muted"]], las = 1, cex.axis = 0.8, family = "sans")
}

# Short axis labels: drop the longest prefix shared by all sample IDs.
short_labels <- function(x) {
  if (length(x) < 2) return(x)
  p <- x[1]; for (s in x[-1]) while (nchar(p) && !startsWith(s, p)) p <- substr(p, 1, nchar(p) - 1)
  out <- substring(x, nchar(p) + 1); if (any(!nzchar(out))) x else out
}

versions_table <- function(items) data.frame(item = names(items), value = unname(unlist(lapply(items, function(v) paste(v, collapse = ", ")))))

# rbind for data frames whose columns differ; missing columns are filled with NA.
rbind_fill <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs); if (!length(dfs)) return(data.frame())
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) { for (k in setdiff(cols, names(d))) d[[k]] <- NA; d[, cols, drop = FALSE] }))
}
