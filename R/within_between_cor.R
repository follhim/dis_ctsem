# Within- and between-person correlation table (psych::statsBy)
# ---------------------------------------------------------------
# Layout (k variables -> (k+1) x (k+1) table, plus the label column):
#
#   Variable                 | M (SD) between | 1      | 2      | 3
#   1. Var A                 | m (sd)         | —      | within | within
#   2. Var B                 | m (sd)         | betw.  | —      | within
#   3. Var C                 | m (sd)         | betw.  | betw.  | —
#   M (SD) within            |                | m (sd) | m (sd) | m (sd)
#
# Upper triangle = within-person correlations (person-mean-centered scores)
# Lower triangle = between-person correlations (person means)
# M (SD) between = mean and SD of person means (each person counted once)
# M (SD) within  = grand mean across observations and pooled within-person SD
# Bold = p < alpha. Optionally writes an APA-style Excel file.
#
# Usage:
#   source("R/within_between_cor.R")
#   wb_cor <- within_between_cor(
#     data   = data,
#     vars   = c("esm24", "esm_na", "esm_dis"),
#     group  = "id",
#     labels = c("Stressful situations", "Negative affect", "Disorganized experiences"),
#     file   = "table/within_between_cor.xlsx"
#   )
#   wb_cor$table          # formatted table (character)
#   wb_cor$r; wb_cor$p    # numeric correlation / p matrices
#   wb_cor$desc           # numeric M/SD within and between
#
# Notes:
# - Person-level (time-invariant) variables, e.g. zdis, have no within-person
#   variance, so their within-person correlations and SD are NA (shown as "—").
# - p-values are psych's: within uses N - k - 2 df (N observations, k persons);
#   between uses k - 2 df. Between-person r is psych's correlation of person means
#   across observations, so persons with more observations weigh more.

within_between_cor <- function(data, vars, group,
                               labels = vars,
                               file   = NULL,
                               alpha  = .05,
                               digits = 2,
                               title  = "Within- and Between-Person Correlations",
                               table_number = "Table X") {
  stopifnot(length(labels) == length(vars), length(group) == 1)
  missing_cols <- setdiff(c(group, vars), names(data))
  if (length(missing_cols)) stop("Not in data: ", paste(missing_cols, collapse = ", "))

  d <- as.data.frame(data)[, c(group, vars)]
  d[vars] <- lapply(d[vars], function(x) as.numeric(x))   # drops haven labels
  d[[group]] <- as.vector(d[[group]])

  sb <- suppressWarnings(psych::statsBy(d, group = group, cors = TRUE))

  k  <- length(vars)
  rw <- unname(as.matrix(sb$rwg)); rb <- unname(as.matrix(sb$rbg))
  pw <- unname(as.matrix(sb$pwg)); pb <- unname(as.matrix(sb$pbg))
  if (!all(dim(rw) == k, dim(rb) == k))
    stop("statsBy returned an unexpected number of variables; check that all vars are numeric.")

  up <- upper.tri(diag(k)); lo <- lower.tri(diag(k))
  r <- p <- matrix(NA_real_, k, k, dimnames = list(labels, labels))
  r[up] <- rw[up]; p[up] <- pw[up]
  r[lo] <- rb[lo]; p[lo] <- pb[lo]

  # ---- descriptives ---------------------------------------------------------
  pm <- sapply(vars, function(v) {
    m <- tapply(d[[v]], d[[group]], mean, na.rm = TRUE)
    m[is.nan(m)] <- NA
    m
  })
  pm <- matrix(pm, ncol = k)                          # persons x vars
  within_sd <- vapply(vars, function(v) {
    x   <- d[[v]]
    dev <- x - ave(x, d[[group]], FUN = function(z) mean(z, na.rm = TRUE))
    ok  <- !is.na(dev)
    n   <- sum(ok); g <- length(unique(d[[group]][ok]))
    if (n - g <= 0 || sum(dev[ok]^2) == 0) return(NA_real_)
    sqrt(sum(dev[ok]^2) / (n - g))                    # pooled within-person SD
  }, numeric(1))
  desc <- data.frame(
    M_w  = vapply(vars, function(v) mean(d[[v]], na.rm = TRUE), numeric(1)),
    SD_w = within_sd,
    M_b  = colMeans(pm, na.rm = TRUE),
    SD_b = apply(pm, 2, stats::sd, na.rm = TRUE),
    row.names = vars
  )

  # ---- formatting -------------------------------------------------------------
  fmt_r <- function(x) {
    out <- ifelse(is.na(x), "—", formatC(x, format = "f", digits = digits))
    sub("^(-?)0\\.", "\\1.", out)                      # APA: no leading zero
  }
  fmt_msd <- function(m, s) {
    f <- function(x) formatC(x, format = "f", digits = digits)
    ifelse(is.na(m), "—",
           ifelse(is.na(s), paste0(f(m), " (—)"), paste0(f(m), " (", f(s), ")")))
  }

  cells <- matrix(fmt_r(r), k, k)
  diag(cells) <- "—"

  # rows 1..k: variables; row k+1: within M (SD). Column 1 = between M (SD).
  body <- rbind(
    cbind(fmt_msd(desc$M_b, desc$SD_b), cells),
    c("", fmt_msd(desc$M_w, desc$SD_w))
  )
  tab <- data.frame(
    Variable = c(paste0(seq_len(k), ". ", labels), "M (SD) within-person"),
    body, check.names = FALSE, stringsAsFactors = FALSE
  )
  names(tab) <- c("Variable", "M (SD) between-person", as.character(seq_len(k)))

  # significance, aligned with tab[, -1]: (k+1) x (k+1); only correlation cells
  sig_r <- !is.na(p) & p < alpha
  diag(sig_r) <- FALSE
  sig <- matrix(FALSE, k + 1, k + 1)
  sig[seq_len(k), 1 + seq_len(k)] <- sig_r

  has_data <- rowSums(!is.na(d[vars])) > 0          # rows with at least one value
  n_obs <- sum(has_data)
  n_grp <- length(unique(d[[group]][has_data]))
  note <- sprintf(paste(
    "Note. Within-person correlations (person-mean-centered) are above the diagonal;",
    "between-person correlations (person means) are below the diagonal.",
    "Bold values indicate p < %s. Between-person M (SD) = mean and SD of person means;",
    "within-person M (SD) = grand mean across observations and pooled within-person SD.",
    "N = %d observations from %d persons."),
    sub("^0\\.", ".", format(alpha)), n_obs, n_grp)

  # ---- Excel ----------------------------------------------------------------------
  if (!is.null(file)) {
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    wb <- openxlsx::createWorkbook()
    sh <- "Correlations"
    openxlsx::addWorksheet(wb, sh, gridLines = FALSE)
    font <- "Times New Roman"
    st   <- function(...) openxlsx::createStyle(fontName = font, fontSize = 11, ...)
    ncol_tab <- ncol(tab)                            # label column + (k+1)

    openxlsx::writeData(wb, sh, table_number, startRow = 1)
    openxlsx::writeData(wb, sh, title,        startRow = 2)
    openxlsx::addStyle(wb, sh, st(textDecoration = "bold"),   rows = 1, cols = 1)
    openxlsx::addStyle(wb, sh, st(textDecoration = "italic"), rows = 2, cols = 1)

    openxlsx::writeData(wb, sh, tab, startRow = 4,
                        headerStyle = st(halign = "center", border = "TopBottom", wrapText = TRUE))
    first <- 5; last <- first + k              # k variable rows + 1 within row
    openxlsx::addStyle(wb, sh, st(), rows = first:last, cols = 1, gridExpand = TRUE)
    openxlsx::addStyle(wb, sh, st(halign = "center"), rows = first:last,
                       cols = 2:ncol_tab, gridExpand = TRUE)
    for (i in seq_len(nrow(sig))) for (j in seq_len(ncol(sig))) if (sig[i, j])
      openxlsx::addStyle(wb, sh, st(halign = "center", textDecoration = "bold"),
                         rows = first + i - 1, cols = j + 1)
    # thin rule above the within-person row, and the closing rule
    openxlsx::addStyle(wb, sh, openxlsx::createStyle(border = "TopBottom"),
                       rows = last, cols = 1:ncol_tab, gridExpand = TRUE, stack = TRUE)

    openxlsx::writeData(wb, sh, note, startRow = last + 2)
    openxlsx::mergeCells(wb, sh, cols = 1:ncol_tab, rows = last + 2)
    openxlsx::addStyle(wb, sh, st(wrapText = TRUE, valign = "top"), rows = last + 2, cols = 1)
    openxlsx::setRowHeights(wb, sh, rows = 4, heights = 30)
    openxlsx::setRowHeights(wb, sh, rows = last + 2, heights = 60)
    openxlsx::setColWidths(wb, sh, cols = 1:ncol_tab, widths = c(30, 16, rep(12, k)))
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    message("Saved: ", file)
  }

  invisible(list(table = tab, sig = sig, r = r, p = p, desc = desc, note = note, statsBy = sb))
}
