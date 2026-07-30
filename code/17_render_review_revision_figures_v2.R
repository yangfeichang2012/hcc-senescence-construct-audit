#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: 17_render_review_revision_figures_v2.R <staging_dir>")
stage <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
plot_dir <- file.path(stage, "plot_data")
fig_dir <- file.path(stage, "figures")

support <- "#0072B2"
stop_col <- "#D55E00"
context <- "#CC79A7"
neutral <- "#7F7F7F"
missing_col <- "#D9D9D9"
ink <- "#222222"
paper <- "#FFFFFF"

read_tsv <- function(name) {
  read.delim(
    file.path(plot_dir, name),
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA")
  )
}

render_three <- function(base, width, height, draw_fun) {
  svg_path <- file.path(fig_dir, paste0(base, ".svg"))
  png_path <- file.path(fig_dir, paste0(base, ".png"))
  pdf_path <- file.path(fig_dir, paste0(base, ".pdf"))

  svglite::svglite(svg_path, width = width, height = height, bg = paper)
  draw_fun()
  dev.off()

  ragg::agg_png(
    png_path,
    width = width,
    height = height,
    units = "in",
    res = 300,
    background = paper,
    scaling = 1
  )
  draw_fun()
  dev.off()

  grDevices::cairo_pdf(pdf_path, width = width, height = height, bg = paper, onefile = TRUE)
  draw_fun()
  dev.off()
}

category_color <- function(x) {
  unname(c(
    support = support,
    stop_or_limitation = stop_col,
    context = context,
    neutral = missing_col
  )[x])
}

wrap_label <- function(x, width = 24) {
  vapply(x, function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1))
}

# F1 -------------------------------------------------------------------------
f1 <- read_tsv("F1_evidence_architecture.tsv")
dataset_order <- unique(f1$dataset)
phase_order <- c("v1.2", "v1.3", "v2.0.3")

draw_f1 <- function() {
  layout(matrix(c(1, 2), nrow = 2), heights = c(1.05, 2.25))
  par(family = "sans", ps = 11)

  par(mar = c(1, 1, 3, 1))
  plot.new()
  plot.window(xlim = c(0.4, 3.6), ylim = c(0, 1))
  box_x <- c(1, 2, 3)
  box_half_width <- c(0.36, 0.36, 0.43)
  box_cex <- c(0.92, 0.92, 0.82)
  box_fill <- c(support, context, stop_col)
  box_text <- c(
    "Layer A · v1.2\nResponsiveness\n5 datasets · N=33",
    "Layer B · v1.3\nTiered calibration\n4 datasets · N=53",
    "Layer C · v2.0.3\nInternal transport + stop\n10 datasets · unique N=92"
  )
  for (i in seq_along(box_x)) {
    rect(
      box_x[i] - box_half_width[i],
      0.30,
      box_x[i] + box_half_width[i],
      0.72,
      col = box_fill[i],
      border = NA
    )
    text(box_x[i], 0.51, box_text[i], col = "white", cex = box_cex[i], font = 2)
  }
  arrows(1.38, 0.51, 1.62, 0.51, length = 0.08, lwd = 1.5, col = neutral)
  arrows(2.38, 0.51, 2.54, 0.51, length = 0.08, lwd = 1.5, col = neutral)
  text(2, 0.88, "Evidence layers answer different questions; effects are not pooled", cex = 1.05, font = 2, col = ink)
  text(2, 0.12, "N=33 and N=53 are nested within N=92; GSE279929 contributes the six v2-only samples", cex = 0.88, col = ink)
  title("A. Frozen evidence architecture", adj = 0, cex.main = 1.2)

  par(mar = c(4.5, 9.5, 3.2, 1.2))
  plot.new()
  plot.window(xlim = c(0.5, 3.5), ylim = c(0.5, length(dataset_order) + 0.5), xaxs = "i", yaxs = "i")
  for (i in seq_along(dataset_order)) {
    for (j in seq_along(phase_order)) {
      row <- f1[f1$dataset == dataset_order[i] & f1$phase == phase_order[j], , drop = FALSE]
      y <- length(dataset_order) - i + 1
      fill <- category_color(row$category)
      rect(j - 0.47, y - 0.43, j + 0.47, y + 0.43, col = fill, border = "white", lwd = 1.5)
      role_short <- switch(
        row$role,
        "TRAIN_HCC_POSITIVE" = "HCC train",
        "TRAIN_HCC_MODERATE" = "HCC train",
        "TRAIN_CROSS_TISSUE_POSITIVE_AND_QUIESCENCE" = "Cross-tissue train",
        "ADVERSARIAL_LINEAGE" = "Lineage challenge",
        "ADVERSARIAL_APOPTOSIS" = "Apoptosis challenge",
        "ADVERSARIAL_OXIDATIVE_DAMAGE" = "Damage challenge",
        "ADVERSARIAL_HNF4A_RESTORE" = "Lineage restore",
        "ADVERSARIAL_HNF4A_LOSS" = "Lineage loss",
        "LOCKED_ADVERSARIAL_HYPOXIA" = "Locked hypoxia",
        row$role
      )
      text(j, y, wrap_label(role_short, 16), cex = 0.72, col = ifelse(row$category == "neutral", neutral, "white"), font = ifelse(row$category == "neutral", 1, 2))
    }
  }
  axis(1, at = 1:3, labels = phase_order, tick = FALSE, line = 0.5, cex.axis = 0.95, font = 2)
  axis(2, at = length(dataset_order):1, labels = paste0(dataset_order, "  (N=", f1$biological_sample_count[match(dataset_order, f1$dataset)], ")"), las = 1, tick = FALSE, cex.axis = 0.82)
  box(col = neutral)
  title("B. Dataset reuse and fixed roles", adj = 0, cex.main = 1.2)
  legend(
    "bottom",
    inset = c(0, -0.28),
    xpd = TRUE,
    horiz = TRUE,
    bty = "n",
    fill = c(support, context, stop_col, missing_col),
    legend = c("Training/support", "Context/challenge", "Locked stop/limitation", "Not used"),
    cex = 0.82
  )
}
render_three("F1_evidence_architecture_and_dataset_reuse", 7.5, 7.5, draw_f1)

# F2 -------------------------------------------------------------------------
f2 <- read_tsv("F2_native_model_construct_responses.tsv")
model_order <- c("hUSI_rawrho_v1", "SenMayo_rank_v1")

point_panel <- function(data, title_text, xlim, show_xlab = TRUE) {
  data <- data[order(data$source_row), , drop = FALSE]
  n <- nrow(data)
  y <- rev(seq_len(n))
  par(mar = c(ifelse(show_xlab, 4.2, 2.2), 14.2, 3.1, 1.0))
  plot.new()
  plot.window(xlim = xlim, ylim = c(0.5, n + 0.5), xaxs = "i", yaxs = "i")
  abline(v = 0, col = neutral, lty = 2, lwd = 1.3)
  abline(h = seq(0.5, n + 0.5, 1), col = "#F0F0F0", lwd = 0.8)
  observed <- !is.na(data$native_delta)
  cols <- category_color(data$color_class)
  pch <- ifelse(data$inferential_class %in% c("PRIMARY_ANCHOR", "INFERENTIAL"), 16, 1)
  segments(0, y[observed], data$native_delta[observed], y[observed], col = cols[observed], lwd = 1.4)
  points(data$native_delta[observed], y[observed], pch = pch[observed], col = cols[observed], bg = cols[observed], cex = 1.15, lwd = 1.4)
  if (any(!observed)) {
    x_na <- xlim[1] + 0.06 * diff(xlim)
    points(rep(x_na, sum(!observed)), y[!observed], pch = 4, col = missing_col, cex = 1.3, lwd = 2)
    text(rep(x_na, sum(!observed)), y[!observed], " NA", pos = 4, cex = 0.7, col = neutral)
  }
  axis(2, at = y, labels = wrap_label(data$row_label, 31), las = 1, tick = FALSE, cex.axis = 0.70)
  axis(1, cex.axis = 0.8)
  box(col = neutral)
  title(title_text, adj = 0, cex.main = 1.02)
  if (show_xlab) mtext("Frozen native delta", side = 1, line = 2.5, cex = 0.85)
}

draw_f2 <- function() {
  layout(matrix(1:4, nrow = 2, byrow = TRUE), heights = c(1, 1))
  par(family = "sans", ps = 11, oma = c(0.2, 0.2, 0.2, 0.2))
  point_panel(f2[f2$phase == "v1.2" & f2$model_id == model_order[1], ], "A1. v1.2 · hUSI", c(-0.11, 0.11))
  point_panel(f2[f2$phase == "v1.2" & f2$model_id == model_order[2], ], "A2. v1.2 · SenMayo", c(-0.09, 0.09))
  point_panel(f2[f2$phase == "v1.3" & f2$model_id == model_order[1], ], "B1. v1.3 · hUSI", c(-0.11, 0.11))
  point_panel(f2[f2$phase == "v1.3" & f2$model_id == model_order[2], ], "B2. v1.3 · SenMayo", c(-0.09, 0.09))
}
render_three("F2_native_model_construct_responses", 7.5, 8.75, draw_f2)

# F3 -------------------------------------------------------------------------
f3 <- read_tsv("F3_transport_and_adversarial.tsv")

f3_panel <- function(data, title_text) {
  n <- nrow(data)
  y <- rev(seq_len(n))
  par(mar = c(3.8, 15.2, 3.0, 1.0))
  plot.new()
  plot.window(xlim = c(-0.10, 0.70), ylim = c(0.5, n + 0.5), xaxs = "i", yaxs = "i")
  abline(v = 0, col = neutral, lty = 2, lwd = 1.3)
  abline(h = seq(0.5, n + 0.5, 1), col = "#F1F1F1", lwd = 0.8)
  cols <- category_color(data$color_class)
  shape <- ifelse(
    is.na(data$target_crosses_0_5),
    17,
    ifelse(tolower(data$target_crosses_0_5) == "true", 16, 1)
  )
  segments(0, y, data$probability_delta, y, col = cols, lwd = 1.4)
  points(data$probability_delta, y, pch = shape, col = cols, bg = cols, cex = 1.2, lwd = 1.5)
  axis(2, at = y, labels = wrap_label(data$row_label, 43), las = 1, tick = FALSE, cex.axis = 0.67)
  axis(1, at = seq(-0.1, 0.7, by = 0.1), cex.axis = 0.78)
  box(col = neutral)
  title(title_text, adj = 0, cex.main = 1.02)
  mtext("Frozen target − reference probability difference", side = 1, line = 2.4, cex = 0.82)
}

draw_f3 <- function() {
  layout(matrix(1:3, ncol = 1), heights = c(0.9, 0.8, 1.4))
  par(family = "sans", ps = 11, oma = c(0.2, 0.2, 0.2, 0.2))
  panels <- unique(f3$panel)
  for (panel_name in panels) f3_panel(f3[f3$panel == panel_name, ], panel_name)
}
render_three("F3_internal_transport_and_adversarial_checks", 7.5, 8.0, draw_f3)

# F4 -------------------------------------------------------------------------
f4 <- read_tsv("F4_coefficient_stability.tsv")
fold_order <- unique(f4$fold_id)

f4_panel <- function(data, title_text, col) {
  data <- data[match(fold_order, data$fold_id), , drop = FALSE]
  y <- rev(seq_along(fold_order))
  par(mar = c(4.0, 10.4, 3.0, 1.0))
  plot.new()
  plot.window(xlim = c(-0.05, 1.50), ylim = c(0.5, length(y) + 0.5), xaxs = "i", yaxs = "i")
  abline(v = 0, col = neutral, lty = 2, lwd = 1.3)
  abline(h = seq(0.5, length(y) + 0.5, 1), col = "#F1F1F1", lwd = 0.8)
  segments(0, y, data$value, y, col = col, lwd = 1.4)
  points(data$value, y, pch = 16, col = col, cex = 1.1)
  axis(2, at = y, labels = fold_order, las = 1, tick = FALSE, cex.axis = 0.72)
  axis(1, at = seq(0, 1.5, by = 0.25), cex.axis = 0.75)
  box(col = neutral)
  title(title_text, adj = 0, cex.main = 1.0)
  mtext("Frozen coefficient", side = 1, line = 2.4, cex = 0.82)
}

draw_f4 <- function() {
  layout(matrix(1:3, nrow = 1))
  par(family = "sans", ps = 11, oma = c(2.0, 0.2, 0.2, 0.2))
  f4_panel(f4[f4$coefficient == "beta1_core", ], "A. Core", support)
  f4_panel(f4[f4$coefficient == "beta2_exit", ], "B. Cell-cycle exit", context)
  f4_panel(f4[f4$coefficient == "beta3_confounder", ], "C. Confounder", stop_col)
  mtext("No confidence intervals were estimated", outer = TRUE, side = 1, line = 0.0, cex = 0.82, col = ink)
}
render_three("F4_coefficients_across_development_fits", 7.5, 6.0, draw_f4)

# FS1 ------------------------------------------------------------------------
fs1 <- read_tsv("FS1_coverage_and_estimability.tsv")

coverage_color <- function(value, status) {
  if (is.na(value)) return(missing_col)
  if (grepl("FAIL|NOT_ESTIMATED", status)) return(stop_col)
  ramp <- grDevices::colorRampPalette(c("#D9EAF3", support))(101)
  idx <- max(1, min(101, round(value * 100) + 1))
  ramp[idx]
}

coverage_panel <- function(data, title_text, dataset_order, feature_order, cex_text = 0.72) {
  par(mar = c(6.7, 8.8, 3.0, 1.0))
  plot.new()
  plot.window(xlim = c(0.5, length(feature_order) + 0.5), ylim = c(0.5, length(dataset_order) + 0.5), xaxs = "i", yaxs = "i")
  for (i in seq_along(dataset_order)) {
    for (j in seq_along(feature_order)) {
      row <- data[data$dataset == dataset_order[i] & data$feature_id == feature_order[j], , drop = FALSE]
      y <- length(dataset_order) - i + 1
      if (nrow(row) == 0) {
        fill <- missing_col
        label <- "NA"
        text_col <- neutral
      } else {
        fill <- coverage_color(row$coverage_fraction[1], row$status[1])
        label <- ifelse(is.na(row$coverage_fraction[1]), "NA", sprintf("%.3f", row$coverage_fraction[1]))
        text_col <- ifelse(fill %in% c(missing_col, "#D9EAF3"), ink, "white")
      }
      rect(j - 0.47, y - 0.43, j + 0.47, y + 0.43, col = fill, border = "white", lwd = 1.2)
      text(j, y, label, cex = cex_text, col = text_col, font = 2)
    }
  }
  axis(1, at = seq_along(feature_order), labels = feature_order, las = 2, tick = FALSE, cex.axis = 0.66)
  axis(2, at = length(dataset_order):1, labels = dataset_order, las = 1, tick = FALSE, cex.axis = 0.76)
  box(col = neutral)
  title(title_text, adj = 0, cex.main = 1.0)
}

draw_fs1 <- function() {
  layout(matrix(1:3, nrow = 1), widths = c(0.85, 0.85, 2.5))
  par(family = "sans", ps = 11, oma = c(2.0, 0.2, 0.2, 0.2))
  d12 <- fs1[fs1$phase == "v1.2", ]
  d13 <- fs1[fs1$phase == "v1.3", ]
  d2 <- fs1[fs1$phase == "v2.0.3", ]
  coverage_panel(d12, "A. v1.2", unique(d12$dataset), c("hUSI_rawrho_v1", "SenMayo_rank_v1"), 0.76)
  coverage_panel(d13, "B. v1.3", unique(d13$dataset), c("hUSI_rawrho_v1", "SenMayo_rank_v1"), 0.76)
  coverage_panel(d2, "C. v2.0.3", unique(d2$dataset), unique(d2$feature_id), 0.66)
  mtext("Blue = coverage pass; orange = failed coverage; gray = explicit NA / not estimable", outer = TRUE, side = 1, line = 0.0, cex = 0.82)
}
render_three("FS1_coverage_and_estimability", 7.5, 6.0, draw_fs1)

# FS2 ------------------------------------------------------------------------
fs2 <- read_tsv("FS2_orthogonal_construct_matrix.tsv")
contrast_key <- paste(fs2$dataset, fs2$cell_model, fs2$target_group, fs2$reference_group, sep = " | ")
contrast_order <- unique(contrast_key)
module_order <- unique(fs2$module_id)
finite_values <- fs2$median_control_centered_module_delta[is.finite(fs2$median_control_centered_module_delta)]
limit <- max(abs(finite_values))
negative_ramp <- grDevices::colorRampPalette(c(stop_col, "#F7F7F7"))(101)
positive_ramp <- grDevices::colorRampPalette(c("#F7F7F7", support))(101)
diverging_ramp <- grDevices::colorRampPalette(c(stop_col, "#F7F7F7", support))(201)

matrix_color <- function(value) {
  if (is.na(value)) return(missing_col)
  scaled <- max(-1, min(1, value / limit))
  if (scaled < 0) {
    negative_ramp[round((scaled + 1) * 100) + 1]
  } else {
    positive_ramp[round(scaled * 100) + 1]
  }
}

draw_fs2 <- function() {
  par(family = "sans", ps = 11, mar = c(7.2, 14.0, 5.2, 1.0))
  plot.new()
  plot.window(xlim = c(0.5, length(module_order) + 0.5), ylim = c(0.5, length(contrast_order) + 0.5), xaxs = "i", yaxs = "i")
  for (i in seq_along(contrast_order)) {
    for (j in seq_along(module_order)) {
      row <- fs2[contrast_key == contrast_order[i] & fs2$module_id == module_order[j], , drop = FALSE]
      y <- length(contrast_order) - i + 1
      value <- if (nrow(row) == 0) NA_real_ else row$median_control_centered_module_delta[1]
      rect(j - 0.48, y - 0.44, j + 0.48, y + 0.44, col = matrix_color(value), border = "white", lwd = 0.8)
      if (is.na(value)) text(j, y, "NA", cex = 0.58, col = neutral, font = 2)
    }
  }
  axis(1, at = seq_along(module_order), labels = module_order, las = 2, tick = FALSE, cex.axis = 0.76)
  axis(2, at = length(contrast_order):1, labels = wrap_label(contrast_order, 38), las = 1, tick = FALSE, cex.axis = 0.70)
  lineage_start <- match("HOSHIDA_S3", module_order)
  if (!is.na(lineage_start)) abline(v = lineage_start - 0.5, col = context, lwd = 2.0)
  box(col = neutral)
  bar_left <- 2
  bar_right <- length(module_order) - 1
  bar_y0 <- length(contrast_order) + 1.35
  bar_y1 <- length(contrast_order) + 1.90
  for (k in seq_len(200)) {
    x0 <- bar_left + (k - 1) * (bar_right - bar_left) / 200
    x1 <- bar_left + k * (bar_right - bar_left) / 200
    rect(x0, bar_y0, x1, bar_y1, col = diverging_ramp[k], border = NA, xpd = TRUE)
  }
  rect(bar_left, bar_y0, bar_right, bar_y1, border = neutral, xpd = TRUE)
  text(c(bar_left, (bar_left + bar_right) / 2, bar_right), bar_y1 + 0.35,
       labels = sprintf("%.3f", c(-limit, 0, limit)), cex = 0.76, xpd = TRUE)
  text((bar_left + bar_right) / 2, bar_y1 + 0.90,
       "Median control-centered module delta", cex = 0.80, xpd = TRUE)
  rect(bar_right + 0.35, bar_y0, bar_right + 0.85, bar_y1,
       col = missing_col, border = neutral, xpd = TRUE)
  text(bar_right + 0.6, bar_y1 + 0.35, "NA", cex = 0.76, xpd = TRUE)
}
render_three("FS2_orthogonal_construct_matrix", 7.5, 8.75, draw_fs2)

cat("Rendered 6 review-revision figures in SVG, PNG, and PDF at PLOS production dimensions.\n")
