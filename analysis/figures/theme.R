# shared look and shared data entry for every MixMaSTR figure.
# source this at the top of a figure script and use nothing else for colour.

library(ggplot2)
library(readr)
library(dplyr)
library(ragg)

# ---------------------------------------------------------------- levels ----

# 1:1 is not a level. major and minor are not identifiable there, so it is
# dropped in load_calls and refused by ratio_factor.
mixmastr_ratios <- c("3:1", "9:1", "19:1")

# directed major:minor. 19:1 has only the first four, so keep all six as levels
# and let the two 19:1 cells come out empty rather than silently reordering.
mixmastr_pairs <- c("C:P", "C:T", "P:C", "P:T", "T:C", "T:P")

mixmastr_statuses <- c("correct", "wrong", "unresolved")

mixmastr_contributors <- c("major", "minor")

# ---------------------------------------------------------------- colour ----

# fixed names, so a colour carries one meaning across the whole figure set.
# every pair below was checked in OKLab under simulated deuteranopia,
# protanopia and tritanopia: normal-vision separation >= 15, worst CVD
# separation >= 9.9. grey is the neutral slot everywhere, always meaning
# "nothing was resolved" or "no axis to work with".

pal_status <- c(
  correct    = "#009E73",
  wrong      = "#B2182B",
  unresolved = "#BFBFBF"
)

pal_method <- c(
  molecule      = "#0072B2",
  `length-only` = "#E69F00"
)

# which molecular axis was available at a call
pal_axis <- c(
  none             = "#BFBFBF",
  snp              = "#CC79A7",
  structure        = "#999933",
  `snp+structure`  = "#332288"
)

# peel figures: what the stutter model keeps against what it folds away
pal_peel <- c(
  kept    = "#0072B2",
  stutter = "#BFBFBF"
)

# grey #BFBFBF sits at 1.8:1 against white, so anything filled with it needs a
# printed count or a direct label. never rely on the fill alone to be read.

scale_fill_status <- function(name = "call", ...) {
  scale_fill_manual(name = name, values = pal_status, drop = FALSE, ...)
}

scale_colour_status <- function(name = "call", ...) {
  scale_colour_manual(name = name, values = pal_status, drop = FALSE, ...)
}

scale_fill_method <- function(name = "method", ...) {
  scale_fill_manual(name = name, values = pal_method, drop = FALSE, ...)
}

scale_colour_method <- function(name = "method", ...) {
  scale_colour_manual(name = name, values = pal_method, drop = FALSE, ...)
}

scale_fill_axis <- function(name = "axis available", ...) {
  scale_fill_manual(name = name, values = pal_axis, drop = FALSE, ...)
}

scale_colour_axis <- function(name = "axis available", ...) {
  scale_colour_manual(name = name, values = pal_axis, drop = FALSE, ...)
}

scale_fill_peel <- function(name = "peak", ...) {
  scale_fill_manual(name = name, values = pal_peel, drop = FALSE, ...)
}

# ----------------------------------------------------------------- theme ----

theme_mixmastr <- function(base_size = 10, base_family = "") {
  ink <- "#1A1A1A"
  soft <- "#4D4D4D"
  rule <- "#E6E6E6"

  theme_bw(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # axis text lands at 8.5pt, the print floor
      text = element_text(family = base_family, size = base_size, colour = ink),
      axis.text = element_text(size = rel(0.85), colour = soft),
      axis.title = element_text(size = rel(1), colour = ink),
      axis.title.x = element_text(margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6), angle = 90),
      axis.ticks = element_line(colour = rule, linewidth = 0.3),
      axis.ticks.length = unit(2, "pt"),

      panel.background = element_rect(fill = "white", colour = NA),
      panel.border = element_rect(fill = NA, colour = rule, linewidth = 0.4),
      panel.grid.major = element_line(colour = rule, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(8, "pt"),

      # strips get room and are never clipped, facet names are long here
      strip.background = element_rect(fill = "#F2F2F2", colour = NA),
      strip.text = element_text(size = rel(0.9), colour = ink,
                                margin = margin(4, 5, 4, 5)),
      strip.clip = "off",

      # legend outside the panel, one row under the plot
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "left",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(9, "pt"),
      legend.text = element_text(size = rel(0.85), colour = soft),
      legend.title = element_text(size = rel(0.85), colour = ink),
      legend.margin = margin(2, 0, 0, 0),

      plot.title = element_text(size = rel(1.05), colour = ink, hjust = 0,
                                margin = margin(b = 3)),
      plot.subtitle = element_text(size = rel(0.9), colour = soft, hjust = 0,
                                   margin = margin(b = 6)),
      plot.caption = element_text(size = rel(0.75), colour = soft, hjust = 0,
                                  margin = margin(t = 6)),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(6, 8, 6, 6),

      complete = TRUE
    )
}

theme_set(theme_mixmastr())

# ------------------------------------------------------------------ data ----

# figure scripts get run from wherever, so find the repo by a file we need
mixmastr_root <- function(start = getwd()) {
  dir <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "analysis", "results", "calls.tsv"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent, dir)) stop("cannot find the MixMaSTR repo above ", start)
    dir <- parent
  }
}

ratio_factor <- function(x) {
  x <- as.character(x)
  if (any(x == "1:1", na.rm = TRUE)) {
    stop("1:1 is not identifiable and must not appear in a figure")
  }
  unknown <- setdiff(unique(x[!is.na(x)]), mixmastr_ratios)
  if (length(unknown)) {
    stop("unexpected ratio: ", paste(unknown, collapse = ", "))
  }
  factor(x, levels = mixmastr_ratios)
}

status_factor <- function(x) {
  factor(as.character(x), levels = mixmastr_statuses)
}

# the two flags in calls.tsv say what the molecule method had to work with.
# loci with neither, D22S1045 above all, must not be credited to an axis.
axis_factor <- function(snp_informative, structure_informative) {
  snp <- as.integer(snp_informative) > 0
  str <- as.integer(structure_informative) > 0
  out <- ifelse(snp & str, "snp+structure",
         ifelse(snp, "snp",
         ifelse(str, "structure", "none")))
  factor(out, levels = names(pal_axis))
}

# rule 1 lives here and only here. every figure reads its calls through this.
load_calls <- function(path = file.path(mixmastr_root(), "analysis", "results", "calls.tsv")) {
  calls <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  calls <- dplyr::filter(calls, .data$ratio != "1:1")

  calls$ratio <- ratio_factor(calls$ratio)
  calls$pair <- factor(calls$pair, levels = mixmastr_pairs)
  calls$contributor <- factor(calls$contributor, levels = mixmastr_contributors)
  calls$status <- status_factor(calls$status)
  calls$length_only_status <- status_factor(calls$length_only_status)
  calls$axis <- axis_factor(calls$snp_informative, calls$structure_informative)

  # chrY is the phi anchor, not a deconvolution result. it is left in, so a
  # figure that wants autosomes only has to say so.
  calls
}

# ---------------------------------------------------------------- output ----

# width and height in inches. png at 300 dpi for the draft, pdf for the thesis.
save_figure <- function(plot, name, width, height, dpi = 300) {
  out_dir <- file.path(mixmastr_root(), "analysis", "figures", "out")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  png <- file.path(out_dir, paste0(name, ".png"))
  pdf <- file.path(out_dir, paste0(name, ".pdf"))

  ggsave(png, plot, device = ragg::agg_png, width = width, height = height,
         units = "in", dpi = dpi, bg = "white")
  ggsave(pdf, plot, device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf,
         width = width, height = height, units = "in", bg = "white")

  invisible(c(png = png, pdf = pdf))
}
