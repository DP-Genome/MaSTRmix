# the peel: raw peaks from molecules.tsv against the same peaks in peeled.tsv.
# three loci, one named mixture each, no averaging over anything.

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

# theme.R holds mixmastr_root, so find it the same way before it is loaded
find_up <- function(rel, dir = normalizePath(getwd())) {
  repeat {
    if (file.exists(file.path(dir, rel))) return(file.path(dir, rel))
    parent <- dirname(dir)
    if (identical(parent, dir)) stop("cannot find ", rel, " above ", getwd())
    dir <- parent
  }
}
source(find_up(file.path("analysis", "figures", "theme.R")))

root <- mixmastr_root()

# ------------------------------------------------------------------ loci ----

# the 21 autosomal loci, taken from calls.tsv rather than typed out
calls <- load_calls()
auto_loci <- calls |>
  filter(chromosome != "chrY") |>
  distinct(locus) |>
  pull(locus)

scored_mixtures <- calls |>
  distinct(mixture, ratio, pair) |>
  arrange(ratio, pair)

# ------------------------------------------------------------------ read ----

read_peel <- function(mixture) {
  key <- c("locus", "snp_haplotype", "structure_class", "motif", "CE")
  before <- read_tsv(file.path(root, "output", "runs", mixture, "molecules.tsv"),
                     show_col_types = FALSE, progress = FALSE)
  after <- read_tsv(file.path(root, "output", "runs", mixture, "peeled.tsv"),
                    show_col_types = FALSE, progress = FALSE)

  full_join(before, after, by = key, suffix = c("_before", "_after")) |>
    mutate(mixture = mixture,
           n_reads_before = coalesce(n_reads_before, 0),
           n_reads_after = coalesce(n_reads_after, 0)) |>
    filter(locus %in% auto_loci)
}

# stutter adds or drops one copy of whichever block is longest, so the rest of
# the motif is the invariant the peel can fold along. blank that one count out
# and peaks in the same series share a key.
lineage <- function(motif) {
  vapply(motif, function(m) {
    blocks <- str_match_all(m, "\\[([ACGT]+)\\](\\d+)")[[1]]
    if (nrow(blocks) == 0) return(m)
    longest <- which.max(as.integer(blocks[, 3]))
    parts <- paste0("[", blocks[, 2], "]", blocks[, 3])
    parts[longest] <- paste0("[", blocks[longest, 2], "]n")
    paste(parts, collapse = "_")
  }, character(1), USE.NAMES = FALSE)
}

stutter <- read_tsv(file.path(root, "config", "stutter_ratios.tsv"),
                    show_col_types = FALSE, progress = FALSE)

# how tall a peak would be if it were nothing but stutter off its two
# neighbours. sr_minus and sr_plus are the measured per-locus rates in
# config/stutter_ratios.tsv, applied to the raw counts one repeat either side
# within the same haplotype and lineage. a reference height, not the tool's
# own arithmetic, which the outputs do not record.
expected_stutter <- function(d) {
  d |>
    left_join(stutter, by = "locus") |>
    group_by(mixture, locus, snp_haplotype, lineage) |>
    mutate(
      parent_up = vapply(CE, function(c) sum(n_reads_before[abs(CE - (c + 1)) < 1e-6]), numeric(1)),
      parent_dn = vapply(CE, function(c) sum(n_reads_before[abs(CE - (c - 1)) < 1e-6]), numeric(1)),
      expected = sr_minus * parent_up + sr_plus * parent_dn
    ) |>
    ungroup()
}

# ---------------------------------------------------------------- panels ----

# one named mixture and locus per row of panels. each row makes a different
# point, so nothing here is interchangeable with anything else.
panels <- tribble(
  ~mixture,  ~locus,     ~split,
  "C3_P1",   "D13S317",  "hap",
  "C1_P3",   "D5S818",   "hap",
  "C1_T3",   "D3S1358",  "lineage"
)

peaks <- bind_rows(lapply(unique(panels$mixture), read_peel)) |>
  mutate(lineage = lineage(motif)) |>
  expected_stutter() |>
  inner_join(panels, by = c("mixture", "locus"))

# D3S1358 has ten structure lineages. the two that carry alleles are drawn;
# the count left out is printed in the caption, not quietly dropped.
d3_keep <- c("[TCTA]1_[TCTG]2_[TCTA]n", "[TCTA]1_[TCTG]3_[TCTA]n")
d3_all <- filter(peaks, locus == "D3S1358")
d3_left_out <- d3_all |>
  filter(!lineage %in% d3_keep) |>
  summarise(n_peaks = n(),
            before = sum(n_reads_before),
            drawn = sum(d3_all$n_reads_before[d3_all$lineage %in% d3_keep]),
            total = sum(d3_all$n_reads_before))

peaks <- peaks |>
  filter(locus != "D3S1358" | lineage %in% d3_keep) |>
  mutate(track = if_else(split == "hap", snp_haplotype, lineage))

# row totals over every peak at the locus, before any panel trimming, so the
# conservation statement in each strip covers the whole locus
locus_totals <- bind_rows(lapply(unique(panels$mixture), read_peel)) |>
  inner_join(panels, by = c("mixture", "locus")) |>
  group_by(mixture, locus) |>
  summarise(before = sum(n_reads_before), after = sum(n_reads_after),
            n_peaks = n(), removed = sum(n_reads_after == 0), .groups = "drop")

cell_levels <- peaks |>
  distinct(mixture, locus, split, track) |>
  arrange(match(paste(mixture, locus), paste(panels$mixture, panels$locus)), track) |>
  mutate(cell = if_else(
    split == "hap",
    sprintf("%s  %s,  flank SNP haplotype %s", mixture, locus, track),
    sprintf("%s  %s,  structure %s", mixture, locus, track)
  ))

peaks <- peaks |>
  left_join(cell_levels, by = c("mixture", "locus", "split", "track")) |>
  mutate(cell = factor(cell, levels = cell_levels$cell),
         row = as.integer((as.integer(cell) + 1) %/% 2))

# ------------------------------------------------------------ bar geometry --

# every peak gets its own bar. where a track holds more than one structure at
# the same CE the bars sit side by side, so nothing is summed on the way in.
peaks <- peaks |>
  group_by(cell, CE) |>
  arrange(desc(n_reads_before), .by_group = TRUE) |>
  mutate(k = row_number(), n_here = n(),
         slot = 0.86 / n_here,
         x = CE - 0.43 + (k - 0.5) * slot) |>
  ungroup()

bars <- bind_rows(
  peaks |> mutate(layer = "raw, before peel", value = n_reads_before, halfwidth = slot * 0.46),
  peaks |> mutate(layer = "after peel",       value = n_reads_after,  halfwidth = slot * 0.22)
) |>
  mutate(layer = factor(layer, levels = c("raw, before peel", "after peel")))

pal_layer <- c(`raw, before peel` = unname(pal_peel["stutter"]),
               `after peel`       = unname(pal_peel["kept"]))

# --------------------------------------------------------------- callouts ---

# the peaks the figure is actually about. text is fixed, the numbers are read
# back off the joined table so nothing is transcribed by hand.
callout_spec <- tribble(
  ~mixture, ~locus,    ~track,                     ~CE, ~text,
  "C3_P1",  "D13S317", "A",                        9,   "minor allele 9",
  "C3_P1",  "D13S317", "A",                        10,  "stutter",
  "C3_P1",  "D13S317", "A",                        11,  "allele 11",
  "C3_P1",  "D13S317", "A",                        12,  "stutter",
  "C3_P1",  "D13S317", "T",                        11,  "allele 11",
  "C3_P1",  "D13S317", "T",                        12,  "stutter",
  "C1_P3",  "D5S818",  "A",                        11,  "major stutter",
  "C1_P3",  "D5S818",  "A",                        12,  "major allele 12",
  "C1_P3",  "D5S818",  "G",                        11,  "minor allele 11",
  "C1_P3",  "D5S818",  "G",                        12,  "major allele 12",
  "C1_T3",  "D3S1358", "[TCTA]1_[TCTG]2_[TCTA]n",  15,  "minor allele 15",
  "C1_T3",  "D3S1358", "[TCTA]1_[TCTG]2_[TCTA]n",  16,  "minor allele 16",
  "C1_T3",  "D3S1358", "[TCTA]1_[TCTG]3_[TCTA]n",  15,  "major stutter",
  "C1_T3",  "D3S1358", "[TCTA]1_[TCTG]3_[TCTA]n",  16,  "major allele 16",
  "C1_T3",  "D3S1358", "[TCTA]1_[TCTG]3_[TCTA]n",  18,  "major allele 18"
)

fmt <- function(x) formatC(round(x), format = "d", big.mark = ",")

callouts <- peaks |>
  filter(k == 1) |>
  inner_join(callout_spec, by = c("mixture", "locus", "track", "CE")) |>
  mutate(label = paste0(text, "\n", fmt(n_reads_before), " to ", fmt(n_reads_after)),
         bar_top = pmax(n_reads_before, n_reads_after))

# ---------------------------------------------------------------- scales ----

# y is shared down a row so the two haplotypes can be compared by height, and
# x is shared so the CE ladders line up. free scales in facet_wrap are per
# panel, so the range is forced with a blank layer.
row_range <- peaks |>
  group_by(row) |>
  summarise(ymax = max(n_reads_before, n_reads_after) * 1.62,
            xmin = min(CE) - 0.7, xmax = max(CE) + 0.7, .groups = "drop")

# labels go in three lanes above the bars with a leader down to the peak.
# left to right, take the lowest lane that clears the bar and is not used by
# either of the two labels to its left, so neighbours never collide.
lanes <- function(bar_top, CE, ymax) {
  L <- ymax * c(0.75, 0.87, 0.99)
  clear <- ymax * 0.16
  ord <- order(CE)
  chosen <- integer(length(CE))
  for (j in seq_along(ord)) {
    i <- ord[j]
    near <- if (j > 1) chosen[ord[max(1, j - 2):(j - 1)]] else integer(0)
    ok <- setdiff(which(L - clear > bar_top[i]), near)
    chosen[i] <- if (length(ok)) min(ok) else 3L
  }
  L[chosen]
}

callouts <- callouts |>
  left_join(select(row_range, row, ymax), by = "row") |>
  group_by(cell) |>
  mutate(y = lanes(bar_top, CE, ymax[1])) |>
  ungroup()

frame <- peaks |>
  distinct(cell, row) |>
  left_join(row_range, by = "row") |>
  pivot_longer(c(xmin, xmax), values_to = "x") |>
  select(cell, x, ymax)

# ------------------------------------------------------------------ plot ----

# the three same-length pairs the figure exists to show, pulled back out of the
# joined table so the caption carries no typed numbers
at <- function(mx, lc, trk, ce, field) {
  v <- peaks[peaks$mixture == mx & peaks$locus == lc & peaks$track == trk &
               abs(peaks$CE - ce) < 1e-6 & peaks$k == 1, field, drop = TRUE]
  fmt(v)
}

same_ce <- paste0(
  "At D13S317 CE 11 the raw ladder holds ", at("C3_P1", "D13S317", "A", 11, "n_reads_before"),
  " reads on haplotype A and ", at("C3_P1", "D13S317", "T", 11, "n_reads_before"),
  " on haplotype T, and length alone sees one peak of ",
  fmt(sum(peaks$n_reads_before[peaks$mixture == "C3_P1" & peaks$locus == "D13S317" & peaks$CE == 11])),
  ".\nAt D5S818 CE 11 the ", at("C1_P3", "D5S818", "A", 11, "n_reads_before"),
  " reads on haplotype A are the major's stutter and fall to ",
  at("C1_P3", "D5S818", "A", 11, "n_reads_after"), ", while the ",
  at("C1_P3", "D5S818", "G", 11, "n_reads_before"), " on haplotype G are the minor's own allele and\n",
  "survive at ", at("C1_P3", "D5S818", "G", 11, "n_reads_after"), ". At D3S1358 CE 15 the ",
  at("C1_T3", "D3S1358", "[TCTA]1_[TCTG]2_[TCTA]n", 15, "n_reads_before"),
  " reads on the [TCTG]2 structure survive at ",
  at("C1_T3", "D3S1358", "[TCTA]1_[TCTG]2_[TCTA]n", 15, "n_reads_after"), ", while the ",
  at("C1_T3", "D3S1358", "[TCTA]1_[TCTG]3_[TCTA]n", 15, "n_reads_before"),
  " on the [TCTG]3 structure,\none repeat below the major's allele 16, go to zero."
)

p <- ggplot(bars, aes(x = x)) +
  geom_blank(data = frame, aes(x = x, y = ymax)) +
  geom_blank(data = frame, aes(x = x, y = 0)) +
  geom_rect(aes(xmin = x - halfwidth, xmax = x + halfwidth,
                ymin = 0, ymax = value, fill = layer)) +
  geom_segment(data = filter(peaks, expected > 0),
               aes(x = x - slot * 0.46, xend = x + slot * 0.46,
                   y = expected, yend = expected,
                   colour = "expected height if the peak were only stutter"),
               linewidth = 0.45) +
  geom_segment(data = filter(callouts, bar_top < y - ymax * 0.155),
               aes(x = x, xend = x, y = bar_top + ymax * 0.012, yend = y - ymax * 0.145),
               colour = "#B3B3B3", linewidth = 0.25) +
  geom_text(data = callouts, aes(x = x, y = y, label = label),
            vjust = 1, size = 2.85, lineheight = 0.95, colour = "#1A1A1A") +
  facet_wrap(~ cell, ncol = 2, scales = "free") +
  scale_fill_manual(name = NULL, values = pal_layer) +
  scale_colour_manual(name = NULL, values = c("expected height if the peak were only stutter" = "#1A1A1A")) +
  scale_x_continuous(breaks = seq(6, 22, 1), expand = expansion(mult = 0.01)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)),
                     labels = function(v) formatC(v, format = "d", big.mark = ",")) +
  guides(fill = guide_legend(order = 1, override.aes = list(colour = NA)),
         colour = guide_legend(order = 2, override.aes = list(linewidth = 1))) +
  labs(
    x = "repeat length (CE units)",
    y = "reads at the peak",
    title = "Stutter folds back only into a peak that shares its haplotype and its repeat-block structure",
    subtitle = paste0(
      "Every bar is one distinct molecule, that is one (flank SNP haplotype, repeat-block structure, CE) peak. ",
      "Grey is the raw count in molecules.tsv,\nblue is the count in peeled.tsv after the peel. ",
      "Bars side by side at one CE are separate structures at the same length."
    ),
    caption = paste0(
      "All three mixtures are 3:1. C3_P1 is C:P, truth major 11/11 and minor 9/11 at D13S317. C1_P3 is P:C, truth major 12/12 and minor 11/11 at D5S818.\n",
      "C1_T3 is T:C, truth major 16/18 and minor 15/16 at D3S1358. In all six of these calls the molecule method is correct and length alone is unresolved.\n",
      same_ce, "\n",
      "The reference line is the measured per-locus stutter rate in config/stutter_ratios.tsv applied to the raw counts one repeat either side within the same\n",
      "haplotype and lineage. It is recomputed here for scale; it is not the tool's own arithmetic, which the outputs do not record.\n",
      "Reads are conserved to the rounding of the peeled counts: ",
      paste(sprintf("%s %s, %s in and %s out", locus_totals$mixture, locus_totals$locus,
                    fmt(locus_totals$before), fmt(locus_totals$after)), collapse = "; "), ".\n",
      "The two D3S1358 panels hold ", fmt(d3_left_out$drawn), " of ", fmt(d3_left_out$total),
      " reads at that locus; the other ", d3_left_out$n_peaks, " peaks, in 8 further structures, are not drawn."
    )
  ) +
  theme(legend.box = "vertical", legend.spacing.y = unit(1, "pt"))

paths <- save_figure(p, "fig_peel", width = 9.6, height = 9.2)

# ------------------------------------------------- reads are conserved ------

# same check across every scored mixture, autosomal loci only
conservation <- bind_rows(lapply(scored_mixtures$mixture, function(m) {
  read_peel(m) |>
    summarise(mixture = m, before = sum(n_reads_before), after = sum(n_reads_after),
              emptied = sum(n_reads_before > 0 & n_reads_after == 0),
              created = sum(n_reads_before == 0 & n_reads_after > 0))
})) |>
  left_join(scored_mixtures, by = "mixture") |>
  mutate(delta = after - before,
         ppm = 1e6 * delta / before,
         label = sprintf("%s (%s)", mixture, pair),
         label = factor(label, levels = rev(label)))

cons <- ggplot(conservation, aes(x = ppm, y = label)) +
  geom_vline(xintercept = 0, colour = "#4D4D4D", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = ppm, yend = label),
               colour = pal_peel[["kept"]], linewidth = 0.5) +
  geom_point(colour = pal_peel[["kept"]], size = 1.6) +
  geom_text(aes(x = 3, label = paste0(fmt(before), " reads in, ", fmt(after), " out")),
            hjust = 0, size = 2.85, colour = "#4D4D4D") +
  facet_grid(rows = vars(ratio), scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(-60, 76), breaks = seq(-60, 0, 20),
                     expand = expansion(mult = c(0.02, 0))) +
  labs(
    x = "change in total reads after the peel (parts per million of the mixture's autosomal reads)",
    y = NULL,
    title = "The peel moves reads between peaks, it does not lose them",
    subtitle = paste0("21 autosomal loci per mixture, 16 scored mixtures, 1:1 excluded. ",
                      "Peeled counts are written to 3 to 6 decimal places, which is\nthe whole of the difference: ",
                      "the largest is ", fmt(max(abs(conservation$delta))), " reads out of ",
                      fmt(conservation$before[which.max(abs(conservation$delta))]), ". ",
                      "No mixture gains a peak; between ", min(conservation$emptied), " and ",
                      max(conservation$emptied), " peaks per\nmixture go to zero and their reads move into a parent (",
                      sum(conservation$created), " peaks created across the 16)."),
    caption = "Totals are the sum of n_reads over molecules.tsv and peeled.tsv for each mixture, restricted to the 21 autosomal loci in calls.tsv."
  ) +
  theme(panel.grid.major.y = element_blank())

paths_cons <- save_figure(cons, "fig_peel_conservation", width = 7.6, height = 5.0)

# ------------------------------------------------------- numbers to stdout --

cat("\n-- panel peaks --\n")
peaks |>
  select(mixture, locus, track, CE, motif, n_reads_before, n_reads_after, expected) |>
  arrange(mixture, locus, track, CE) |>
  as.data.frame() |>
  print(digits = 5)

cat("\n-- locus totals --\n"); print(as.data.frame(locus_totals), digits = 10)
cat("\n-- conservation --\n"); print(as.data.frame(conservation), digits = 8)
cat("\n-- D3S1358 not drawn --\n"); print(as.data.frame(d3_left_out))
cat("\n"); print(paths); print(paths_cons)
