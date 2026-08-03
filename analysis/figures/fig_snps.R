# deconvolution by flank snp.
# three panels: the read evidence at named loci, how many flank haplotypes each
# locus resolves into in every scored cell, and the same-CE instances where the
# two contributors sit on disjoint haplotypes.

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)

source(file.path("analysis", "figures", "theme.R"))

runs <- file.path(mixmastr_root(), "output", "runs")

# ------------------------------------------------------------------ data ----

calls <- load_calls() |> filter(chromosome != "chrY")
mixtures <- sort(unique(calls$mixture))
loci_auto <- sort(unique(calls$locus))
cells <- calls |> distinct(mixture, ratio, pair)

read_run <- function(file) {
  bind_rows(lapply(mixtures, function(m) {
    read_tsv(file.path(runs, m, file), show_col_types = FALSE, progress = FALSE) |>
      mutate(mixture = m)
  })) |>
    filter(locus %in% loci_auto) |>
    left_join(cells, by = "mixture")
}

peeled <- read_run("peeled.tsv")
assign <- read_run("assignments.tsv")

# mixture names go on the axis, the pairing under them, so every cell is named
cell_label <- function(mixture, pair) paste0(mixture, "\n", pair)
calls  <- calls  |> mutate(cell = cell_label(mixture, pair))
peeled <- peeled |> mutate(cell = cell_label(mixture, pair))
assign <- assign |> mutate(cell = cell_label(mixture, pair))

# --------------------------------------------------- panel A, read ladders ----

# four named cells. three are the loci that carry a flank snp axis in C3_P1,
# the fourth is the only recovery in the whole set that the snp axis made alone.
picks <- tribble(
  ~mixture,  ~locus,
  "C3_P1",   "D13S317",
  "C3_P1",   "D16S539",
  "C3_P1",   "D7S820",
  "C1_P3",   "D5S818"
)

min_reads <- 20  # below this a peak is peel residue and only adds clutter

ladder <- peeled |>
  semi_join(picks, by = c("mixture", "locus")) |>
  filter(snp_haplotype != ".", n_reads >= min_reads)

# who the tool gave each peak to. a homozygote appears twice, and one peak can
# be shared, so collapse to one string per peak.
owner <- assign |>
  semi_join(picks, by = c("mixture", "locus")) |>
  filter(snp_haplotype != ".") |>
  distinct(mixture, locus, CE, snp_haplotype, contributor) |>
  group_by(mixture, locus, CE, snp_haplotype) |>
  summarise(owner = if (n_distinct(contributor) == 2) "both"
                    else as.character(unique(contributor)), .groups = "drop")

ladder <- ladder |>
  left_join(owner, by = c("mixture", "locus", "CE", "snp_haplotype")) |>
  mutate(
    peak = factor(ifelse(is.na(owner), "stutter", "kept"), levels = names(pal_peel)),
    owner_label = ifelse(is.na(owner), "", owner)
  ) |>
  # peaks one repeat apart on the same haplotype would have touching labels,
  # so lean each label away from its neighbour
  group_by(mixture, locus, snp_haplotype) |>
  mutate(
    left  = (CE - 1) %in% CE,
    right = (CE + 1) %in% CE,
    lab_x = CE + ifelse(right & !left, -0.2, ifelse(left & !right, 0.2, 0))
  ) |>
  ungroup()

# facet strip carries mixture, ratio, pairing and locus
ladder_head <- calls |>
  semi_join(picks, by = c("mixture", "locus")) |>
  distinct(mixture, locus, ratio, pair) |>
  mutate(head = paste0(mixture, "  ", ratio, "  ", pair, "   ", locus)) |>
  arrange(match(paste(mixture, locus), paste(picks$mixture, picks$locus)))

ladder <- ladder |>
  left_join(ladder_head |> select(mixture, locus, head), by = c("mixture", "locus")) |>
  mutate(head = factor(head, levels = ladder_head$head))

p_a <- ggplot(ladder, aes(CE, snp_haplotype)) +
  geom_point(aes(size = n_reads, fill = peak), shape = 21, colour = "#1A1A1A",
             stroke = 0.3) +
  geom_text(aes(lab_x, label = format(round(n_reads), big.mark = " ")),
            nudge_y = 0.40, size = 2.8, colour = "#1A1A1A") +
  geom_text(aes(lab_x, label = owner_label), nudge_y = -0.40, size = 2.8,
            colour = "#4D4D4D") +
  facet_wrap(~ head, nrow = 1, scales = "free") +
  scale_size_area(max_size = 7, guide = "none") +
  scale_fill_peel(name = "peak after the peel",
                  labels = c(kept = "assigned to a contributor",
                             stutter = "left unassigned")) +
  scale_x_continuous(breaks = seq(0, 30, 1), expand = expansion(mult = 0.11)) +
  scale_y_discrete(expand = expansion(add = 0.85)) +
  labs(
    title = "A   reads at the same repeat length, split by flank SNP haplotype",
    subtitle = "peaks after the peel, four named cells. peaks under 20 reads are not drawn",
    x = "repeat length (CE, repeat units)",
    y = "flank SNP haplotype"
  )

# --------------------------------------------- panel B, haplotypes per locus ----

# n_haplotypes is a property of the (mixture, locus), identical for the two
# contributors, so there is nothing pooled in taking it once per cell.
hap_n <- calls |>
  distinct(mixture, ratio, pair, cell, locus, n_haplotypes)

locus_order <- hap_n |>
  group_by(locus) |>
  summarise(top = max(n_haplotypes), .groups = "drop") |>
  arrange(top, desc(locus))

hap_n <- hap_n |> mutate(locus = factor(locus, levels = locus_order$locus))

p_b <- ggplot(hap_n, aes(cell, locus)) +
  geom_tile(aes(fill = n_haplotypes), colour = "#F2F2F2", linewidth = 0.5) +
  geom_text(aes(label = n_haplotypes,
                colour = n_haplotypes == 0), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "#9A9A9A", `FALSE` = "#1A1A1A")) +
  facet_grid(~ ratio, scales = "free_x", space = "free_x") +
  scale_fill_gradient(name = "flank SNP haplotypes resolved (count)",
                      low = "#FFFFFF", high = "#CC79A7", limits = c(0, 6),
                      breaks = c(0, 2, 4, 6)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(barheight = unit(6, "pt"),
                                barwidth = unit(60, "pt"), ticks = FALSE)) +
  labs(
    title = "B   flank SNP haplotypes resolved per locus, in every scored cell",
    subtitle = paste("count of distinct flank haplotypes the reads separate into.",
                     "19:1 T:C and T:P are absent: the tool declared C1_T19 and",
                     "P1_T19 single-source and called no loci"),
    x = "mixture and pairing (major:minor), within ratio",
    y = "locus"
  )

# ------------------------------------------------ panel C, disjoint at one CE ----

# the case the method is built for: both contributors carry the same repeat
# length and only the flank haplotype tells them apart.
hap_sets <- assign |>
  filter(snp_haplotype != ".") |>
  group_by(mixture, ratio, pair, cell, locus, CE, contributor) |>
  summarise(haps = list(sort(unique(snp_haplotype))), .groups = "drop") |>
  pivot_wider(names_from = contributor, values_from = haps)

disjoint <- hap_sets |>
  filter(lengths(major) > 0, lengths(minor) > 0) |>
  # rowwise gives the list element itself, so major and minor are the vectors
  rowwise() |>
  filter(length(intersect(major, minor)) == 0) |>
  mutate(split = paste0(paste(major, collapse = ","), " / ",
                        paste(minor, collapse = ","))) |>
  ungroup() |>
  select(mixture, ratio, pair, cell, locus, CE, split)

disjoint <- disjoint |>
  left_join(
    calls |> filter(contributor == "minor") |> select(mixture, locus, minor_status = status),
    by = c("mixture", "locus")
  ) |>
  mutate(row = factor(paste0(locus, "  CE ", CE)))

row_order <- disjoint |>
  distinct(locus, CE, row) |>
  arrange(desc(locus), desc(CE))
disjoint <- disjoint |> mutate(row = factor(row, levels = row_order$row))

p_c <- ggplot(disjoint, aes(cell, row)) +
  geom_tile(aes(fill = minor_status), colour = "#F2F2F2", linewidth = 0.5,
            width = 0.8, height = 0.84) +
  geom_text(aes(label = split), size = 2.8, colour = "#1A1A1A") +
  facet_grid(~ ratio, scales = "free_x", space = "free_x") +
  scale_fill_status(name = "minor contributor call at that locus") +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(
    title = "C   same repeat length, disjoint flank haplotypes (major / minor)",
    subtitle = paste(
      "every instance in the 16 scored mixtures. none at 19:1, and none outside D16S539 and D7S820",
      "the fill is the minor call for the whole locus, not for that one length",
      sep = "\n"
    ),
    x = "mixture and pairing (major:minor), within ratio",
    y = "locus and repeat length"
  )

# ----------------------------------------------------------------- assemble ----

fig_caption <- paste(
  "A flank haplotype is the set of informative flanking SNPs carried on the same read as the repeat block, so it does not move when the polymerase stutters.",
  "Sources: analysis/results/calls.tsv, output/runs/<mixture>/peeled.tsv and assignments.tsv.",
  "1:1 mixtures are excluded throughout, since major and minor are not identifiable there.",
  "Nothing is averaged across ratios, pairings or contributors: every value sits in one cell of ratio by pairing by contributor.",
  "Read counts in panel A are post-peel and fractional in the tool's output, rounded here.",
  sep = "\n"
)

fig <- p_a / p_b / p_c +
  plot_layout(heights = c(4.0, 4.4, 2.1)) +
  plot_annotation(caption = fig_caption) &
  theme(legend.justification = "left")

paths <- save_figure(fig, "fig_snps", width = 9.4, height = 11.2)

# ------------------------------------------------------------------ numbers ----

cat("\nwritten:\n"); print(unname(paths))

cat("\nloci with any flank snp axis, cells out of 32 and haplotype range\n")
print(
  calls |>
    group_by(locus) |>
    summarise(cells_with_axis = sum(snp_informative > 0),
              hap_min = min(n_haplotypes), hap_max = max(n_haplotypes),
              .groups = "drop") |>
    filter(cells_with_axis > 0) |>
    arrange(desc(hap_max)) |>
    as.data.frame(),
  row.names = FALSE
)

cat("\npanel A peaks drawn, and the peaks under", min_reads, "reads left out\n")
print(
  peeled |>
    semi_join(picks, by = c("mixture", "locus")) |>
    filter(snp_haplotype != ".") |>
    group_by(mixture, locus) |>
    summarise(drawn = sum(n_reads >= min_reads),
              dropped = sum(n_reads < min_reads),
              dropped_reads = round(sum(n_reads[n_reads < min_reads])),
              total_reads = round(sum(n_reads)), .groups = "drop") |>
    as.data.frame(),
  row.names = FALSE
)

cat("\npanel C instances by ratio and by minor call\n")
print(count(disjoint, ratio, minor_status) |> as.data.frame(), row.names = FALSE)
print(count(disjoint, ratio, cell, locus) |> as.data.frame(), row.names = FALSE)

cat("\nrecoveries the snp axis was present for (molecule correct, length-only not)\n")
print(
  calls |>
    filter(status == "correct", length_only_status != "correct",
           axis %in% c("snp", "snp+structure")) |>
    count(ratio, contributor, axis) |>
    as.data.frame(),
  row.names = FALSE
)
