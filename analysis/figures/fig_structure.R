# deconvolution by block structure (isoalleles).
# every locus where the two contributors were assigned the same repeat length but
# different block vectors, so the length axis alone cannot tell them apart.

library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(grid)
library(gtable)

# find the shared theme by walking up, so the script runs from anywhere
find_up <- function(rel, dir = normalizePath(getwd())) {
  repeat {
    if (file.exists(file.path(dir, rel))) return(file.path(dir, rel))
    up <- dirname(dir)
    if (identical(up, dir)) stop("cannot find ", rel, " above ", getwd())
    dir <- up
  }
}
source(find_up(file.path("analysis", "figures", "theme.R")))

root <- mixmastr_root()

# ------------------------------------------------------------------ data ----

calls <- load_calls()
auto <- calls |> filter(chromosome != "chrY")
mixes <- sort(unique(auto$mixture))
auto_loci <- sort(unique(auto$locus))

read_run <- function(mixture, file) {
  read_tsv(file.path(root, "output", "runs", mixture, file),
           show_col_types = FALSE, progress = FALSE,
           col_types = cols(CE = col_character())) |>
    mutate(mixture = mixture)
}

# per-allele identity comes from assignments.tsv, read depth from peeled.tsv
asg <- map_dfr(mixes, read_run, file = "assignments.tsv") |>
  filter(locus %in% auto_loci)
pel <- map_dfr(mixes, read_run, file = "peeled.tsv") |>
  filter(locus %in% auto_loci)

# a structure is one block vector at one length. flank haplotypes are summed
# here because this figure is about the structure axis only.
peaks <- pel |> summarise(reads = sum(n_reads), .by = c(mixture, locus, CE, motif))
ce_depth <- pel |> summarise(ce_reads = sum(n_reads), .by = c(mixture, locus, CE))

side <- function(who) {
  asg |> filter(contributor == who) |>
    distinct(mixture, locus, CE, motif) |>
    rename_with(\(x) paste0(substr(who, 1, 2), "_", x), "motif")
}

# same length, different block vector, one contributor each
cases <- inner_join(side("major"), side("minor"),
                    by = c("mixture", "locus", "CE"),
                    relationship = "many-to-many") |>
  filter(ma_motif != mi_motif) |>
  distinct(mixture, locus, CE, ma_motif, mi_motif)

stopifnot(nrow(cases) == 19)

meta <- auto |> distinct(mixture, ratio, pair)
status <- auto |> select(mixture, locus, contributor, status, length_only_status)

# one row per bar: a structure, who it was assigned to, its depth, its outcome
bars <- cases |>
  pivot_longer(c(ma_motif, mi_motif), names_to = "who", values_to = "motif") |>
  mutate(contributor = ifelse(who == "ma_motif", "major", "minor")) |>
  select(-who) |>
  left_join(peaks, by = c("mixture", "locus", "CE", "motif")) |>
  left_join(meta, by = "mixture") |>
  left_join(status, by = c("mixture", "locus", "contributor")) |>
  mutate(contributor = factor(contributor, levels = mixmastr_contributors))

stopifnot(!any(is.na(bars$reads)), !any(is.na(bars$status)))

# structure letters are alphabetical on the block vector, so the same isoallele
# keeps the same letter in every mixture and the major/minor swap is visible
bars <- bars |>
  group_by(locus, CE) |>
  mutate(struct = LETTERS[match(motif, sort(unique(motif)))]) |>
  ungroup()

key <- bars |>
  distinct(locus, CE, struct, motif) |>
  arrange(locus, CE, struct) |>
  summarise(key = paste0(struct, "  ", motif, collapse = "\n"), .by = c(locus, CE))

# ratio goes in the strip rather than a facet column of its own: it keeps every
# facet one ratio wide without spending 2 cm of page on a second strip
bars <- bars |> left_join(key, by = c("locus", "CE")) |>
  mutate(pairlab = paste0(locus, ", CE ", CE),
         facetlab = paste0(locus, ", CE ", CE, ", ratio ", ratio, "\n", key))

# order the facets by how many mixtures each isoallele pair turns up in
pair_order <- bars |>
  summarise(n = n_distinct(mixture), .by = pairlab) |>
  arrange(desc(n), pairlab)
facet_order <- bars |>
  distinct(pairlab, ratio, facetlab) |>
  arrange(match(pairlab, pair_order$pairlab), ratio)
bars$facetlab <- factor(bars$facetlab, levels = facet_order$facetlab)
bars$mixture <- factor(bars$mixture, levels = rev(sort(unique(bars$mixture))))

# ------------------------------------------------- panel a, flagship ladder --

flag_mix <- "C3_P1"
flag_locus <- "VWA"
flag_ce <- "16"

lad_ce <- ce_depth |> filter(mixture == flag_mix, locus == flag_locus) |>
  mutate(view = "length only: one peak per repeat length")

# keep each structure that carries at least 20 reads at its length, lump the
# rest so the stack still totals the length peak
lad_st <- peaks |> filter(mixture == flag_mix, locus == flag_locus) |>
  mutate(named = reads >= 20) |>
  left_join(bars |> filter(mixture == flag_mix, locus == flag_locus) |>
              select(CE, motif, struct), by = c("CE", "motif")) |>
  mutate(seg = ifelse(named, motif, "other structures"),
         seg_reads = reads) |>
  summarise(seg_reads = sum(seg_reads), struct = first(struct[!is.na(struct)]),
            .by = c(CE, seg, named)) |>
  mutate(view = "molecule method: peaks split by block structure")

lad_ce$CE <- as.numeric(lad_ce$CE)
lad_st$CE <- as.numeric(lad_st$CE)

# stack by hand rather than trusting geom_col's group order, so the labels sit
# on the segment they name
lad_st <- lad_st |> arrange(CE, named, desc(seg_reads)) |>
  group_by(CE) |>
  mutate(ymax = cumsum(seg_reads), ymin = ymax - seg_reads,
         mid = ymin + seg_reads / 2) |>
  ungroup()

lad_lab <- lad_st |>
  filter(!is.na(struct)) |>
  mutate(lab = paste0(struct, "  ", format(round(seg_reads), big.mark = ",", trim = TRUE)))

flag_ce_n <- as.numeric(flag_ce)
flag_total <- sum(lad_ce$ce_reads[lad_ce$CE == flag_ce_n])
flag_split <- sort(lad_lab$seg_reads[lad_lab$CE == flag_ce_n], decreasing = TRUE)
flag_hap <- pel |> filter(mixture == flag_mix, locus == flag_locus,
                          CE == flag_ce) |>
  summarise(reads = sum(n_reads), .by = snp_haplotype) |>
  arrange(desc(reads))

# nothing about the flagship is typed in by hand
flag_meta <- auto |> filter(mixture == flag_mix, locus == flag_locus) |>
  select(ratio, pair, contributor, truth) |> distinct()
flag_truth <- \(who) flag_meta$truth[flag_meta$contributor == who]

p_a <- ggplot(mapping = aes(x = CE)) +
  geom_col(data = lad_ce, aes(y = ce_reads, fill = "length-only"),
           width = 0.72) +
  geom_rect(data = lad_st,
            aes(xmin = CE - 0.36, xmax = CE + 0.36, ymin = ymin, ymax = ymax,
                fill = "molecule"),
            inherit.aes = FALSE, colour = "white", linewidth = 0.35) +
  geom_segment(data = lad_lab, aes(x = CE + 0.36, xend = CE + 0.8,
                                   y = mid, yend = mid),
               colour = "#4D4D4D", linewidth = 0.25) +
  geom_text(data = lad_lab, aes(x = CE + 0.95, y = mid, label = lab),
            hjust = 0, colour = "#1A1A1A", size = 2.4, family = "mono") +
  facet_wrap(~ view, nrow = 1) +
  scale_fill_method(guide = "none") +
  scale_x_continuous(breaks = seq(11, 21, 1)) +
  scale_y_continuous(labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = "repeat length (CE units)",
    y = "reads after stutter peel",
    title = "a  one length peak, two block structures",
    subtitle = paste0(
      flag_mix, " (", flag_meta$ratio[1], ", ", flag_meta$pair[1], "), ", flag_locus,
      ". Truth is ", flag_truth("major"), " for the major and ", flag_truth("minor"),
      " for the minor, so CE ", flag_ce, " is shared.\nThat peak holds ",
      format(round(flag_total), big.mark = ","), " reads and splits ",
      round(flag_split[1] / flag_split[2], 1), ":1 between two block vectors. ",
      sprintf("%.1f", 100 * flag_hap$reads[1] / sum(flag_hap$reads)),
      "% of them carry one flank haplotype (", flag_hap$snp_haplotype[1],
      "),\nso structure alone separates them.")
  ) +
  theme(strip.text = element_text(hjust = 0))

# ------------------------------------------------ panel b, all 19 instances --

n_case <- nrow(cases)
n_mix <- n_distinct(bars$mixture)
mol_ok <- bars |> filter(contributor == "minor", status == "correct") |> nrow()
len_ok <- bars |> filter(contributor == "minor", length_only_status == "correct") |> nrow()
n_by_ratio <- bars |> filter(contributor == "minor") |> count(ratio, .drop = FALSE)
n_19 <- n_by_ratio$n[n_by_ratio$ratio == "19:1"]

p_b <- ggplot(bars, aes(x = reads, y = mixture, fill = status,
                        group = struct)) +
  geom_col(position = position_dodge2(reverse = TRUE, padding = 0.12),
           width = 0.74) +
  geom_text(aes(x = reads + 0.015 * max(reads),
                label = paste0(struct, "  ", contributor, "  ",
                               format(round(reads), big.mark = ",", trim = TRUE))),
            position = position_dodge2(width = 0.74, reverse = TRUE,
                                       padding = 0.12),
            hjust = 0, size = 2.3, colour = "#1A1A1A") +
  facet_grid(rows = vars(facetlab), scales = "free_y", space = "free_y") +
  scale_fill_status(name = "genotype call at this locus, molecule method",
                    breaks = c("correct", "unresolved")) +
  scale_x_continuous(labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.30))) +
  labs(
    x = "reads after stutter peel, summed over flank haplotypes",
    y = "mixture",
    title = paste0("b  every instance on disk: ", n_case,
                   " loci in ", n_mix, " mixtures"),
    subtitle = paste0(
      "Length alone leaves the minor unresolved at all ", n_case, " of these loci (",
      len_ok, " correct). Structure resolves the minor correctly at ", mol_ok,
      ",\nevery one of them at 3:1. The major is called correctly at all ", n_case,
      " under both methods. No call here is wrong, so\nthat level is left out of the key. The four 19:1 mixtures contribute ",
      n_19, " instances: at 5% the minor's structures are not called."),
    caption = paste0(
      "Depths are post-peel read counts from output/runs/<mixture>/peeled.tsv, ",
      "keyed to the per-allele identities in assignments.tsv, and the depth\n",
      "axis is shared across facets so locus depth is comparable. Structure ",
      "letters are alphabetical on the block vector and fixed within a locus, ",
      "so a letter\nthat moves between the major and the minor row is the same ",
      "isoallele changing hands with the sample pairing. Statuses are from ",
      "analysis/results/\ncalls.tsv. 1:1 mixtures are excluded throughout and ",
      "nothing is averaged over ratio, pairing or contributor. In panel a, ",
      "structures carrying fewer than\n20 reads at a length are lumped into one ",
      "unlabelled segment so the stack still totals the length peak. Structure ",
      "also does work where the two\ncontributors differ in length; these ", n_case,
      " loci isolate the case where it is the only axis that can separate them.")
  ) +
  theme(
    strip.text.y.right = element_text(angle = 0, hjust = 0, vjust = 0.5,
                                      family = "mono", size = rel(0.66),
                                      margin = margin(4, 4, 4, 4)),
    panel.grid.major.y = element_blank(),
    panel.spacing.y = unit(5, "pt"),
    plot.margin = margin(6, 14, 6, 6),
    legend.position = "bottom"
  )

# ------------------------------------------------------------- compose ------

# the two panels have different strip columns, so rbind on the gtables will not
# line up. stack them as whole grobs instead and split the height by hand.
stack <- function(top, bottom, top_share) {
  g <- gtable(widths = unit(1, "npc"),
              heights = unit(c(top_share, 1 - top_share), "null"))
  g <- gtable_add_grob(g, ggplotGrob(top), t = 1, l = 1, name = "a")
  g <- gtable_add_grob(g, ggplotGrob(bottom), t = 2, l = 1, name = "b")
  g
}

fig <- stack(p_a, p_b, top_share = 0.24)

paths <- save_figure(fig, "fig_structure", width = 7.6, height = 9.8)

# ------------------------------------------------------------ diagnostics ---

cat("cases:", n_case, "in", n_mix, "mixtures\n")
print(bars |> count(ratio, contributor, status))
print(bars |> count(ratio, contributor, length_only_status))
print(bars |> filter(contributor == "minor") |>
        select(ratio, pair, mixture, locus, CE, struct, motif, reads, status,
               length_only_status) |> arrange(ratio, mixture, locus) |> as.data.frame())
print(lad_lab |> select(CE, struct, seg_reads) |> as.data.frame())
print(flag_hap)
print(paths)
