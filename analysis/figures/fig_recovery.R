# headline figure: molecule method against length and depth alone.
# every number sits in one (ratio x pairing x contributor) cell. nothing is
# pooled, and 1:1 never enters because load_calls drops it.

library(ggplot2)
library(dplyr)
library(tidyr)

# find the repo before theme.R is loaded, so the script runs from anywhere
find_root <- function(dir = normalizePath(getwd())) {
  while (!file.exists(file.path(dir, "analysis", "figures", "theme.R"))) {
    parent <- dirname(dir)
    if (identical(parent, dir)) stop("cannot find analysis/figures/theme.R")
    dir <- parent
  }
  dir
}

root <- find_root()
source(file.path(root, "analysis", "figures", "theme.R"))

# ------------------------------------------------------------------ data ----

calls <- load_calls()

# chrY is the mixture proportion anchor, every truth there is homozygous, so it
# is not a deconvolution result. autosomes only from here.
auto <- filter(calls, chromosome != "chrY")

stopifnot(nrow(auto) == 672)

# calls.tsv already uses "method" for resolved/unresolved, so the comparison
# axis is called approach to avoid the clash.
scored <- auto |>
  select(ratio, pair, contributor, locus,
         molecule = status, `length-only` = length_only_status) |>
  pivot_longer(c(molecule, `length-only`),
               names_to = "approach", values_to = "call") |>
  mutate(approach = factor(approach, levels = names(pal_method)))

bars <- scored |>
  count(ratio, pair, contributor, approach, call, name = "loci") |>
  tidyr::complete(ratio, pair, contributor, approach, call,
                  fill = list(loci = 0)) |>
  # only cells that were actually scored keep rows
  semi_join(distinct(scored, ratio, pair, contributor),
            by = c("ratio", "pair", "contributor")) |>
  # the minor is the contributor the method is meant to rescue, so it reads first
  mutate(contributor = factor(contributor, levels = c("minor", "major")))

# every bar must be the full 21 autosomal loci
stopifnot(all(summarise(bars, t = sum(loci),
                        .by = c(ratio, pair, contributor, approach))$t == 21))

# wrong and unresolved get a count inside the segment, but only where the
# segment can hold 8pt text. grey must never be read by fill alone.
labels <- bars |>
  arrange(ratio, pair, contributor, approach, call) |>
  mutate(top = cumsum(loci), y = top - loci / 2,
         .by = c(ratio, pair, contributor, approach)) |>
  filter(loci >= 3, call != "correct")

# the correct count is the number being compared, so it goes above every bar,
# in the correct colour, including where it is 0 and would not fit inside.
correct_labels <- filter(bars, call == "correct")

# 19:1 T:C and T:P are absent by construction: the tool declared C1_T19 and
# P1_T19 single-source and called no loci in them.
missing_cells <- tidyr::expand_grid(
  ratio = ratio_factor("19:1"),
  pair = factor(c("T:C", "T:P"), levels = mixmastr_pairs),
  contributor = factor(c("minor", "major"), levels = c("minor", "major"))
) |>
  mutate(label = "no ratio called\n(single source)")

# ------------------------------------------------------------------ plot ----

p <- ggplot(bars, aes(x = approach, y = loci, fill = call)) +
  geom_col(width = 0.68, position = position_stack(reverse = TRUE),
           colour = "white", linewidth = 0.2) +
  geom_text(data = labels,
            aes(y = y, label = loci,
                colour = call == "unresolved"),
            size = 2.9, show.legend = FALSE) +
  geom_text(data = correct_labels, inherit.aes = FALSE,
            aes(x = approach, y = 22.1, label = loci),
            size = 3.1, colour = pal_status[["correct"]], fontface = "bold") +
  geom_text(data = missing_cells, inherit.aes = FALSE,
            aes(x = 1.5, y = 10.5, label = label),
            size = 2.6, colour = "#4D4D4D", lineheight = 1.05) +
  facet_grid(rows = vars(contributor, ratio), cols = vars(pair)) +
  scale_fill_status(name = "call against truth") +
  # dark digits on the pale grey, white on the two saturated fills
  scale_colour_manual(values = c(`TRUE` = "#1A1A1A", `FALSE` = "white"),
                      guide = "none") +
  scale_y_continuous(breaks = c(0, 7, 14, 21), limits = c(0, 23.4),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  labs(
    x = NULL,
    y = "autosomal loci (count, out of 21)",
    title = "Molecule method against length and depth alone, per mixture cell",
    subtitle = paste(
      "Each bar is one scored mixture: 21 autosomal loci, one call per contributor.",
      "Rows are contributor and mixture ratio, columns are the directed",
      "major:minor pairing.\nC = ControlDNA007, P = Promega2800M, T = NISTC.",
      "The green number above each bar is its correct count.",
      "Nothing is pooled across ratio, pairing or contributor."
    ),
    # one line per paste element, kept short enough not to run off the page
    caption = paste(
      c("Source: analysis/results/calls.tsv, status against length_only_status, chromosome != chrY, ratio != 1:1 (major and minor are not identifiable at 1:1).",
        "Wrong and unresolved counts are printed where the segment is at least 3 loci tall; each bar totals 21. One run per mixture, so these are counts, not",
        "means, and carry no between-replicate error. 19:1 T:C and T:P are absent because the tool declared C1_T19 and P1_T19 single source and called no loci.",
        "At 3:1 the minor gains in every one of the six pairings, 75 of 126 loci correct against 52, and the gain comes out of the unresolved fraction (41 against 67).",
        "The major loses a little at every ratio, 119 against 121, 116 against 119, 38 against 45. 27 of those 31 losses sit in the five mixtures whose mixture",
        "proportion fell back to a depth ratio instead of the chrY anchor (C9_P1, C19_P1, C19_T1, C1_P19, P19_T1, all phi_called below 0.65)."),
      collapse = "\n"
    )
  ) +
  theme(
    panel.grid.major.x = element_blank(),
    # two labels per panel across six columns, 8pt is the print floor
    axis.text.x = element_text(size = rel(0.8))
  )

paths <- save_figure(p, "fig_recovery", width = 9.4, height = 10.6)
print(paths)
