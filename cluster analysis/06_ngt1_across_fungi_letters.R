## =============================================================================
## 06_ngt1_across_fungi_letters.R
##
## Plots NGT1 across the five fungi under THREE normalisations, side by side,
## each with pairwise Wilcoxon (BH) and compact letter display.
##
## The three are not interchangeable, and the contrast between them is the point:
##
##   combined_tpm  Kallisto TPM straight from the combined fungus+rice index.
##                 Transcripts per million of EVERYTHING in that index, so it is
##                 diluted by however much rice is in the library. It therefore
##                 scales with fungal biomass. This is what the earlier analysis
##                 used, and why it separated the heavily colonising fungi from
##                 the rest.
##
##   fungal_tpm    TPM renormalised to fungal targets only. Removes the rice
##                 dilution but keeps the effective-length correction.
##
##   count_frac    NGT1 est_counts / total fungal est_counts. Biomass-independent,
##                 no length correction. This is the quantity used elsewhere in
##                 the project.
##
## Expect combined_tpm to order the fungi by colonisation, and the other two to
## be much flatter. If so, the earlier result was a biomass readout.
## =============================================================================

library(tidyverse)
library(multcompView)

PROJ     <- "/Volumes/Expansion/Esther"
KALLISTO <- file.path(PROJ, "results/kallisto_rapdb")
OUTDIR   <- file.path(PROJ, "results/ngt1_across_fungi")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

## Set FALSE to repeat the analysis without Clarideoglomus, whose NGT1 counts are
## ~0 and under suspicion as a draft-genome annotation error. Worth running both
## ways -- Cc drives one of the letter groups in the earlier analysis.
INCLUDE_CC <- TRUE

EXCLUDE <- c("A9", "D6", "G7", "A6_test", "H6_test")
species_map <- c(A = "Rhizophagus irregularis", B = "Funneliformis mosseae",
                 G = "Clarideoglomus claroideum", C = "Diversispora epigaea",
                 D = "Gigaspora margarita")
plot_order <- c("A", "B", "G", "C", "D")
labels_short <- c(A = "Ri", B = "Fm", G = "Cc", C = "De", D = "Gm")

fungal_palette <- c(
  "Rhizophagus irregularis"   = "#D73027",
  "Funneliformis mosseae"     = "#F46D43",
  "Clarideoglomus claroideum" = "#FDAE61",
  "Diversispora epigaea"      = "#FEE08B",
  "Gigaspora margarita"       = "#66BD63"
)

RICE_PATTERN <- "^Os[0-9]{2}t[0-9]{7}"
MIN_SUBSTRING_CORE <- 8

ngt1_targets <- list(
  A = "XM_025334199.2",
  B = "FMOSSE_LOCUS4973",
  C = "gnl|WGS:PQFF|Glove_541g37_mrna",
  D = c("KAF0342960.1", "KAF0493326.1", "KAF0493327.1", "KAF0493328.1"),
  G = c("E4F45_LOCUS8896", "E4F45_LOCUS12355")
)

resolve_targets <- function(cores, ids) {
  out <- character(0)
  for (core in cores) {
    hit <- ids[ids == core]
    if (!length(hit)) hit <- ids[ids == paste0("rna-", core)]
    if (!length(hit) && nchar(core) >= MIN_SUBSTRING_CORE)
      hit <- ids[str_detect(ids, fixed(core))]
    out <- c(out, hit)
  }
  unique(out)
}

open_svg <- function(path, w, h) {
  if (requireNamespace("svglite", quietly = TRUE)) { svglite::svglite(path, w, h); TRUE }
  else if (capabilities("cairo")) { grDevices::svg(path, width = w, height = h); TRUE }
  else { warning("No SVG device. Skipping ", basename(path)); FALSE }
}
save_gg <- function(p, name, w, h) {
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), p, width = w, height = h)
  if (open_svg(file.path(OUTDIR, paste0(name, ".svg")), w, h)) { print(p); grDevices::dev.off() }
}

## -----------------------------------------------------------------------------
## 1. Extract all three quantities per sample
## -----------------------------------------------------------------------------

samples <- basename(list.dirs(KALLISTO, recursive = FALSE))
samples <- samples[!samples %in% EXCLUDE &
                     str_sub(samples, 1, 1) %in% names(species_map)]

dat <- map_dfr(samples, function(s) {
  ab <- read_tsv(file.path(KALLISTO, s, "abundance.tsv"), show_col_types = FALSE)
  L  <- str_sub(s, 1, 1)
  ids <- resolve_targets(ngt1_targets[[L]], ab$target_id)
  is_fungal <- !str_detect(ab$target_id, RICE_PATTERN)
  sel <- ab$target_id %in% ids

  tibble(
    sample       = s,
    letter       = L,
    n_matched    = length(ids),
    combined_tpm = sum(ab$tpm[sel], na.rm = TRUE),
    ## renormalise TPM within the fungal compartment
    fungal_tpm   = sum(ab$tpm[sel], na.rm = TRUE) /
                   sum(ab$tpm[is_fungal], na.rm = TRUE) * 1e6,
    count_frac   = sum(ab$est_counts[sel], na.rm = TRUE) /
                   sum(ab$est_counts[is_fungal], na.rm = TRUE)
  )
}) %>%
  mutate(species = factor(species_map[letter], levels = names(fungal_palette)))

if (!INCLUDE_CC) dat <- dat %>% filter(letter != "G")

stopifnot(all(dat$n_matched > 0))
print(dat %>% group_by(species) %>%
        summarise(n = n(), across(c(combined_tpm, fungal_tpm, count_frac), median)))

write_csv(dat, file.path(OUTDIR, "ngt1_three_normalisations.csv"))

## -----------------------------------------------------------------------------
## 2. Resolution limit of the test at these group sizes
##
## With 4-5 samples per group the Wilcoxon rank-sum test has very few attainable
## p-values. Printing the floor makes clear when a "significant" result simply
## means the groups separated completely and nothing finer can be resolved.
## -----------------------------------------------------------------------------

ns <- dat %>% dplyr::count(letter)
floor_tbl <- expand_grid(a = ns$letter, b = ns$letter) %>%
  filter(a < b) %>%
  mutate(na = ns$n[match(a, ns$letter)],
         nb = ns$n[match(b, ns$letter)],
         min_p_two_sided = 2 / choose(na + nb, na))
print(floor_tbl)
write_csv(floor_tbl, file.path(OUTDIR, "wilcoxon_resolution_limit.csv"))

## -----------------------------------------------------------------------------
## 3. Pairwise Wilcoxon + compact letters, per normalisation
## -----------------------------------------------------------------------------

letters_for <- function(values, groups) {
  pw <- pairwise.wilcox.test(values, groups, p.adjust.method = "BH",
                             exact = FALSE)
  m  <- pw$p.value
  pv <- c()
  for (r in rownames(m)) for (cc in colnames(m)) {
    if (!is.na(m[r, cc])) pv[paste(r, cc, sep = "-")] <- m[r, cc]
  }
  if (!length(pv)) return(setNames(rep("a", nlevels(droplevels(groups))),
                                   levels(droplevels(groups))))
  multcompLetters(pv)$Letters
}

measures <- c(combined_tpm = "Combined-index TPM\n(diluted by rice; biomass-dependent)",
              fungal_tpm   = "Fungal-only TPM\n(rice dilution removed)",
              count_frac   = "NGT1 / total fungal counts\n(biomass-independent)")

long <- dat %>%
  select(sample, letter, species, all_of(names(measures))) %>%
  pivot_longer(all_of(names(measures)), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(measures[measure], levels = measures),
         letter  = factor(letter, levels = plot_order))

cld <- long %>%
  group_by(measure) %>%
  group_modify(~ {
    lt <- letters_for(.x$value, droplevels(factor(.x$species)))
    tibble(species = names(lt), cld = unname(lt))
  }) %>%
  ungroup() %>%
  left_join(long %>% group_by(measure, species) %>%
              summarise(ypos = max(value) * 1.6, .groups = "drop"),
            by = c("measure", "species")) %>%
  mutate(letter = factor(names(species_map)[match(species, species_map)],
                         levels = plot_order))

print(cld %>% select(measure, species, cld), n = Inf)
write_csv(cld %>% select(measure, species, cld),
          file.path(OUTDIR, "pairwise_letters_all_normalisations.csv"))

## Fold range per measure, for the panel subtitle
fold <- long %>%
  group_by(measure, letter) %>% summarise(m = median(value), .groups = "drop") %>%
  group_by(measure) %>%
  summarise(fold = max(m[m > 0]) / min(m[m > 0]), .groups = "drop") %>%
  mutate(lab = sprintf("%.1f-fold across species medians", fold))

## -----------------------------------------------------------------------------
## 4. Figure
## -----------------------------------------------------------------------------

p <- ggplot(long, aes(letter, value)) +
  stat_summary(aes(fill = species), fun = median, geom = "crossbar",
               width = 0.6, linewidth = 0.3, colour = "grey30", alpha = 0.5) +
  geom_point(size = 1.9, colour = "grey15",
             position = position_jitter(width = 0.09, height = 0)) +
  geom_text(data = cld, aes(y = ypos, label = cld), size = 3.4, colour = "grey15") +
  geom_text(data = fold, aes(x = 0.6, y = Inf, label = lab),
            hjust = 0, vjust = 1.8, size = 2.9, colour = "grey35",
            inherit.aes = FALSE) +
  scale_fill_manual(values = fungal_palette, name = NULL) +
  scale_x_discrete(labels = labels_short[plot_order]) +
  scale_y_log10() +
  facet_wrap(~ measure, scales = "free_y") +
  labs(x = NULL, y = "NGT1 abundance (log scale)",
       caption = paste("Points are biological replicates; bar is the median.",
                       "Letters from pairwise Wilcoxon with BH correction;",
                       "groups sharing a letter are not distinguishable.",
                       "\nWith n = 4-5 per group the test has very few attainable",
                       "p-values -- see wilcoxon_resolution_limit.csv.")) +
  theme_bw(11) +
  theme(legend.text = element_text(face = "italic", size = 8),
        legend.position = "bottom",
        strip.text = element_text(size = 8.5),
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(p, "ngt1_across_fungi_three_normalisations", 10, 5.5)

## Standalone panel of just the biomass-independent measure, for the write-up
p2 <- long %>% filter(str_detect(as.character(measure), "biomass-independent")) %>%
  ggplot(aes(letter, value)) +
  stat_summary(aes(fill = species), fun = median, geom = "crossbar",
               width = 0.6, linewidth = 0.3, colour = "grey30", alpha = 0.5) +
  geom_point(size = 2.2, colour = "grey15",
             position = position_jitter(width = 0.09, height = 0)) +
  geom_text(data = cld %>% filter(str_detect(as.character(measure), "biomass-independent")),
            aes(y = ypos, label = cld), size = 3.6, colour = "grey15") +
  scale_fill_manual(values = fungal_palette, name = NULL) +
  scale_x_discrete(labels = labels_short[plot_order]) +
  scale_y_log10() +
  labs(x = NULL, y = "NGT1 est_counts / total fungal est_counts (log scale)") +
  theme_bw(11) +
  theme(legend.text = element_text(face = "italic", size = 8),
        legend.position = "bottom")

save_gg(p2, "ngt1_fraction_across_fungi_letters", 6.5, 4.5)

message("\nDone. Compare the three panels: if combined-index TPM separates the ",
        "fungi and the other two do not, the earlier result was reading fungal ",
        "biomass rather than NGT1 investment.")
