## =============================================================================
## 03_module_profile_plots.R
##
## Standalone. Reads outputs already written by scripts 01 and 02 -- nothing is
## recomputed, so this can be re-run and restyled without refitting anything.
##
## Produces three figures, each as PDF and SVG:
##   A  module_profiles_clean       module mean z-score across treatments
##   B  scale_comparison            NGT1 vs fungal fraction vs trypan blue, all
##                                  on a common fold-range axis
##   C  m1_vs_biomass               M1 against each biomass measure, with rho
##
## Figure B is the point: NGT1 relative expression is near-constant across
## species while the biomass measures span an order of magnitude or more.
## =============================================================================

library(tidyverse)

PROJ   <- "/Volumes/Expansion/Esther"
MODDIR <- file.path(PROJ, "results/ngt1_modules")
COVDIR <- file.path(PROJ, "results/covariate_check")
OUTDIR <- file.path(PROJ, "results/ngt1_modules")

treatment_order  <- c("A", "B", "G", "C", "D")
treatment_labels <- c(A = "Ri", B = "Fm", G = "Cc", C = "De", D = "Gm")

fungal_palette <- c(
  "Rhizophagus irregularis"   = "#D73027",
  "Funneliformis mosseae"     = "#F46D43",
  "Clarideoglomus claroideum" = "#FDAE61",
  "Diversispora epigaea"      = "#FEE08B",
  "Gigaspora margarita"       = "#66BD63"
)
species_map <- c(A = "Rhizophagus irregularis", B = "Funneliformis mosseae",
                 G = "Clarideoglomus claroideum", C = "Diversispora epigaea",
                 D = "Gigaspora margarita")

## Module greys, matching script 02
module_levels  <- c("M1", "M2", "M3", "M4")
module_palette <- setNames(grey.colors(4, start = 0.75, end = 0.05), module_levels)

## --- dual PDF + SVG output ---------------------------------------------------
open_svg <- function(path, width, height) {
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(path, width = width, height = height); TRUE
  } else if (capabilities("cairo")) {
    grDevices::svg(path, width = width, height = height); TRUE
  } else {
    warning("No SVG device available. Skipping ", basename(path)); FALSE
  }
}
save_gg <- function(plot, name, width, height) {
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), plot, width = width, height = height)
  if (open_svg(file.path(OUTDIR, paste0(name, ".svg")), width, height)) {
    print(plot); grDevices::dev.off()
  }
}

## -----------------------------------------------------------------------------
## 1. Load
## -----------------------------------------------------------------------------

mod <- read_csv(file.path(MODDIR, "module_profiles_by_treatment.csv"),
                show_col_types = FALSE) %>%
  mutate(letter = factor(letter, levels = treatment_order),
         module = factor(module, levels = module_levels))

ngt1 <- read_csv(file.path(MODDIR, "ngt1_fraction_by_sample.csv"),
                 show_col_types = FALSE)

## sample_read_fractions.tsv (script 01) carries BOTH fungal_frac and trypan_pct
cov <- read_tsv(file.path(COVDIR, "sample_read_fractions.tsv"),
                show_col_types = FALSE) %>%
  select(sample, fungal_frac, trypan_pct)

per_sample <- ngt1 %>%
  select(sample, letter, ngt1_frac) %>%
  left_join(cov, by = "sample") %>%
  filter(letter %in% treatment_order)

per_treatment <- per_sample %>%
  group_by(letter) %>%
  summarise(ngt1_frac   = mean(ngt1_frac,   na.rm = TRUE),
            fungal_frac = mean(fungal_frac, na.rm = TRUE),
            trypan_pct  = mean(trypan_pct,  na.rm = TRUE),
            .groups = "drop") %>%
  mutate(letter = factor(letter, levels = treatment_order))

## -----------------------------------------------------------------------------
## 2. Figure A -- module profiles
## -----------------------------------------------------------------------------

pA <- ggplot(mod, aes(letter, z, group = module, colour = module)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = module_palette, name = NULL) +
  scale_x_discrete(labels = treatment_labels[treatment_order]) +
  labs(x = NULL, y = "Module mean expression (z-scored)",
       caption = "z-scores computed across colonised samples only; mock excluded.") +
  theme_bw(11) +
  theme(legend.position = "right",
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(pA, "module_profiles_clean", 6.5, 4)

## -----------------------------------------------------------------------------
## 3. Figure B -- scale comparison
##
## Each measure is divided by its own minimum across treatments, so every series
## starts at 1 and the y-axis reads directly as fold-range. This is the only
## honest way to put three quantities with different units on one panel: it
## compares how much each VARIES, which is the actual claim, rather than implying
## their absolute values are comparable.
## -----------------------------------------------------------------------------

scale_dat <- per_treatment %>%
  pivot_longer(-letter, names_to = "measure", values_to = "value") %>%
  group_by(measure) %>%
  mutate(fold = value / min(value[value > 0], na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(measure = recode(measure,
           ngt1_frac   = "NGT1 / total fungal counts",
           fungal_frac = "Fungal read fraction",
           trypan_pct  = "Trypan blue colonisation"),
         measure = factor(measure, levels = c("NGT1 / total fungal counts",
                                              "Fungal read fraction",
                                              "Trypan blue colonisation")))

fold_labels <- scale_dat %>%
  group_by(measure) %>%
  summarise(rng = max(fold) / min(fold), .groups = "drop") %>%
  mutate(lab = sprintf("%s\n(%.1f-fold range)", measure, rng))

pB <- ggplot(scale_dat, aes(letter, fold, group = measure)) +
  geom_hline(yintercept = 1, colour = "grey85", linewidth = 0.3) +
  geom_line(aes(linetype = measure), linewidth = 0.8, colour = "grey25") +
  geom_point(aes(shape = measure), size = 2.6, fill = "white",
             colour = "grey20", stroke = 0.5) +
  scale_shape_manual(values = c(21, 22, 24), name = NULL,
                     labels = fold_labels$lab) +
  scale_linetype_manual(values = c("solid", "22", "42"), name = NULL,
                        labels = fold_labels$lab) +
  scale_x_discrete(labels = treatment_labels[treatment_order]) +
  scale_y_log10() +
  labs(x = NULL, y = "Fold change relative to the lowest treatment (log scale)",
       caption = paste("Each series is divided by its own minimum, so the axis",
                       "reads as fold-range rather than absolute value.")) +
  theme_bw(11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7.5),
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(pB, "scale_comparison", 7, 5)

## -----------------------------------------------------------------------------
## 4. Figure C -- M1 against each biomass measure
##
## Five points. Spearman on n = 5 is descriptive; it is annotated to make the
## contrast between the two measures visible, not as a test.
## -----------------------------------------------------------------------------

m1 <- mod %>% filter(module == "M1") %>% select(letter, m1 = z)

cmp <- per_treatment %>%
  left_join(m1, by = "letter") %>%
  mutate(species = factor(species_map[as.character(letter)],
                          levels = names(fungal_palette))) %>%
  select(letter, species, m1, `Trypan blue colonisation` = trypan_pct,
         `Fungal read fraction` = fungal_frac) %>%
  pivot_longer(c(`Trypan blue colonisation`, `Fungal read fraction`),
               names_to = "measure", values_to = "value")

rho_lab <- cmp %>%
  group_by(measure) %>%
  summarise(rho = cor(value, m1, method = "spearman"), .groups = "drop") %>%
  mutate(lab = sprintf("rho = %.2f", rho))

pC <- ggplot(cmp, aes(value, m1)) +
  geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
  geom_point(aes(fill = species), shape = 21, size = 4,
             colour = "grey25", stroke = 0.4) +
  ggrepel::geom_text_repel(aes(label = treatment_labels[as.character(letter)]),
                           size = 3, colour = "grey30") +
  geom_text(data = rho_lab, aes(x = -Inf, y = Inf, label = lab),
            hjust = -0.3, vjust = 1.6, size = 3.4, inherit.aes = FALSE) +
  scale_fill_manual(values = fungal_palette, name = NULL) +
  facet_wrap(~ measure, scales = "free_x") +
  labs(x = NULL, y = "M1 (arbuscule module) mean z-score",
       caption = "n = 5 treatments; Spearman shown descriptively, not as a test.") +
  theme_bw(11) +
  theme(legend.text = element_text(face = "italic", size = 8),
        legend.position = "bottom",
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(pC, "m1_vs_biomass", 8, 4.5)

## -----------------------------------------------------------------------------
## 5. Numbers behind the figures
## -----------------------------------------------------------------------------

summary_tbl <- per_treatment %>%
  left_join(m1, by = "letter") %>%
  left_join(mod %>% filter(module == "M2") %>% select(letter, m2 = z), by = "letter") %>%
  mutate(treatment = treatment_labels[as.character(letter)], .before = 1)

print(summary_tbl)
print(rho_lab)
print(fold_labels)

write_csv(summary_tbl, file.path(OUTDIR, "treatment_summary_table.csv"))

message("\nDone. Figures written to ", OUTDIR, " as PDF and SVG.")
