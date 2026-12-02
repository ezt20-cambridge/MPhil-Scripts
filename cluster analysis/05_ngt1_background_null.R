## =============================================================================
## 05_ngt1_background_null.R
##
## THE QUESTION
##   Within a species, most of the Chancellor panel correlates positively with
##   NGT1. Is that specific to these genes, or does the whole rice transcriptome
##   do it? Without a comparison there is no way to tell, and the panel result
##   cannot be interpreted either way.
##
## THREE TESTS, each run separately within each species
##   1. BACKGROUND    -- correlate NGT1 against a large set of non-panel rice
##                       genes, expression-matched to the panel. If background
##                       behaves like the panel, the signal is global, not
##                       NGT1-pathway-specific.
##   2. PERMUTATION   -- shuffle NGT1 across samples within a species and redo
##                       the panel correlations. Gives a calibrated expectation
##                       for how many "consistent" genes arise by chance at n=4-5.
##   3. GLOBAL AXIS   -- correlate NGT1 against PC1 of the rice expression matrix
##                       within each species. If NGT1 tracks the dominant
##                       sample-level axis, that is the mechanism behind a
##                       transcriptome-wide shift.
##
## Expression matching matters in test 1: highly expressed genes have less noisy
## VST values and correlate more readily with anything. An unmatched background
## would differ from the panel for that reason alone.
## =============================================================================

library(DESeq2)
library(tidyverse)

PROJ   <- "/Volumes/Expansion/Esther"
MODDIR <- file.path(PROJ, "results/ngt1_modules")
OUTDIR <- file.path(PROJ, "results/ngt1_background")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

N_BACKGROUND <- 2000     # non-panel genes to sample
N_PERM       <- 1000     # permutations
SEED         <- 1
set.seed(SEED)

treatment_labels <- c(A = "Ri", B = "Fm", C = "De", D = "Gm")
species_map <- c(A = "Rhizophagus irregularis", B = "Funneliformis mosseae",
                 C = "Diversispora epigaea",    D = "Gigaspora margarita")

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
## 1. Load
## -----------------------------------------------------------------------------

vsd     <- readRDS(file.path(MODDIR, "vsd_rice_rapdb_retained.rds"))
modules <- read_csv(file.path(MODDIR, "panel_modules.csv"), show_col_types = FALSE)
meta    <- read_tsv(file.path(MODDIR, "sample_metadata_with_ngt1.tsv"),
                    show_col_types = FALSE)

## Species usable for NGT1: measurable, non-zero, and varying
dat <- meta %>%
  filter(letter %in% names(species_map), !is.na(ngt1_frac), ngt1_frac > 0) %>%
  mutate(log_ngt1 = log10(ngt1_frac))

usable <- dat %>% group_by(letter) %>%
  summarise(n = n(), varies = sd(log_ngt1) > 0, .groups = "drop") %>%
  filter(n >= 4, varies) %>% pull(letter)

message("Species analysed: ", paste(usable, collapse = ", "))
dat <- dat %>% filter(letter %in% usable)

vmat <- assay(vsd)[, dat$sample, drop = FALSE]

## -----------------------------------------------------------------------------
## 2. Expression-matched background set
##
## Panel genes are binned by mean expression; for each bin the same PROPORTION of
## background genes is drawn from the same bin. So the background matches the
## panel's expression profile and any difference between them cannot be
## attributed to expression level.
## -----------------------------------------------------------------------------

gene_mean <- rowMeans(vmat)
panel_genes <- intersect(modules$gene, rownames(vmat))
other_genes <- base::setdiff(rownames(vmat), panel_genes)

bins <- cut(gene_mean, breaks = quantile(gene_mean, probs = seq(0, 1, 0.05)),
            include.lowest = TRUE, labels = FALSE)
names(bins) <- rownames(vmat)

panel_bin_counts <- table(bins[panel_genes])
want_per_bin <- round(N_BACKGROUND * panel_bin_counts / sum(panel_bin_counts))

background_genes <- unlist(lapply(names(want_per_bin), function(b) {
  pool <- other_genes[bins[other_genes] == as.integer(b)]
  k    <- min(want_per_bin[[b]], length(pool))
  if (k > 0) sample(pool, k) else character(0)
}), use.names = FALSE)

message("Panel genes: ", length(panel_genes),
        " | background genes drawn: ", length(background_genes))

## Sanity: the two sets should have similar mean expression
message(sprintf("Mean expression -- panel %.2f, background %.2f",
                mean(gene_mean[panel_genes]), mean(gene_mean[background_genes])))

## -----------------------------------------------------------------------------
## 3. Test 1 -- panel vs background, within each species
## -----------------------------------------------------------------------------

cor_set <- function(genes, L) {
  idx <- dat$letter == L
  y   <- dat$log_ngt1[idx]
  m   <- vmat[genes, dat$sample[idx], drop = FALSE]
  apply(m, 1, function(x) if (sd(x) == 0) NA_real_ else cor(x, y))
}

comparison <- map_dfr(usable, function(L) {
  bind_rows(
    tibble(letter = L, set = "Panel",      gene = panel_genes,
           r = cor_set(panel_genes, L)),
    tibble(letter = L, set = "Background", gene = background_genes,
           r = cor_set(background_genes, L))
  )
}) %>%
  filter(!is.na(r)) %>%
  mutate(species   = species_map[letter],
         treatment = factor(treatment_labels[letter],
                            levels = treatment_labels[usable]))

summary_tbl <- comparison %>%
  group_by(treatment, set) %>%
  summarise(n = n(), median_r = median(r), mean_r = mean(r),
            pct_positive = 100 * mean(r > 0), .groups = "drop")

## Is the panel shifted relative to background? Wilcoxon on the correlation
## distributions. Note this tests the SETS against each other, which is valid --
## unlike testing individual genes, where n = 4-5 makes p-values meaningless.
shift_test <- comparison %>%
  group_by(treatment) %>%
  summarise(
    p_wilcox = wilcox.test(r[set == "Panel"], r[set == "Background"])$p.value,
    median_diff = median(r[set == "Panel"]) - median(r[set == "Background"]),
    .groups = "drop"
  )

print(summary_tbl, n = Inf)
print(shift_test)
write_csv(summary_tbl, file.path(OUTDIR, "panel_vs_background_summary.csv"))
write_csv(shift_test,  file.path(OUTDIR, "panel_vs_background_test.csv"))
write_csv(comparison,  file.path(OUTDIR, "panel_vs_background_correlations.csv"))

p1 <- ggplot(comparison, aes(r, fill = set, colour = set)) +
  geom_density(alpha = 0.35, linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  scale_fill_manual(values = c(Panel = "#D73027", Background = "grey55"), name = NULL) +
  scale_colour_manual(values = c(Panel = "#D73027", Background = "grey35"), name = NULL) +
  facet_wrap(~ treatment, nrow = 1) +
  labs(x = "Correlation with NGT1 (within species)", y = "Density",
       caption = paste("If the red and grey curves overlap, the panel behaves",
                       "like any other set of rice genes and the correlations",
                       "are not NGT1-specific.")) +
  theme_bw(11) +
  theme(legend.position = "bottom", plot.caption = element_text(size = 7, hjust = 0))

save_gg(p1, "panel_vs_background_density", 10, 4)

## -----------------------------------------------------------------------------
## 4. Test 2 -- permutation null for cross-species consistency
##
## Observed: how many panel genes show the same sign of correlation in all
## species? Null: the same count when NGT1 is shuffled within each species.
## -----------------------------------------------------------------------------

count_consistent <- function(y_by_letter) {
  rs <- map_dfr(usable, function(L) {
    idx <- dat$letter == L
    m   <- vmat[panel_genes, dat$sample[idx], drop = FALSE]
    y   <- y_by_letter[[L]]
    tibble(letter = L, gene = panel_genes,
           r = apply(m, 1, function(x) if (sd(x) == 0) NA_real_ else cor(x, y)))
  })
  rs %>% filter(!is.na(r)) %>% group_by(gene) %>%
    summarise(all_same = n() == length(usable) &&
                (all(r > 0) || all(r < 0)), .groups = "drop") %>%
    summarise(k = sum(all_same)) %>% pull(k)
}

observed_y <- split(dat$log_ngt1, dat$letter)[usable]
observed_k <- count_consistent(observed_y)

perm_k <- replicate(N_PERM, {
  count_consistent(lapply(observed_y, sample))
})

perm_p <- (sum(perm_k >= observed_k) + 1) / (N_PERM + 1)

perm_res <- tibble(observed = observed_k,
                   null_mean = mean(perm_k),
                   null_95 = quantile(perm_k, 0.95),
                   p_empirical = perm_p)
print(perm_res)
write_csv(perm_res, file.path(OUTDIR, "permutation_null.csv"))

p2 <- ggplot(tibble(k = perm_k), aes(k)) +
  geom_histogram(binwidth = 1, fill = "grey70", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = observed_k, colour = "#D73027", linewidth = 0.9) +
  labs(x = paste0("Panel genes with the same correlation sign in all ",
                  length(usable), " species"),
       y = "Permutations",
       caption = sprintf(paste("Grey: %d permutations of NGT1 within species.",
                               "Red: observed (%d). Empirical p = %.3f."),
                         N_PERM, observed_k, perm_p)) +
  theme_bw(11) + theme(plot.caption = element_text(size = 7, hjust = 0))

save_gg(p2, "permutation_null", 6, 4)

## -----------------------------------------------------------------------------
## 5. Test 3 -- does NGT1 track the dominant sample-level axis?
##
## PC1 of the rice transcriptome within a species is whatever separates that
## species' samples most strongly -- often library quality or RNA integrity.
## A high correlation between NGT1 and PC1 would explain a transcriptome-wide
## shift without any NGT1-specific biology.
## -----------------------------------------------------------------------------

pc_check <- map_dfr(usable, function(L) {
  idx <- dat$letter == L
  m   <- vmat[, dat$sample[idx], drop = FALSE]
  m   <- m[apply(m, 1, sd) > 0, , drop = FALSE]
  pc  <- prcomp(t(m), center = TRUE, scale. = FALSE)
  var_ex <- pc$sdev^2 / sum(pc$sdev^2)
  y   <- dat$log_ngt1[idx]
  tibble(treatment = treatment_labels[[L]],
         n = sum(idx),
         pc1_var_explained = var_ex[1],
         r_ngt1_pc1 = cor(pc$x[, 1], y),
         r_ngt1_pc2 = if (ncol(pc$x) >= 2) cor(pc$x[, 2], y) else NA_real_)
})

print(pc_check)
write_csv(pc_check, file.path(OUTDIR, "ngt1_vs_pc1.csv"))

## -----------------------------------------------------------------------------
## 6. Verdict
## -----------------------------------------------------------------------------

message("\n---------------- HOW TO READ THIS ----------------")
message("Test 1: if median_r for Panel and Background are similar within a")
message("        species, the correlations are global -- the panel is not")
message("        special, and no NGT1-specific claim can be made.")
message("Test 2: if observed sits inside the grey histogram, the cross-species")
message("        consistency is what chance produces at this sample size.")
message("Test 3: |r_ngt1_pc1| above ~0.8 means NGT1 is tracking the dominant")
message("        sample-level axis, which would explain a global shift.")
message("A panel-specific result needs: Test 1 shifted, Test 2 significant,")
message("and Test 3 low. Anything less is not yet interpretable.")
