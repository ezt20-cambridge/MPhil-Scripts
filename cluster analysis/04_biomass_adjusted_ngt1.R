## =============================================================================
## 04_biomass_adjusted_ngt1.R
##
## Question: how much of the module structure, and of any NGT1 association, is
##           just colonisation extent?
##
## Runs three analyses, each under BOTH biomass measures (trypan blue and fungal
## read fraction), because M1 tracks the two differently (rho 1.00 vs 0.70) and
## the choice may change the answer:
##
##   1. Collinearity check   -- within each species, is NGT1 fraction already
##                              entangled with biomass? If yes, adjustment cannot
##                              separate them for that fungus and the honest
##                              answer there is "cannot tell".
##   2. Residual re-clustering -- regress biomass out of the panel expression
##                              matrix, re-cluster, and compare module membership
##                              against the unadjusted modules.
##   3. Partial correlations -- per species, each gene vs NGT1 controlling for
##                              biomass, reported beside the unadjusted value.
##
## POWER WARNING, once and meant throughout: n is 4-5 per species and
## conditioning on a covariate costs a degree of freedom, leaving 1-2. Nothing
## here is a test. A result is only interesting if the SAME gene shows the SAME
## sign in three or four species independently.
## =============================================================================

library(DESeq2)
library(tidyverse)
library(pheatmap)

PROJ   <- "/Volumes/Expansion/Esther"
MODDIR <- file.path(PROJ, "results/ngt1_modules")
COVDIR <- file.path(PROJ, "results/covariate_check")
OUTDIR <- file.path(PROJ, "results/biomass_adjusted")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

treatment_order  <- c("A", "B", "G", "C", "D")
treatment_labels <- c(A = "Ri", B = "Fm", G = "Cc", C = "De", D = "Gm")
species_map <- c(A = "Rhizophagus irregularis", B = "Funneliformis mosseae",
                 G = "Clarideoglomus claroideum", C = "Diversispora epigaea",
                 D = "Gigaspora margarita")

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
## 1. Load what scripts 01 and 02 already produced
## -----------------------------------------------------------------------------

vsd     <- readRDS(file.path(MODDIR, "vsd_rice_rapdb_retained.rds"))
modules <- read_csv(file.path(MODDIR, "panel_modules.csv"), show_col_types = FALSE)
meta    <- read_tsv(file.path(MODDIR, "sample_metadata_with_ngt1.tsv"),
                    show_col_types = FALSE)
cov     <- read_tsv(file.path(COVDIR, "sample_read_fractions.tsv"),
                    show_col_types = FALSE) %>%
  select(sample, fungal_frac, trypan_pct)

dat <- meta %>%
  left_join(cov, by = "sample") %>%
  filter(letter %in% treatment_order) %>%
  mutate(log_ngt1 = log10(ngt1_frac),
         log_ff   = log10(fungal_frac),
         species  = species_map[letter])

## Mock is absent by construction: NGT1 is undefined there, and its fungal
## fraction is 0 only because H was quantified against a rice-only index.
##
## Among the retained fungi, NGT1 may still be unusable. Clarideoglomus returns
## ~zero counts (suspected draft-annotation artefact), so log10 gives -Inf; any
## species whose targets failed to resolve carries NA. Both cases mean "no
## measurement", not "no expression", and neither can support a correlation.
## Filter them out explicitly and say which, rather than stopping the run.

ngt1_status <- dat %>%
  group_by(letter, species) %>%
  summarise(n           = n(),
            n_missing   = sum(is.na(ngt1_frac)),
            n_zero      = sum(ngt1_frac == 0, na.rm = TRUE),
            frac_min    = suppressWarnings(min(ngt1_frac[ngt1_frac > 0], na.rm = TRUE)),
            frac_max    = suppressWarnings(max(ngt1_frac, na.rm = TRUE)),
            .groups = "drop") %>%
  mutate(fold_range = ifelse(is.finite(frac_min) & frac_min > 0,
                             frac_max / frac_min, NA_real_),
         usable = n_missing == 0 & n_zero == 0 & is.finite(fold_range) & fold_range > 1)

print(ngt1_status)
write_csv(ngt1_status, file.path(OUTDIR, "ngt1_usability.csv"))

treatments <- ngt1_status %>% filter(usable) %>% pull(letter)
dropped    <- ngt1_status %>% filter(!usable)

if (nrow(dropped)) {
  message("\nExcluded from the NGT1 analyses (no usable NGT1 measurement):")
  print(dropped %>% select(letter, species, n_missing, n_zero, frac_max))
  message("  n_missing > 0  -> targets did not resolve; fix ngt1_targets in script 02.")
  message("  n_zero > 0     -> counts are zero; annotation or expression issue.")
}
if (length(treatments) < 2) {
  stop("Fewer than two species have usable NGT1 values -- nothing to compare.")
}
message("Species carried forward: ", paste(treatments, collapse = ", "))

dat <- dat %>% filter(letter %in% treatments)
stopifnot(all(is.finite(dat$log_ngt1)))

vmat <- assay(vsd)[modules$gene, dat$sample, drop = FALSE]

BIOMASS <- c(trypan = "trypan_pct", readfrac = "log_ff")

## -----------------------------------------------------------------------------
## 2. Collinearity check -- can biomass and NGT1 be separated within a species?
## -----------------------------------------------------------------------------

collin <- map_dfr(names(BIOMASS), function(bn) {
  bcol <- BIOMASS[[bn]]
  dat %>%
    group_by(letter, species) %>%
    summarise(
      biomass  = bn,
      n        = n(),
      ngt1_range    = max(ngt1_frac) / min(ngt1_frac),
      biomass_range = max(.data[[bcol]]) - min(.data[[bcol]]),
      r_ngt1_biomass = if (sd(.data[[bcol]]) == 0 || sd(log_ngt1) == 0) NA_real_
                       else cor(log_ngt1, .data[[bcol]], method = "spearman"),
      .groups = "drop"
    )
}) %>%
  mutate(separable = case_when(
    is.na(r_ngt1_biomass)        ~ "no - biomass or NGT1 has no variance",
    abs(r_ngt1_biomass) > 0.9    ~ "no - collinear, adjustment uninterpretable",
    abs(r_ngt1_biomass) > 0.7    ~ "marginal - treat with caution",
    TRUE                         ~ "yes"
  ))

print(collin, n = Inf)
write_csv(collin, file.path(OUTDIR, "collinearity_check.csv"))

## -----------------------------------------------------------------------------
## 3. Residual re-clustering
##
## Biomass is regressed out of each gene, then the panel is re-clustered. If the
## modules survive, they are not merely a colonisation axis. If they dissolve,
## the panel's covariation is essentially one-dimensional -- which is a result,
## not a failure, and needs saying in the write-up either way.
## -----------------------------------------------------------------------------

residualise <- function(mat, covariate) {
  t(apply(mat, 1, function(y) residuals(lm(y ~ covariate))))
}

recluster <- map(names(BIOMASS), function(bn) {
  bcol <- BIOMASS[[bn]]
  rmat <- residualise(vmat, dat[[bcol]])
  keep <- apply(rmat, 1, sd) > 0
  rmat <- rmat[keep, , drop = FALSE]
  rz   <- t(scale(t(rmat)))
  hc   <- hclust(as.dist(1 - cor(t(rz), method = "spearman")), method = "average")
  tibble(gene = rownames(rz),
         biomass = bn,
         module_adj = paste0("R", cutree(hc, k = 2)))
}) %>% bind_rows()

## Unadjusted modules collapsed to the two real ones (M3 and M4 were singleton
## and three-gene peel-offs; they are folded in by nearest membership here only
## so the comparison table is readable).
mod2 <- modules %>% mutate(module_main = ifelse(module %in% c("M1"), "M1", "M2"))

module_shift <- recluster %>%
  left_join(mod2 %>% select(gene, name, category, module_main), by = "gene") %>%
  dplyr::count(biomass, module_main, module_adj) %>%
  arrange(biomass, module_main)

print(module_shift, n = Inf)
write_csv(
  recluster %>% left_join(mod2 %>% select(gene, name, category, module_main), by = "gene"),
  file.path(OUTDIR, "module_membership_before_after.csv")
)

## Concordance: how often do two genes that shared a module still share one?
concordance <- map_dfr(names(BIOMASS), function(bn) {
  m <- recluster %>% filter(biomass == bn) %>%
    left_join(mod2 %>% select(gene, module_main), by = "gene")
  tibble(biomass = bn,
         adjusted_rand = mclust::adjustedRandIndex(m$module_main, m$module_adj))
})
if (requireNamespace("mclust", quietly = TRUE)) {
  print(concordance)
  write_csv(concordance, file.path(OUTDIR, "module_concordance.csv"))
} else {
  message("mclust not installed -- skipping adjusted Rand index. ",
          "module_membership_before_after.csv still shows the shifts directly.")
}

## -----------------------------------------------------------------------------
## 4. Within-species partial correlation against NGT1
##
## partial(x, y | z) via residuals: regress both x and y on z, correlate what is
## left. Reported beside the unadjusted correlation so the effect of adjustment
## is visible per gene, not just in aggregate.
## -----------------------------------------------------------------------------

partial_cor <- function(x, y, z) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  if (sum(ok) < 4) return(NA_real_)
  rx <- residuals(lm(x[ok] ~ z[ok]))
  ry <- residuals(lm(y[ok] ~ z[ok]))
  if (sd(rx) == 0 || sd(ry) == 0) return(NA_real_)
  cor(rx, ry)
}

within_adj <- map_dfr(names(BIOMASS), function(bn) {
  bcol <- BIOMASS[[bn]]
  map_dfr(treatments, function(L) {
    idx <- dat$letter == L
    s   <- dat$sample[idx]
    y   <- dat$log_ngt1[idx]
    z   <- dat[[bcol]][idx]
    m   <- vmat[, s, drop = FALSE]
    tibble(
      biomass  = bn,
      letter   = L,
      species  = species_map[[L]],
      gene     = rownames(m),
      n        = length(s),
      r_raw     = apply(m, 1, function(x) if (sd(x) == 0) NA_real_ else cor(x, y)),
      r_partial = apply(m, 1, function(x) partial_cor(x, y, z))
    )
  })
}) %>%
  left_join(modules %>% select(gene, name, category, module), by = "gene") %>%
  mutate(delta = r_partial - r_raw,
         survives = !is.na(r_partial) & abs(r_partial) > 0.7 &
                    sign(r_partial) == sign(r_raw))

write_csv(within_adj, file.path(OUTDIR, "within_species_ngt1_partial.csv"))

## Consistency across species -- the only thing worth believing at this n.
consistency <- within_adj %>%
  filter(!is.na(r_partial)) %>%
  group_by(biomass, gene, name, category, module) %>%
  summarise(n_species      = n(),
            n_same_sign    = max(sum(r_partial > 0), sum(r_partial < 0)),
            mean_r_partial = mean(r_partial),
            min_abs_r      = min(abs(r_partial)),
            .groups = "drop") %>%
  arrange(desc(n_same_sign), desc(abs(mean_r_partial)))

write_csv(consistency, file.path(OUTDIR, "ngt1_consistency_across_species.csv"))
print(head(consistency, 20))

## -----------------------------------------------------------------------------
## 5. Figure: adjusted vs unadjusted, per species
## -----------------------------------------------------------------------------

p <- within_adj %>%
  filter(!is.na(r_raw), !is.na(r_partial)) %>%
  mutate(treatment = factor(treatment_labels[letter],
                            levels = treatment_labels[treatments])) %>%
  ggplot(aes(r_raw, r_partial)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey90", linewidth = 0.3) +
  geom_point(aes(shape = category), size = 1.8, alpha = 0.7,
             fill = "grey40", colour = "grey20", stroke = 0.2) +
  scale_shape_manual(values = c(21, 22, 24, 23), name = NULL) +
  facet_grid(biomass ~ treatment) +
  labs(x = "Unadjusted correlation with NGT1",
       y = "Partial correlation, controlling for biomass",
       caption = paste("Points on the diagonal are unaffected by adjustment.",
                       "n = 4-5 per species; descriptive only.")) +
  theme_bw(10) +
  theme(legend.position = "bottom", legend.text = element_text(size = 7),
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(p, "ngt1_correlation_adjusted_vs_raw", 10, 5.5)

message("\nDone. Read collinearity_check.csv FIRST -- it determines which ",
        "species the adjusted correlations can be interpreted for at all.")
