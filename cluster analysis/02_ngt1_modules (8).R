## =============================================================================
## 02_ngt1_modules.R
##
## Purpose
##   A. Build a gene-level rice count matrix from the RAP-DB Kallisto run.
##   B. Derive the NGT1 trait: NGT1 est_counts / total fungal est_counts.
##   C. Cluster the Chancellor panel into modules.
##   D. Correlate every panel gene against NGT1 WITHIN each species, and compare
##      the correlation profiles between species.
##
## Retained samples (A9, D6, G7, E*, F*, A6_test, H6_test excluded):
##   A n=4  B n=5  C n=5  D n=4  G n=4  H n=5   -> 22 colonised + 5 mock
##
## Statistical health warning, stated once and meant throughout:
##   within-species n is 4-5. Correlation coefficients at that size are
##   hypothesis-generating only. No p-values are computed for the within-species
##   analysis, deliberately -- at n=4 a Spearman rho can take only the values
##   0, +/-0.2, +/-0.4, +/-0.6, +/-0.8, +/-1, and any p attached to it is theatre.
##   Treat the output as a ranked shortlist to follow up, not as a test.
## =============================================================================

## NOTE ON LIBRARY ORDER
## Bioconductor packages are loaded FIRST, tidyverse SECOND. S4Vectors and
## BiocGenerics (pulled in by DESeq2) export count(), rename(), setdiff(),
## first() and others that collide with dplyr. Whichever is loaded last wins, so
## tidyverse must come after. Risky verbs are also namespace-prefixed below --
## belt and braces, because the order is easy to break when editing.
library(DESeq2)
library(tximport)
library(pheatmap)
library(tidyverse)

## -----------------------------------------------------------------------------
## 0. CONFIGURATION
## -----------------------------------------------------------------------------

PROJ       <- "/Volumes/Expansion/Esther"
KALLISTO   <- file.path(PROJ, "results/kallisto_rapdb")         # combined fungus+rice
SPLIT_RICE <- file.path(PROJ, "results/kallisto_rapdb_split")   # rice_abundance.tsv
PANEL      <- file.path(PROJ, "rice_genelists/updated_chancellor_rice_genes_of_interest.csv")
OUTDIR     <- file.path(PROJ, "results/ngt1_modules")

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

## -----------------------------------------------------------------------------
## Figure output helper
##
## Every figure is written twice: PDF for printing, SVG for editing in Illustrator
## or Inkscape. pheatmap's own `filename` argument cannot write SVG (it supports
## only png/pdf/tiff/bmp/jpeg), so pheatmap objects are captured and their gtable
## is drawn into each device explicitly.
##
## SVG device preference: svglite if installed (smaller, cleaner text handling),
## otherwise grDevices::svg(), which needs cairo support. If neither works the
## PDF is still written and a warning is issued -- a missing SVG never stops the
## run.
## -----------------------------------------------------------------------------

open_svg <- function(path, width, height) {
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(path, width = width, height = height); TRUE
  } else if (capabilities("cairo")) {
    grDevices::svg(path, width = width, height = height); TRUE
  } else {
    warning("No SVG device available (install svglite). Skipping ", basename(path))
    FALSE
  }
}

## ggplot objects
save_gg <- function(plot, name, width, height) {
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), plot,
         width = width, height = height)
  if (open_svg(file.path(OUTDIR, paste0(name, ".svg")), width, height)) {
    print(plot); grDevices::dev.off()
  }
  invisible(NULL)
}

## pheatmap objects -- pass the object returned by pheatmap(), not a filename
save_ph <- function(ph, name, width, height) {
  grDevices::pdf(file.path(OUTDIR, paste0(name, ".pdf")),
                 width = width, height = height)
  grid::grid.newpage(); grid::grid.draw(ph$gtable); grDevices::dev.off()
  if (open_svg(file.path(OUTDIR, paste0(name, ".svg")), width, height)) {
    grid::grid.newpage(); grid::grid.draw(ph$gtable); grDevices::dev.off()
  }
  invisible(NULL)
}

EXCLUDE_SAMPLES <- c("A9", "D6", "G7", "A6_test", "H6_test")
EXCLUDE_LETTERS <- c("E", "F")

species_map <- c(
  A = "Rhizophagus irregularis", B = "Funneliformis mosseae",
  C = "Diversispora epigaea",    D = "Gigaspora margarita",
  G = "Clarideoglomus claroideum", H = "Mock"
)

fungal_palette <- c(
  "Rhizophagus irregularis"   = "#D73027",
  "Funneliformis mosseae"     = "#F46D43",
  "Clarideoglomus claroideum" = "#FDAE61",
  "Diversispora epigaea"      = "#FEE08B",
  "Gigaspora margarita"       = "#66BD63",
  "Mock"                      = "#4D4D4D"
)

## Treatment display order for the profile plots: Ri, Fm, Cc, De, Gm.
treatment_order  <- c("A", "B", "G", "C", "D")
treatment_labels <- c(A = "Ri", B = "Fm", G = "Cc", C = "De", D = "Gm")

## The four Chancellor categories. Colours are deliberately outside the fungal
## palette so the two annotation tracks are not confused with one another.
category_palette <- c(
  "AM signalling"                                  = "#762A83",
  "Phosphate perception, transport and signalling" = "#1B7837",
  "Carbon transport and signalling"                = "#B35806",
  "Nitrogen perception, transport and signalling"  = "#2166AC"
)

## Short labels for figure legends. The full names are 30-46 characters and
## consume most of the plot width when used in a pheatmap legend.
category_short <- c(
  "AM signalling"                                  = "AM signalling",
  "Phosphate perception, transport and signalling" = "Phosphate",
  "Carbon transport and signalling"                = "Carbon",
  "Nitrogen perception, transport and signalling"  = "Nitrogen"
)
category_palette_short <- setNames(category_palette[names(category_short)],
                                   category_short)

## Point shapes per category, for every ggplot-based figure. These are the
## fillable base shapes: 21 circle, 22 square, 24 triangle, 23 diamond. A filled
## five-point star is not available in base pch -- 23 stands in for it. If you
## want a true star, install ggstar and swap geom_point for geom_star.
category_shapes <- c(
  "AM signalling"                                  = 21,
  "Phosphate perception, transport and signalling" = 22,
  "Carbon transport and signalling"                = 24,
  "Nitrogen perception, transport and signalling"  = 23
)
category_shapes_short <- setNames(category_shapes[names(category_short)],
                                  category_short)

## NGT1 target CORE identifiers, per sample letter.
##
## The identifier TYPE differs between references, because the combined indexes
## were built from different source annotations:
##   A  RefSeq mRNA accession
##   B  locus tag
##   C  WGS-style mRNA identifier
##   D  CDS-level GenBank set, keyed by PROTEIN accession
##         target IDs look like  lcl|WTPW01001605.1_cds_KAF0426330.1_22741
##         gene-model IDs (g22741.t1) do NOT appear -- use the KAF accession.
##         The trailing number is a CDS ordinal, NOT a gene-model number: the
##         string "22741" matches an unrelated CDS. Always anchor on KAF.
##   G  locus tag
##
## Gigaspora: g22741.t1 -> KAF0342960.1; g23063.t1 -> KAF0493326/27/28.1.
## In a CDS-level index each protein accession is its OWN target, so all four are
## listed and summed. (In a transcript-level index g23063.t1 would be a single
## target -- the index granularity, not the biology, decides this.)
ngt1_targets <- list(
  A = "XM_025334199.2",
  B = "FMOSSE_LOCUS4973",
  C = "gnl|WGS:PQFF|Glove_541g37_mrna",
  D = c("KAF0342960.1", "KAF0493326.1", "KAF0493327.1", "KAF0493328.1"),
  G = c("E4F45_LOCUS8896", "E4F45_LOCUS12355")
)

## Minimum core length permitted for a substring fallback. Short numeric cores
## match coincidental ordinals inside compound identifiers -- exactly how
## "22741" hit lcl|WTPW01001605.1_cds_KAF0426330.1_22741, an unrelated gene.
MIN_SUBSTRING_CORE <- 8

resolve_targets <- function(cores, target_ids) {
  out <- character(0)
  for (core in cores) {
    hit <- target_ids[target_ids == core]
    if (!length(hit)) hit <- target_ids[target_ids == paste0("rna-", core)]
    if (!length(hit) && nchar(core) >= MIN_SUBSTRING_CORE) {
      hit <- target_ids[str_detect(target_ids, fixed(core))]
      if (length(hit) > 1) {
        warning("Core '", core, "' matched ", length(hit),
                " targets by substring: ", paste(hit, collapse = ", "),
                " -- verify before trusting the sum.")
      }
    }
    out <- c(out, hit)
  }
  unique(out)
}

## -----------------------------------------------------------------------------
## 1. Sample table
## -----------------------------------------------------------------------------

all_samples <- basename(list.dirs(KALLISTO, recursive = FALSE))

meta <- tibble(sample = all_samples) %>%
  mutate(letter = str_sub(sample, 1, 1)) %>%
  filter(!sample %in% EXCLUDE_SAMPLES,
         !letter %in% EXCLUDE_LETTERS,
         letter %in% names(species_map)) %>%
  mutate(species = factor(species_map[letter], levels = names(fungal_palette)),
         fungus  = relevel(factor(letter), ref = "H")) %>%   # mock is the reference
  arrange(letter, sample)

message("Samples retained: ", nrow(meta))
print(dplyr::count(meta, species))

## -----------------------------------------------------------------------------
## 2. Rice gene-level counts via tximport
##
## tx2gene is DERIVED here, not read from a file. rice_tx2gene.csv in the project
## root is the NCBI crosswalk (NM_/XM_ accessions -> LOC gene IDs). It does not
## apply to the RAP-DB run: none of its transcript IDs appear in these abundance
## files, and its LOC gene IDs would not match the panel's Os..g....... form.
##
## RAP-DB IDs follow a fixed convention, so the mapping is exact by construction:
##   transcript  Os01t0100100-01
##   gene        Os01g0100100
## The regex captures the chromosome prefix and the seven-digit locus number and
## swaps t for g; any splice-variant suffix is discarded.
## -----------------------------------------------------------------------------

files <- file.path(SPLIT_RICE, meta$sample, "rice_abundance.tsv")
names(files) <- meta$sample
stopifnot(all(file.exists(files)))

probe <- read_tsv(files[1], show_col_types = FALSE)
message("\nRice targets in abundance file: ", nrow(probe))
message("-- example target IDs --"); print(head(probe$target_id, 5))

RAPDB_TX <- "^(Os\\d{2})t(\\d{7})"

matched <- str_detect(probe$target_id, RAPDB_TX)
message("Targets matching the RAP-DB transcript pattern: ",
        sum(matched), " / ", length(matched),
        " (", round(100 * mean(matched), 1), "%)")
if (mean(matched) < 0.95) {
  message("-- non-matching examples --"); print(head(probe$target_id[!matched], 10))
  stop("Transcript IDs do not follow the expected RAP-DB form. Inspect the ",
       "examples above and adjust RAPDB_TX before continuing.")
}

t2g <- tibble(tx = probe$target_id) %>%
  mutate(gene = str_replace(tx, RAPDB_TX, "\\1g\\2"),
         gene = str_remove(gene, "-\\d+$")) %>%
  filter(str_detect(gene, "^Os\\d{2}g\\d{7}$")) %>%
  distinct() %>%
  as.data.frame()

message("tx2gene rows: ", nrow(t2g),
        " | unique transcripts: ", length(unique(t2g$tx)),
        " | unique genes: ", length(unique(t2g$gene)))
print(head(t2g, 3))

## ignoreTxVersion must stay FALSE -- RAP-DB suffixes such as -01 are splice
## variants, not version numbers, and stripping them would merge distinct targets.
txi <- tximport(files, type = "kallisto", tx2gene = t2g,
                ignoreAfterBar = TRUE, ignoreTxVersion = FALSE)

## -----------------------------------------------------------------------------
## 3. DESeq2 object and variance-stabilising transform
##
## Size factors are computed on rice genes only. This matters: the libraries also
## contain fungal reads in wildly different proportions (roughly 0.4% to 15%), so
## a size factor derived from total library depth would make heavily colonised
## samples look globally rice-depleted. Working from the rice-only matrix avoids
## that by construction.
## -----------------------------------------------------------------------------

## colData must carry sample names as rownames. Without them DESeq2 falls back
## to matching countData columns positionally, which happens to be correct here
## but fails silently the moment the sample order changes.
cd <- as.data.frame(meta)
rownames(cd) <- cd$sample
stopifnot(identical(rownames(cd), colnames(txi$counts)))

dds <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ fungus)
keep <- rowSums(counts(dds) >= 10) >= 4          # expressed in at least one group
dds  <- dds[keep, ]
message("\nGenes retained after filtering: ", nrow(dds))

dds <- estimateSizeFactors(dds)

## blind = TRUE: the transform must not be informed by the design, since the
## matrix is about to be used for unsupervised clustering.
vsd <- vst(dds, blind = TRUE)
vmat <- assay(vsd)

saveRDS(dds, file.path(OUTDIR, "dds_rice_rapdb_retained.rds"))
saveRDS(vsd, file.path(OUTDIR, "vsd_rice_rapdb_retained.rds"))

## -----------------------------------------------------------------------------
## 4. NGT1 trait
##
## ngt1_frac = NGT1 est_counts / TOTAL fungal est_counts, from the combined
## abundance file. Explicitly not TPM. Undefined for mock (no fungal targets).
##
## ngt1_tpm is ALSO captured now, summed over the same resolved targets, straight
## from the `tpm` column of the same abundance file. It is used only for the
## heatmap column annotation (Section 10a). Read its units carefully:
##
##   Kallisto TPM here is normalised over the COMBINED rice + fungal index, so
##   the denominator is dominated by rice transcripts. NGT1 TPM therefore falls
##   as colonisation falls, even at constant per-hypha NGT1 expression. It is
##   "NGT1 transcripts per million transcripts in the colonised root", not
##   "per million fungal transcripts". ngt1_frac remains the colonisation-
##   controlled trait and is what every correlation in this script still uses.
## -----------------------------------------------------------------------------

RICE_PATTERN <- "^Os[0-9]{2}t[0-9]{7}"

ngt1_tbl <- map_dfr(meta$sample, function(s) {
  ab <- read_tsv(file.path(KALLISTO, s, "abundance.tsv"), show_col_types = FALSE)
  letter <- str_sub(s, 1, 1)
  cores  <- ngt1_targets[[letter]]
  fung   <- sum(ab$est_counts[!str_detect(ab$target_id, RICE_PATTERN)], na.rm = TRUE)

  ## Kallisto writes the column as `tpm`; guard in case of a re-cased header.
  tpm_col <- intersect(c("tpm", "TPM"), names(ab))[1]
  stopifnot(!is.na(tpm_col))

  if (is.null(cores)) {
    tibble(sample = s, ngt1_counts = NA_real_, ngt1_tpm = NA_real_,
           fungal_counts = fung,
           n_matched = NA_integer_, n_expected = NA_integer_,
           matched_ids = NA_character_)
  } else {
    ids <- resolve_targets(cores, ab$target_id)
    ## CRITICAL: sum(numeric(0)) is 0 in R, so an empty match would otherwise be
    ## reported as "zero expression" and be indistinguishable from a real zero.
    ## Return NA instead -- no targets found means no measurement, not no signal.
    cnt <- if (length(ids) == 0) NA_real_ else
             sum(ab$est_counts[ab$target_id %in% ids], na.rm = TRUE)
    tpm <- if (length(ids) == 0) NA_real_ else
             sum(ab[[tpm_col]][ab$target_id %in% ids], na.rm = TRUE)
    tibble(sample = s, ngt1_counts = cnt, ngt1_tpm = tpm, fungal_counts = fung,
           n_matched = length(ids), n_expected = length(cores),
           matched_ids = paste(ids, collapse = ";"))
  }
}) %>%
  mutate(ngt1_frac = ngt1_counts / fungal_counts)

## Loud failure report. An unresolved species must be fixed, not worked around --
## its NGT1 column is empty, not zero.
unresolved <- ngt1_tbl %>%
  filter(!is.na(n_expected), n_matched < n_expected) %>%
  mutate(letter = str_sub(sample, 1, 1)) %>%
  distinct(letter, n_matched, n_expected)
if (nrow(unresolved)) {
  message("\n!! NGT1 TARGETS DID NOT FULLY RESOLVE !!")
  print(unresolved)
  message("Grep the abundance file to find the real identifier, e.g.\n",
          "  ab <- readr::read_tsv(file.path(KALLISTO, '<sample>', 'abundance.tsv'))\n",
          "  grep('22741', ab$target_id, value = TRUE)\n",
          "then update ngt1_targets. These species carry NA, not 0.")
}

meta <- meta %>% left_join(ngt1_tbl, by = "sample")

## Hard check: any species whose NGT1 failed to resolve, or has no variance,
## cannot support a within-species correlation and is dropped from Section 6.
ngt1_status <- meta %>%
  filter(letter != "H") %>%
  group_by(species, letter) %>%
  summarise(n = n(),
            matched  = paste0(unique(n_matched), "/", unique(n_expected)),
            frac_min = min(ngt1_frac, na.rm = TRUE),
            frac_max = max(ngt1_frac, na.rm = TRUE),
            usable   = n() >= 4 &
                       sd(ngt1_frac, na.rm = TRUE) > 0 &
                       max(ngt1_frac, na.rm = TRUE) > 0,
            .groups = "drop")
print(ngt1_status)

usable_letters <- ngt1_status %>% filter(usable) %>% pull(letter) %>% as.character()
message("Species usable for within-species NGT1 correlation: ",
        paste(usable_letters, collapse = ", "))

write_tsv(meta, file.path(OUTDIR, "sample_metadata_with_ngt1.tsv"))

## -----------------------------------------------------------------------------
## 5. Chancellor panel -> modules
## -----------------------------------------------------------------------------

panel <- read_csv(PANEL, show_col_types = FALSE) %>%
  dplyr::rename(gene = Gene_ID, category = Category,
                name = Name, description = Description)

present <- panel %>% mutate(in_matrix = gene %in% rownames(vmat))
message("\nPanel genes found in the expression matrix: ",
        sum(present$in_matrix), " / ", nrow(present))
if (any(!present$in_matrix)) {
  message("Missing: ", paste(present$gene[!present$in_matrix], collapse = ", "))
}
write_csv(present, file.path(OUTDIR, "panel_gene_presence.csv"))

panel_genes <- unique(present$gene[present$in_matrix])

## Modules are defined on COLONISED samples only. Including mock would introduce
## a dominant colonised/uncolonised axis and the first "module" would simply be
## "genes induced by any fungus" -- true, already known, and not what clustering
## is for here.
col_samples <- meta$sample[meta$letter != "H"]
pmat <- vmat[panel_genes, col_samples, drop = FALSE]

## Genes with no variance across the colonised samples cannot be scaled (they
## produce NaN), and a single NaN row propagates through cor() into hclust(),
## which fails with an opaque "NA/NaN/Inf in foreign function call". Remove them
## explicitly and say how many, rather than discovering it as a crash.
gene_sd  <- apply(pmat, 1, sd)
flat     <- is.na(gene_sd) | gene_sd == 0
if (any(flat)) {
  message("Dropped ", sum(flat), " panel gene(s) with zero variance across ",
          "colonised samples: ", paste(rownames(pmat)[flat], collapse = ", "))
  pmat <- pmat[!flat, , drop = FALSE]
}
panel_genes <- rownames(pmat)
stopifnot(nrow(pmat) >= 3)

## Centre each gene so clustering reflects covariation, not absolute level.
pmat_c <- t(scale(t(pmat), center = TRUE, scale = TRUE))

gene_cor  <- cor(t(pmat_c), method = "spearman")
stopifnot(!any(is.na(gene_cor)))
gene_dist <- as.dist(1 - gene_cor)
hc        <- hclust(gene_dist, method = "average")

K <- 4                                   # <<< inspect the dendrogram, then set >>>
modules <- tibble(gene = panel_genes,
                  module = paste0("M", cutree(hc, k = K))) %>%
  left_join(panel %>% select(gene, category, name), by = "gene")

print(dplyr::count(modules, module, category) %>% arrange(module, desc(n)))
write_csv(modules, file.path(OUTDIR, "panel_modules.csv"))

## Module annotation in greyscale, light to dark, so it reads as an ordinal
## track and does not compete with the category colours or the fungal palette.
module_levels  <- sort(unique(modules$module))
module_palette <- setNames(
  grey.colors(length(module_levels), start = 0.88, end = 0.15),
  module_levels
)

## Module heatmap, samples ordered by species
ann_col <- data.frame(Species = meta$species[match(col_samples, meta$sample)],
                      row.names = col_samples)
ann_row <- data.frame(Module   = modules$module,
                      Category = unname(category_short[modules$category]),
                      row.names = modules$gene)
ann_cols <- list(Species  = fungal_palette[levels(droplevels(ann_col$Species))],
                 Category = category_palette_short,
                 Module   = module_palette)

ph_panel <- pheatmap(pmat_c[, order(ann_col$Species)],
         cluster_rows = hc, cluster_cols = FALSE,
         annotation_col = ann_col, annotation_row = ann_row,
         annotation_colors = ann_cols,
         labels_row = modules$name[match(rownames(pmat_c), modules$gene)],
         fontsize_row = 6, fontsize_col = 7,
         color = colorRampPalette(c("#3288BD", "white", "#D73027"))(51),
         silent = TRUE)
save_ph(ph_panel, "panel_module_heatmap", 9, 10)

## Module eigengenes (first PC of each module), for correlating against NGT1
eigengenes <- modules %>%
  group_by(module) %>%
  group_map(~ {
    m <- pmat_c[.x$gene, , drop = FALSE]
    pc <- prcomp(t(m), center = TRUE)
    tibble(sample = colnames(m), module = .y$module, ME = pc$x[, 1])
  }) %>% bind_rows() %>%
  pivot_wider(names_from = module, values_from = ME)

write_csv(eigengenes, file.path(OUTDIR, "module_eigengenes.csv"))

## -----------------------------------------------------------------------------
## 6. Within-species correlation against NGT1
##
## This is the primary analysis. For each species separately, each panel gene's
## VST expression is correlated against log10(ngt1_frac) across that species'
## replicates. Both Pearson and Spearman are computed:
##   - Spearman is robust but at n=4 takes only 11 possible values, so it is
##     very coarse.
##   - Pearson on the log scale uses the magnitudes and is more informative at
##     these n, at the cost of sensitivity to a single outlying replicate.
## Report Pearson as primary, Spearman as the robustness check, and flag any
## gene where the two disagree in sign.
## -----------------------------------------------------------------------------

meta_col <- meta %>% filter(letter %in% usable_letters) %>%
  mutate(log_ngt1 = log10(ngt1_frac + 1e-8))

within <- map_dfr(usable_letters, function(L) {
  idx <- meta_col$letter == L
  s   <- meta_col$sample[idx]
  y   <- meta_col$log_ngt1[idx]
  m   <- pmat[, s, drop = FALSE]
  stopifnot(identical(colnames(m), s))      # expression and trait must be aligned
  if (sd(y) == 0) {
    warning("NGT1 has no variance in ", L, " -- correlations returned as NA.")
  }
  safe <- function(x, method) {
    if (sd(x) == 0 || sd(y) == 0) NA_real_ else cor(x, y, method = method)
  }
  tibble(
    letter   = L,
    species  = as.character(species_map[[L]]),
    gene     = rownames(m),
    n        = length(s),
    pearson  = apply(m, 1, safe, method = "pearson"),
    spearman = apply(m, 1, safe, method = "spearman")
  )
}) %>%
  mutate(sign_agree = sign(pearson) == sign(spearman)) %>%
  left_join(panel %>% select(gene, category, name), by = "gene") %>%
  left_join(modules %>% select(gene, module), by = "gene")

write_csv(within, file.path(OUTDIR, "within_species_ngt1_correlation.csv"))

## Genes x species matrix of Pearson r -- this is the figure that answers
## "correlates with NGT1 in Gigaspora but not Rhizophagus".
rmat <- within %>%
  select(gene, species, pearson) %>%
  pivot_wider(names_from = species, values_from = pearson) %>%
  column_to_rownames("gene") %>% as.matrix()

## pheatmap clusters rows by default and cannot cluster a matrix containing NA,
## so genes missing a value for any species are held back from the figure (they
## remain in the CSV). Report the count rather than silently shrinking the plot.
complete <- stats::complete.cases(rmat)
if (any(!complete)) {
  message("Held back from the heatmap (NA in at least one species): ",
          sum(!complete), " gene(s)")
}
rmat_p <- rmat[complete, , drop = FALSE]

ann_r <- data.frame(Module   = modules$module[match(rownames(rmat_p), modules$gene)],
                    Category = modules$category[match(rownames(rmat_p), modules$gene)],
                    row.names = rownames(rmat_p))

ph_within <- pheatmap(rmat_p,
         cluster_cols = FALSE,
         annotation_row = ann_r,
         labels_row = modules$name[match(rownames(rmat_p), modules$gene)],
         fontsize_row = 6,
         breaks = seq(-1, 1, length.out = 52),
         color = colorRampPalette(c("#3288BD", "white", "#D73027"))(51),
         main = "Within-species correlation with NGT1 (Pearson r)",
         silent = TRUE)
save_ph(ph_within, "within_species_ngt1_heatmap", 6.5, 10)

## Divergence score: how differently does a gene behave between species?
## High range with consistent sign within each species = the interesting set.
divergence <- within %>%
  group_by(gene, name, category, module) %>%
  summarise(n_species = sum(!is.na(pearson)),
            r_min = if (all(is.na(pearson))) NA_real_ else min(pearson, na.rm = TRUE),
            r_max = if (all(is.na(pearson))) NA_real_ else max(pearson, na.rm = TRUE),
            r_range = r_max - r_min,
            all_signs_agree = all(sign_agree, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(desc(r_range))

write_csv(divergence, file.path(OUTDIR, "ngt1_correlation_divergence.csv"))
print(head(divergence, 15))

## -----------------------------------------------------------------------------
## 7. Between-species (descriptive only, n = number of species)
## -----------------------------------------------------------------------------

sp_means <- tibble(sample = col_samples) %>%
  left_join(meta %>% select(sample, letter, species, ngt1_frac), by = "sample") %>%
  filter(letter %in% usable_letters)

gene_sp_mean <- pmat[, sp_means$sample, drop = FALSE] %>%
  t() %>% as_tibble(rownames = "sample") %>%
  left_join(sp_means %>% select(sample, letter), by = "sample") %>%
  select(-sample) %>%
  group_by(letter) %>% summarise(across(everything(), mean), .groups = "drop")

ngt1_sp_mean <- sp_means %>% group_by(letter) %>%
  summarise(ngt1 = mean(log10(ngt1_frac + 1e-8)), .groups = "drop")

## Join on letter rather than trusting both summarise() calls to return the same
## row order.
sp_joined <- gene_sp_mean %>% left_join(ngt1_sp_mean, by = "letter")
gene_cols <- base::setdiff(names(sp_joined), c("letter", "ngt1"))

between <- tibble(
  gene = gene_cols,
  spearman_between = map_dbl(gene_cols,
                             ~ cor(sp_joined[[.x]], sp_joined$ngt1,
                                   method = "spearman")),
  n_species = nrow(sp_joined)
) %>% left_join(panel %>% select(gene, name, category), by = "gene")

write_csv(between, file.path(OUTDIR, "between_species_ngt1_correlation.csv"))

## -----------------------------------------------------------------------------
## 8. Module profile plots
##
## One panel per module. Thin lines are individual genes (z-scored expression,
## averaged within treatment), coloured by Chancellor category. The heavy black
## line is the module mean. The dashed line is NGT1 / total fungal counts on the
## same panel, rescaled onto a secondary axis, so "when NGT1 goes up, does this
## module go up?" can be read directly.
##
## READ THE Cc POINT WITH CARE. Clarideoglomus NGT1 counts are ~0, which is under
## suspicion as a draft-genome annotation artefact rather than a biological zero.
## The dashed line will dip to the floor at Cc for that reason, and that dip
## should not be interpreted.
## -----------------------------------------------------------------------------

sample_letter <- setNames(meta$letter, meta$sample)

## Per-gene mean z-scored expression within each treatment
gene_profile <- pmat_c %>%
  as_tibble(rownames = "gene") %>%
  pivot_longer(-gene, names_to = "sample", values_to = "z") %>%
  mutate(letter = sample_letter[sample]) %>%
  filter(letter %in% treatment_order) %>%
  group_by(gene, letter) %>%
  summarise(z = mean(z), .groups = "drop") %>%
  left_join(modules %>% select(gene, module, category, name), by = "gene") %>%
  mutate(letter    = factor(letter, levels = treatment_order),
         category_s = factor(unname(category_short[category]),
                             levels = unname(category_short)))

## Module mean
module_profile <- gene_profile %>%
  group_by(module, letter) %>%
  summarise(z = mean(z), .groups = "drop")

## NGT1 per treatment, on the log scale used elsewhere.
##
## Species whose NGT1 could not be measured are EXCLUDED from this trace rather
## than plotted at the pseudocount floor. A species with zero counts would drop
## several log units below the rest and dominate the line shape entirely -- that
## dip is the pseudocount, not biology.
ngt1_usable <- meta %>%
  filter(letter %in% treatment_order) %>%
  group_by(letter) %>%
  summarise(ok = all(!is.na(ngt1_frac)) & all(ngt1_frac > 0) &
                 sd(ngt1_frac, na.rm = TRUE) > 0, .groups = "drop") %>%
  filter(ok) %>% pull(letter)

message("NGT1 trace drawn for: ", paste(ngt1_usable, collapse = ", "),
        " | omitted: ",
        paste(base::setdiff(treatment_order, ngt1_usable), collapse = ", "))

ngt1_profile <- meta %>%
  filter(letter %in% ngt1_usable) %>%
  group_by(letter) %>%
  summarise(ngt1 = mean(log10(ngt1_frac)), .groups = "drop") %>%
  mutate(letter = factor(letter, levels = treatment_order))

## Rescale NGT1 onto the expression range so both fit one panel. The secondary
## axis carries the inverse transform, so the right-hand tick labels are the real
## log10 NGT1 values rather than arbitrary rescaled units.
##
## MIN_NGT1_SPAN is the important guard. Without it, the rescale stretches
## whatever range NGT1 happens to have across the full panel height -- so a
## 1.6-fold spread (0.2 log units) is magnified about tenfold and reads as
## dramatic peaks. Forcing a minimum span means a near-constant NGT1 line LOOKS
## near-constant, which is the honest depiction.
MIN_NGT1_SPAN <- 1.0                       # log10 units

r_expr <- range(module_profile$z, na.rm = TRUE)
r_ngt1 <- range(ngt1_profile$ngt1, na.rm = TRUE)
if (diff(r_ngt1) < MIN_NGT1_SPAN) {
  mid    <- mean(r_ngt1)
  r_ngt1 <- mid + c(-1, 1) * MIN_NGT1_SPAN / 2
}

ngt1_fold <- 10^(diff(range(ngt1_profile$ngt1, na.rm = TRUE)))

to_expr  <- function(x) (x - r_ngt1[1]) / diff(r_ngt1) * diff(r_expr) + r_expr[1]
to_ngt1  <- function(y) (y - r_expr[1]) / diff(r_expr) * diff(r_ngt1) + r_ngt1[1]

ngt1_panel <- tidyr::crossing(module = unique(module_profile$module),
                              ngt1_profile) %>%
  mutate(z_scaled = to_expr(ngt1))

## Module sizes for the facet titles
module_n <- dplyr::count(modules, module, name = "n_genes")
prof_labels <- setNames(
  paste0(module_n$module, " : ", module_n$n_genes, " genes"),
  module_n$module
)

p_prof <- ggplot(gene_profile, aes(letter, z, group = gene)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_line(aes(colour = category_s), linewidth = 0.35, alpha = 0.5) +
  geom_point(aes(fill = category_s, shape = category_s),
             size = 1.5, stroke = 0.2, colour = "grey25", alpha = 0.8) +
  geom_line(data = ngt1_panel,
            aes(letter, z_scaled, group = 1),
            colour = "grey20", linetype = "22", linewidth = 0.9,
            inherit.aes = FALSE) +
  geom_point(data = ngt1_panel,
             aes(letter, z_scaled), colour = "grey20", size = 1.8,
             inherit.aes = FALSE) +
  geom_line(data = module_profile, aes(letter, z, group = 1),
            colour = "black", linewidth = 1.1, inherit.aes = FALSE) +
  scale_colour_manual(values = category_palette_short, name = NULL) +
  scale_fill_manual(values = category_palette_short, name = NULL) +
  scale_shape_manual(values = category_shapes_short, name = NULL) +
  scale_x_discrete(labels = treatment_labels[treatment_order]) +
  scale_y_continuous(
    name = "Relative module expression (z-scored)",
    sec.axis = sec_axis(~ to_ngt1(.),
                        name = expression(log[10]~"(NGT1 / total fungal counts)"))
  ) +
  facet_wrap(~ module, labeller = as_labeller(prof_labels)) +
  labs(x = NULL,
       caption = sprintf(paste("Thin lines: individual genes. Black: module mean.",
                               "Dashed grey: NGT1 fraction (right axis), %.1f-fold",
                               "range across %d species; the axis has a fixed",
                               "minimum span, so a flat line means flat data."),
                         ngt1_fold, nrow(ngt1_profile))) +
  theme_bw(11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7),
        plot.caption = element_text(size = 7, hjust = 0),
        strip.background = element_rect(fill = "grey95"))

save_gg(p_prof, "module_profiles_with_ngt1", 10, 8)

write_csv(gene_profile,   file.path(OUTDIR, "gene_profiles_by_treatment.csv"))
write_csv(module_profile, file.path(OUTDIR, "module_profiles_by_treatment.csv"))

## -----------------------------------------------------------------------------
## 9. NGT1 / total fungal counts, per treatment
##
## Standalone comparison: replicate-level points with a median bar. Log scale,
## because the fraction spans orders of magnitude. Clarideoglomus sits at the
## pseudocount floor -- shown, but labelled as suspect rather than hidden.
## -----------------------------------------------------------------------------

ngt1_points <- meta %>%
  filter(letter %in% treatment_order) %>%
  mutate(letter  = factor(letter, levels = treatment_order),
         species = factor(as.character(species), levels = names(fungal_palette)),
         ngt1_plot = ngt1_frac + 1e-8)

p_ngt1 <- ggplot(ngt1_points, aes(letter, ngt1_plot)) +
  stat_summary(aes(fill = species), fun = median, geom = "crossbar",
               width = 0.55, linewidth = 0.3, colour = "grey30", alpha = 0.55) +
  geom_point(size = 2, colour = "grey15", position = position_jitter(width = 0.08)) +
  scale_fill_manual(values = fungal_palette, name = NULL, drop = TRUE) +
  scale_x_discrete(labels = treatment_labels[treatment_order]) +
  scale_y_log10() +
  labs(x = NULL,
       y = "NGT1 est_counts / total fungal est_counts (log scale)",
       caption = paste("Points are biological replicates; bar is the median.",
                       "Cc values are ~0 (annotation artefact suspected).",
                       "Species with unresolved NGT1 targets are absent, not zero.")) +
  theme_bw(11) +
  theme(legend.text = element_text(face = "italic", size = 8),
        plot.caption = element_text(size = 7, hjust = 0))

save_gg(p_ngt1, "ngt1_fraction_by_treatment", 6.5, 4.5)

write_csv(ngt1_points %>% select(sample, letter, species, ngt1_counts,
                                 fungal_counts, ngt1_frac, ngt1_tpm,
                                 n_matched, n_expected, matched_ids),
          file.path(OUTDIR, "ngt1_fraction_by_sample.csv"))

## -----------------------------------------------------------------------------
## 10. Simplified treatment-level heatmaps
##
## Two versions, sharing the module row ordering so they can be read side by side:
##
##   (a) mean z-scored VST per treatment -- exploratory, matches the profile plots
##   (b) log2 fold-change vs mock from DESeq2 -- the interpretable version, and
##       the one to use as the main figure
##
## Replicate spread is invisible in both. treatment_gene_summary.csv carries the
## within-treatment SD so a gene driven by one outlying replicate can be spotted
## rather than trusted. Keep the replicate-level heatmap as a supplementary panel.
## -----------------------------------------------------------------------------

## (a) mean z-score per treatment ------------------------------------------------

tmean <- gene_profile %>%
  select(gene, letter, z) %>%
  pivot_wider(names_from = letter, values_from = z) %>%
  column_to_rownames("gene") %>%
  as.matrix()
tmean <- tmean[modules$gene[modules$gene %in% rownames(tmean)],
               treatment_order, drop = FALSE]
colnames(tmean) <- treatment_labels[colnames(tmean)]

## Within-treatment SD, written out but not plotted
treatment_sd <- pmat_c %>%
  as_tibble(rownames = "gene") %>%
  pivot_longer(-gene, names_to = "sample", values_to = "z") %>%
  mutate(letter = sample_letter[sample]) %>%
  filter(letter %in% treatment_order) %>%
  group_by(gene, letter) %>%
  summarise(mean_z = mean(z), sd_z = sd(z), n = n(), .groups = "drop") %>%
  mutate(treatment = treatment_labels[letter])

write_csv(treatment_sd, file.path(OUTDIR, "treatment_gene_summary.csv"))

## Column annotation: mean NGT1 TPM per treatment (was mean log10 NGT1 fraction).
##
## UNITS -- state them in the caption too, not only the legend:
##   Kallisto TPM, summed over all resolved NGT1 target transcripts for that
##   species, averaged over the biological replicates of the treatment. TPM is
##   computed over the COMBINED rice + fungal index, so the per-million
##   denominator is whole-root transcripts, not fungal transcripts. Values scale
##   with colonisation as well as with per-hypha NGT1 expression, and the scale
##   is linear, whereas the heatmap body is z-scored per gene. The two are on
##   different scales -- read the top track as its own panel, not against the
##   cells beneath it.
NGT1_LEGEND_TITLE <- "NGT1 (TPM)"

ngt1_tpm_profile <- meta %>%
  filter(letter %in% treatment_order) %>%
  group_by(letter) %>%
  summarise(ngt1_tpm = mean(ngt1_tpm, na.rm = TRUE),
            n_rep    = sum(!is.na(ngt1_tpm)), .groups = "drop")

message("\nMean NGT1 TPM per treatment (combined rice+fungal index):")
print(ngt1_tpm_profile)
write_csv(ngt1_tpm_profile, file.path(OUTDIR, "ngt1_tpm_by_treatment.csv"))

ann_ngt1 <- data.frame(
  x = ngt1_tpm_profile$ngt1_tpm[match(treatment_order,
                                      as.character(ngt1_tpm_profile$letter))],
  row.names = treatment_labels[treatment_order]
)
names(ann_ngt1) <- NGT1_LEGEND_TITLE     # pheatmap takes the legend title from the column name

## Cc is still set to NA deliberately. Clarideoglomus NGT1 counts are ~0
## (suspected draft-genome annotation artefact), so on a linear TPM scale it
## would anchor the gradient at zero and compress the four interpretable fungi
## into the top of the ramp. NA renders as grey -- the honest depiction of "not
## measurable here". Set MASK_CC <- FALSE to plot the raw value instead.
MASK_CC <- TRUE
if (MASK_CC && "Cc" %in% rownames(ann_ngt1)) {
  ann_ngt1["Cc", NGT1_LEGEND_TITLE] <- NA_real_
}

## Row annotation: Module track REMOVED at request; Category retained.
## Row ORDER is unaffected -- it is set by `cluster_rows = hc` acting on the rows
## of `tmean`, and neither has changed. Dropping an annotation track only removes
## a drawn column, it never reorders the matrix.
ann_row10 <- data.frame(
  Category = unname(category_short[modules$category[match(rownames(tmean), modules$gene)]]),
  row.names = rownames(tmean)
)
ann_cols10 <- list(Category = category_palette_short)

## Shared geometry. Cells are sized explicitly rather than left to fill the
## device, which is what produced the crushed column labels: with five columns,
## two annotation tracks and four legends, pheatmap gave the matrix whatever
## width the legends did not want.
## One legend fewer than before (Module dropped), so the matrix can take a little
## more width without the column labels crushing.
CELL_W <- 26
CELL_H <- 9.5
FIG_W  <- 8.0
FIG_H  <- 2 + nrow(tmean) * CELL_H / 72

ph_tz <- pheatmap(tmean,
         cluster_rows = hc, cluster_cols = FALSE,
         cellwidth = CELL_W, cellheight = CELL_H,
         annotation_row = ann_row10, annotation_col = ann_ngt1,
         annotation_colors = ann_cols10,
         annotation_names_col = TRUE,   # print "NGT1 (TPM)" beside the track itself
         labels_row = modules$name[match(rownames(tmean), modules$gene)],
         fontsize_row = 7, fontsize_col = 10, angle_col = 0,
         treeheight_row = 25,
         color = colorRampPalette(c("#3288BD", "white", "#D73027"))(51),
         main = paste0("Mean relative expression per treatment (z-scored)\n",
                       "top track: mean NGT1 abundance, TPM (kallisto, ",
                       "combined rice + fungal index)"),
         silent = TRUE)
save_ph(ph_tz, "treatment_heatmap_zscore", FIG_W, FIG_H)

## (b) log2 fold-change vs mock ---------------------------------------------------
##
## Requires the fitted model. `fungus` was releveled with H as the reference in
## Section 1, so every coefficient is already "fungus vs mock".

dds <- DESeq(dds)
print(resultsNames(dds))

use_shrink <- requireNamespace("apeglm", quietly = TRUE)
if (!use_shrink) {
  message("apeglm not installed -- reporting unshrunken log2 fold-changes. ",
          "Install apeglm for shrinkage; with n = 4-5 per group the unshrunken ",
          "estimates are noisy for low-count genes.")
}

lfc_list <- map(treatment_order, function(L) {
  cf <- paste0("fungus_", L, "_vs_H")
  r  <- if (use_shrink) {
    lfcShrink(dds, coef = cf, type = "apeglm")
  } else {
    results(dds, name = cf)
  }
  as_tibble(as.data.frame(r), rownames = "gene") %>%
    transmute(gene, letter = L, lfc = log2FoldChange, padj)
})
lfc_all <- bind_rows(lfc_list)

write_csv(lfc_all %>% filter(gene %in% modules$gene),
          file.path(OUTDIR, "panel_lfc_vs_mock.csv"))

lfc_mat <- lfc_all %>%
  filter(gene %in% rownames(tmean)) %>%
  select(gene, letter, lfc) %>%
  pivot_wider(names_from = letter, values_from = lfc) %>%
  column_to_rownames("gene") %>% as.matrix()
lfc_mat <- lfc_mat[rownames(tmean), treatment_order, drop = FALSE]
colnames(lfc_mat) <- treatment_labels[treatment_order]

## Significance stars, drawn in the cells
star_mat <- lfc_all %>%
  filter(gene %in% rownames(tmean)) %>%
  mutate(star = case_when(is.na(padj) ~ "", padj < 0.001 ~ "***",
                          padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "")) %>%
  select(gene, letter, star) %>%
  pivot_wider(names_from = letter, values_from = star) %>%
  column_to_rownames("gene") %>% as.matrix()
star_mat <- star_mat[rownames(lfc_mat), treatment_order, drop = FALSE]

## Symmetric colour scale, capped at the 98th percentile of |LFC|. A handful of
## genes reach |LFC| ~ 10; letting them set the range pushes everything else to
## white. Values beyond the cap are drawn at the cap colour -- stated in the
## title so the clipping is not silent.
lim <- as.numeric(quantile(abs(lfc_mat), 0.98, na.rm = TRUE))
lim <- max(lim, 1)
n_clipped <- sum(abs(lfc_mat) > lim, na.rm = TRUE)
message("Colour scale capped at +/-", round(lim, 2),
        " | cells beyond the cap: ", n_clipped)

lfc_plot <- pmin(pmax(lfc_mat, -lim), lim)

ph_lfc <- pheatmap(lfc_plot,
         cluster_rows = hc, cluster_cols = FALSE,
         cellwidth = CELL_W, cellheight = CELL_H,
         annotation_row = ann_row10, annotation_col = ann_ngt1,
         annotation_colors = ann_cols10,
         annotation_names_col = FALSE,
         labels_row = modules$name[match(rownames(lfc_mat), modules$gene)],
         display_numbers = star_mat, number_color = "grey15", fontsize_number = 7,
         fontsize_row = 7, fontsize_col = 10, angle_col = 0,
         treeheight_row = 25,
         breaks = seq(-lim, lim, length.out = 52),
         color = colorRampPalette(c("#3288BD", "white", "#D73027"))(51),
         main = sprintf("log2 fold-change vs mock (scale capped at +/-%.1f)", lim),
         silent = TRUE)
save_ph(ph_lfc, "treatment_heatmap_lfc_vs_mock", FIG_W, FIG_H)

saveRDS(dds, file.path(OUTDIR, "dds_rice_rapdb_fitted.rds"))

## -----------------------------------------------------------------------------
## 11. Module composition
##
## Three views of the same table, because they answer different questions:
##
##   composition_dotgrid  -- every gene as one shaped point, grouped by module.
##                           Shows composition AND size AND which genes, so it is
##                           the one to put in the thesis.
##   composition_stacked  -- proportions on a common baseline. Best for comparing
##                           the SAME category across modules, which pies do badly.
##   composition_pie      -- the requested version. Fine for a single module in a
##                           talk; poor for cross-module comparison, because the
##                           eye judges angle far worse than it judges length.
## -----------------------------------------------------------------------------

composition <- modules %>%
  mutate(category_s = factor(unname(category_short[category]),
                             levels = unname(category_short))) %>%
  dplyr::count(module, category_s, name = "n_genes") %>%
  group_by(module) %>%
  mutate(module_total = sum(n_genes),
         prop = n_genes / module_total) %>%
  ungroup()

write_csv(composition, file.path(OUTDIR, "module_composition.csv"))
print(composition)

comp_labels <- composition %>%
  distinct(module, module_total) %>%
  { setNames(paste0(.$module, " (", .$module_total, " genes)"), .$module) }

## (a) dot grid -- one point per gene ------------------------------------------

dotgrid <- modules %>%
  mutate(category_s = factor(unname(category_short[category]),
                             levels = unname(category_short))) %>%
  arrange(module, category_s, name) %>%
  group_by(module) %>%
  mutate(idx = row_number() - 1,
         col = idx %% 5,
         row = idx %/% 5) %>%
  ungroup()

p_dot <- ggplot(dotgrid, aes(col, -row)) +
  geom_point(aes(fill = category_s, shape = category_s),
             size = 5, stroke = 0.3, colour = "grey25") +
  geom_text(aes(label = name), size = 1.7, colour = "grey20", vjust = 2.4) +
  scale_fill_manual(values = category_palette_short, name = NULL) +
  scale_shape_manual(values = category_shapes_short, name = NULL) +
  facet_wrap(~ module, scales = "free_y",
             labeller = as_labeller(comp_labels)) +
  expand_limits(x = c(-0.5, 4.5)) +
  labs(x = NULL, y = NULL) +
  theme_void(11) +
  theme(legend.position = "bottom",
        strip.text = element_text(face = "bold", margin = margin(4, 4, 6, 4)),
        panel.spacing = unit(1, "lines"))

save_gg(p_dot, "module_composition_dotgrid", 9, 7)

## (b) stacked proportions ------------------------------------------------------

p_stack <- ggplot(composition,
                  aes(x = module, y = prop, fill = category_s)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(n_genes > 0, n_genes, "")),
            position = position_stack(vjust = 0.5),
            size = 3, colour = "white", fontface = "bold") +
  scale_fill_manual(values = category_palette_short, name = NULL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_x_discrete(labels = comp_labels) +
  labs(x = NULL, y = "Share of module") +
  theme_bw(11) +
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank())

save_gg(p_stack, "module_composition_stacked", 7, 5)

## (c) pie charts ---------------------------------------------------------------

p_pie <- ggplot(composition, aes(x = "", y = prop, fill = category_s)) +
  geom_col(width = 1, colour = "white", linewidth = 0.4) +
  coord_polar(theta = "y") +
  geom_text(aes(label = ifelse(prop > 0.06, n_genes, "")),
            position = position_stack(vjust = 0.5),
            size = 3, colour = "white", fontface = "bold") +
  scale_fill_manual(values = category_palette_short, name = NULL) +
  facet_wrap(~ module, labeller = as_labeller(comp_labels)) +
  labs(x = NULL, y = NULL) +
  theme_void(11) +
  theme(legend.position = "bottom",
        strip.text = element_text(face = "bold"))

save_gg(p_pie, "module_composition_pie", 8, 6)

message("\nDone. Read panel_gene_presence.csv and ngt1_status FIRST, then ",
        "treatment_heatmap_lfc_vs_mock.pdf, module_profiles_with_ngt1.pdf, ",
        "module_composition_dotgrid.pdf and within_species_ngt1_heatmap.pdf.")
