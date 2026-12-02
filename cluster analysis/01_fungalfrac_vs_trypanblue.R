## =============================================================================
## 01_fungalfrac_vs_trypanblue.R
##
## Purpose
##   1. Partition each sample's combined (fungus + RAP-DB rice) Kallisto output
##      into fungal and rice est_counts.
##   2. Derive fungal_frac  = fungal_est_counts / (fungal_est_counts + rice_est_counts)
##      and NGT1_frac       = NGT1_est_counts   / fungal_est_counts
##   3. Test agreement between fungal_frac and trypan-blue % colonisation, to
##      decide whether fungal_frac can replace trypan_pct as the DESeq2 covariate.
##
## Why the unsplit directory
##   results/kallisto_rapdb_split/ contains only rice_abundance.tsv. The fungal
##   targets are still in results/kallisto_rapdb/<sample>/abundance.tsv, so the
##   partition is done here from the original run. Both numerator and denominator
##   then come from one quantification against one index.
##
## Samples: A9 excluded. D6 INCLUDED. A6_test excluded (not a biological sample).
## =============================================================================

library(tidyverse)
library(jsonlite)
library(readxl)

## -----------------------------------------------------------------------------
## 0. CONFIGURATION
## -----------------------------------------------------------------------------

PROJ        <- "/Volumes/Expansion/Esther"
KALLISTO    <- file.path(PROJ, "results/kallisto_rapdb")
TRYPAN_XLSX <- file.path(PROJ, "AM_colonization/w7_coneexp2_AM_Scoring_Table.xlsx")
OUTDIR      <- file.path(PROJ, "results/covariate_check")

EXCLUDE <- c("A9", "A6_test", "H6_test")

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

species_map <- c(
  A = "Rhizophagus irregularis",  B = "Funneliformis mosseae",
  C = "Diversispora epigaea",     D = "Gigaspora margarita",
  E = "Paraglomus laccatum",      F = "Archaeospora europaea",
  G = "Clarideoglomus claroideum", H = "Mock"
)

## Established AM fungal palette. Archaeospora and Mock are not part of it;
## neutral greys are assigned so plots that still include them do not silently
## recycle a species colour.
fungal_palette <- c(
  "Rhizophagus irregularis"   = "#D73027",
  "Funneliformis mosseae"     = "#F46D43",
  "Clarideoglomus claroideum" = "#FDAE61",
  "Diversispora epigaea"      = "#FEE08B",
  "Gigaspora margarita"       = "#66BD63",
  "Paraglomus laccatum"       = "#3288BD",
  "Archaeospora europaea"     = "#9E9E9E",
  "Mock"                      = "#4D4D4D"
)

## NGT1 target CORE identifiers, per sample letter.
##
## These are written WITHOUT any "rna-" prefix. resolve_targets() below matches
## each core against the abundance file in three widening passes (exact, then
## "rna-"-prefixed, then substring) and reports which form actually matched.
## The previous run failed silently on Gigaspora because the prefix differs
## between the NCBI and RAP-DB index builds; this removes that failure mode for
## every species at once.
##
## Gigaspora: two transcript models. g23063.t1 carries three protein accessions
## (KAF0493326.1, KAF0493327.1, KAF0493328.1) but is ONE transcript target --
## it is counted once, not three times.
ngt1_targets <- list(
  A = "XM_025334199.2",                        # UZO13174.1
  B = "FMOSSE_LOCUS4973",                      # CAG8519829.1
  C = "gnl|WGS:PQFF|Glove_541g37_mrna",        # RHZ48850.1
  D = c("g22741.t1",                           # KAF0342960.1
        "g23063.t1"),                          # KAF0493326.1 / .27 / .28
  E = "PBRASI_LOCUS7932",                      # CAG8606507.1
  F = c("ALEPTO_LOCUS7367", "ALEPTO_LOCUS697"),# CAG8583349.1, CAG8446172.1
  G = c("E4F45_LOCUS8896", "E4F45_LOCUS12355") # CAJ0753812.1, CAJ0757271.1
)

## Resolve a vector of core IDs against the target_id column of one abundance
## file. Returns the matched target_id strings plus a per-core audit row.
resolve_targets <- function(cores, target_ids) {
  map_dfr(cores, function(core) {
    hit <- target_ids[target_ids == core]
    how <- "exact"
    if (!length(hit)) {
      hit <- target_ids[target_ids == paste0("rna-", core)]
      how <- "rna_prefix"
    }
    if (!length(hit)) {
      hit <- target_ids[str_detect(target_ids, fixed(core))]
      how <- "substring"
    }
    if (!length(hit)) how <- "NOT FOUND"
    tibble(core = core, matched_id = if (length(hit)) hit else NA_character_,
           match_type = how)
  })
}

## Rice targets in the RAP-DB index. Everything not matching is treated as fungal.
## Section 2 prints examples of both classes -- CHECK THEM before trusting the split.
RICE_PATTERN <- "^Os[0-9]{2}t[0-9]{7}"

## -----------------------------------------------------------------------------
## 1. Locate samples
## -----------------------------------------------------------------------------

sample_dirs <- list.dirs(KALLISTO, recursive = FALSE)
names(sample_dirs) <- basename(sample_dirs)
sample_dirs <- sample_dirs[!names(sample_dirs) %in% EXCLUDE]

message("Samples found: ", length(sample_dirs))

## -----------------------------------------------------------------------------
## 2. Partition each abundance.tsv into rice and fungal
## -----------------------------------------------------------------------------

parse_sample <- function(dir, sample) {
  ab <- read_tsv(file.path(dir, "abundance.tsv"), show_col_types = FALSE)
  ri <- fromJSON(file.path(dir, "run_info.json"))

  is_rice <- str_detect(ab$target_id, RICE_PATTERN)

  letter <- str_sub(sample, 1, 1)
  cores  <- ngt1_targets[[letter]]

  if (is.null(cores)) {            # mock: no fungal targets exist
    res <- tibble(core = NA_character_, matched_id = NA_character_,
                  match_type = NA_character_)
    ngt1 <- NA_real_; n_hit <- NA_integer_; n_exp <- NA_integer_
    how  <- NA_character_
  } else {
    res   <- resolve_targets(cores, ab$target_id)
    ids   <- res$matched_id[!is.na(res$matched_id)]
    ngt1  <- sum(ab$est_counts[ab$target_id %in% ids], na.rm = TRUE)
    n_hit <- length(ids)
    n_exp <- length(cores)
    how   <- paste(unique(res$match_type), collapse = ",")
  }

  list(
    row = tibble(
      sample            = sample,
      n_targets         = nrow(ab),
      n_rice_targets    = sum(is_rice),
      n_fungal_targets  = sum(!is_rice),
      rice_est_counts   = sum(ab$est_counts[is_rice],  na.rm = TRUE),
      fungal_est_counts = sum(ab$est_counts[!is_rice], na.rm = TRUE),
      ngt1_est_counts   = ngt1,
      ngt1_targets_hit  = n_hit,
      ngt1_targets_exp  = n_exp,
      ngt1_match_type   = how,
      n_processed       = as.numeric(ri$n_processed),
      n_pseudoaligned   = as.numeric(ri$n_pseudoaligned)
    ),
    audit = res %>% mutate(sample = sample, .before = 1)
  )
}

parsed <- imap(sample_dirs, ~ parse_sample(.x, .y))
dat    <- map_dfr(parsed, "row")
audit  <- map_dfr(parsed, "audit")

## --- Diagnostic: confirm the rice/fungal split is doing what you think -------
ex <- read_tsv(file.path(sample_dirs[[1]], "abundance.tsv"), show_col_types = FALSE)
message("\n-- Example RICE target IDs --")
print(head(ex$target_id[str_detect(ex$target_id, RICE_PATTERN)], 5))
message("-- Example FUNGAL target IDs --")
print(head(ex$target_id[!str_detect(ex$target_id, RICE_PATTERN)], 5))

## --- Diagnostic: how did each NGT1 core resolve? -----------------------------
## `match_type` should read "exact" or "rna_prefix". A "substring" match means
## the resolver guessed -- inspect `matched_id` before trusting the counts.
## "NOT FOUND" means the core string is absent from that species' index.
ngt1_resolution <- audit %>%
  distinct(sample, core, matched_id, match_type) %>%
  mutate(letter = str_sub(sample, 1, 1)) %>%
  distinct(letter, core, matched_id, match_type)
print(ngt1_resolution, n = Inf)

## --- Diagnostic: did every expected NGT1 target actually match? -------------
ngt1_report <- dat %>%
  select(sample, ngt1_targets_hit, ngt1_targets_exp, ngt1_match_type, ngt1_est_counts) %>%
  mutate(all_found = ngt1_targets_hit == ngt1_targets_exp)
if (any(ngt1_report$all_found == FALSE, na.rm = TRUE)) {
  warning("NGT1 target strings missing in some samples -- see ngt1_target_report.tsv. ",
          "Likely the rapdb index uses different target naming than kallisto_NCBI.")
}

## -----------------------------------------------------------------------------
## 3. Derived quantities
##
##   fungal_frac  -- biomass proxy; candidate DESeq2 covariate
##   ngt1_frac    -- NGT1 counts over TOTAL fungal counts (NOT TPM), the network
##                   variable. Biomass-independent by construction.
## -----------------------------------------------------------------------------

dat <- dat %>%
  mutate(
    letter       = str_sub(sample, 1, 1),
    species      = species_map[letter],
    fungal_frac  = fungal_est_counts / (fungal_est_counts + rice_est_counts),
    frac_of_lib  = fungal_est_counts / n_processed,
    ngt1_frac    = ngt1_est_counts / fungal_est_counts,
    map_rate     = n_pseudoaligned / n_processed
  ) %>%
  arrange(letter, sample)

stopifnot(!any(is.na(dat$species)))

## Sanity: mock should be ~0 fungal. If it is not, the H index leaked fungal
## targets or a sample is mislabelled.
mock_frac <- dat %>% filter(letter == "H") %>% pull(fungal_frac)
message("\nMock fungal_frac range: ",
        paste(signif(range(mock_frac), 3), collapse = " - "))

## -----------------------------------------------------------------------------
## 4. Trypan blue -- sheet "AM Results"
##    Filter to Counted == 1; colonisation as a decimal = Total / 100
##    (Total = number of scored views showing colonisation, out of 100).
##    Slide holds the sample ID; Condition is the fungus letter.
## -----------------------------------------------------------------------------

trypan <- read_excel(TRYPAN_XLSX, sheet = "AM Results") %>%
  filter(Counted == 1) %>%
  transmute(sample     = as.character(Slide),
            trypan_pct = as.numeric(Total) / 100)

## B6 is scored but was not sequenced; A9 is sequenced but not scored.
seq_only   <- setdiff(dat$sample, trypan$sample)
score_only <- setdiff(trypan$sample, dat$sample)
message("\nSequenced but not scored: ", paste(seq_only,   collapse = ", "))
message("Scored but not sequenced: ",   paste(score_only, collapse = ", "))

dat <- dat %>% left_join(trypan, by = "sample")

## -----------------------------------------------------------------------------
## 5. Correlation
##
## The scoring table is heavily zero-inflated: several treatments scored 0 or
## near-0 colonised views. Three nested sample sets are therefore reported,
## because they answer progressively narrower questions:
##
##   all          -- every sample with both measurements. Dominated by the mass
##                   of points at (0, ~0); rho here mostly measures
##                   "colonised vs not", which is not what the covariate is for.
##   non-mock     -- drops H only.
##   colonised    -- drops every sample scoring 0 views. This is the set in which
##                   the covariate has to behave, since it is the set where
##                   colonisation actually varies.
##
## Report all three. If they disagree, the disagreement is the finding.
## -----------------------------------------------------------------------------

MIN_VIEWS <- 0   # samples must exceed this (in views) to count as colonised

paired    <- dat %>% filter(!is.na(trypan_pct))
non_mock  <- paired %>% filter(letter != "H")
colonised <- non_mock %>% filter(trypan_pct * 100 > MIN_VIEWS)

safe_cor <- function(x, y, method = "spearman") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

summarise_set <- function(d, label) {
  tibble(set = label, n = nrow(d),
         n_zero_trypan = sum(d$trypan_pct == 0),
         spearman    = safe_cor(d$fungal_frac, d$trypan_pct),
         pearson_log = safe_cor(log10(d$fungal_frac), d$trypan_pct, "pearson"))
}

cor_summary <- bind_rows(
  summarise_set(paired,    "all samples"),
  summarise_set(non_mock,  "non-mock"),
  summarise_set(colonised, "colonised only (>0 views)")
)

## Within-species. Species whose trypan values are all identical (e.g. all zero)
## return NA rather than a spurious number -- that is the correct answer, and it
## also tells you which fungi cannot inform the covariate decision at all.
cor_by_species <- non_mock %>%
  group_by(species) %>%
  summarise(n            = n(),
            n_zero       = sum(trypan_pct == 0),
            trypan_range = sprintf("%.2f - %.2f", min(trypan_pct), max(trypan_pct)),
            spearman     = safe_cor(fungal_frac, trypan_pct),
            .groups = "drop")

## Plain description of colonisation by treatment -- read this before the rhos.
colonisation_profile <- paired %>%
  group_by(species) %>%
  summarise(n = n(),
            median_trypan = median(trypan_pct),
            max_trypan    = max(trypan_pct),
            n_zero        = sum(trypan_pct == 0),
            median_fungal_frac = median(fungal_frac),
            .groups = "drop")

print(colonisation_profile); print(cor_summary); print(cor_by_species)

## -----------------------------------------------------------------------------
## 6. Plots
## -----------------------------------------------------------------------------

## Species ordered to match the palette, so legends are consistent across figures.
sp_levels <- names(fungal_palette)
non_mock <- non_mock %>% mutate(species = factor(species, levels = sp_levels))

fungal_scale <- scale_colour_manual(values = fungal_palette, drop = TRUE)

p1 <- ggplot(non_mock, aes(trypan_pct, fungal_frac)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey40",
              linewidth = 0.4, alpha = 0.15) +
  geom_point(aes(colour = species), size = 2.8) +
  ggrepel::geom_text_repel(aes(label = sample), size = 2.4,
                           colour = "grey30", max.overlaps = 25) +
  fungal_scale +
  scale_y_log10() +
  labs(x = "Trypan blue colonisation (proportion of views)",
       y = expression(log[10]~"(fungal read fraction)"), colour = NULL,
       subtitle = sprintf("Non-mock n = %d (rho = %.2f) | colonised-only n = %d (rho = %.2f)",
                          cor_summary$n[2], cor_summary$spearman[2],
                          cor_summary$n[3], cor_summary$spearman[3])) +
  theme_bw(11) + theme(legend.text = element_text(face = "italic"))

## Second panel: NGT1_frac against fungal_frac. If these correlate strongly, the
## NGT1 variable is not as biomass-independent as intended and needs a partial
## correlation later.
p2 <- ggplot(non_mock, aes(fungal_frac, ngt1_frac, colour = species)) +
  geom_point(size = 2.8) +
  fungal_scale +
  scale_x_log10() + scale_y_log10() +
  labs(x = expression(log[10]~"(fungal read fraction)"),
       y = expression(log[10]~"(NGT1 counts / total fungal counts)"), colour = NULL) +
  theme_bw(11) + theme(legend.text = element_text(face = "italic"))

ggsave(file.path(OUTDIR, "fungalfrac_vs_trypanblue.pdf"), p1, width = 7, height = 5)
ggsave(file.path(OUTDIR, "ngt1frac_vs_fungalfrac.pdf"),   p2, width = 7, height = 5)

## -----------------------------------------------------------------------------
## 7. Outputs
## -----------------------------------------------------------------------------

write_tsv(dat,            file.path(OUTDIR, "sample_read_fractions.tsv"))
write_tsv(cor_summary,    file.path(OUTDIR, "correlation_summary.tsv"))
write_tsv(cor_by_species, file.path(OUTDIR, "correlation_by_species.tsv"))
write_tsv(colonisation_profile, file.path(OUTDIR, "colonisation_profile.tsv"))
write_tsv(ngt1_report,    file.path(OUTDIR, "ngt1_target_report.tsv"))
write_tsv(ngt1_resolution, file.path(OUTDIR, "ngt1_target_resolution.tsv"))

message("\nDone. Check ngt1_target_resolution.tsv first -- every row should read ",
        "exact or rna_prefix, never substring or NOT FOUND.")
