#!/usr/bin/env Rscript
# =================================================================
# SCRIPT 1 of 2: PROPHAGE BURDEN -- CALCULATION
# =================================================================
# Reads raw genome and prophage files, computes genome-level and
# species-level prophage burden (both COUNT-based and DNA-based
# metrics), and writes two clean intermediate CSVs.
#
# This script does NOT make any figures. Run prophage_burden_figures.R
# afterward, pointed at the two CSVs this script produces.
#
# ---------- OUTPUTS ----------
#   genome_level_burden.csv   -- one row per genome
#   species_level_burden.csv -- one row per species
#
# ---------- REQUIRED INPUT FILES (canonical schema) ----------
# Edit ONLY the two file paths below. Each file must contain AT LEAST
# the listed columns (extra columns are fine and ignored).
#
# 1) genome_info_file -- one row per host genome
#      assembly_id       : character, genome assembly accession
#      biosample_id      : character, links to prophage_file (via prophage_id prefix)
#      organism          : character, species name (TYGS-resolved)
#      genome_size_bp    : numeric, total genome length in BASE PAIRS
#
# 2) prophage_file -- one row per prophage
#      prophage_id       : character, format "<biosample_id>_p<N>"
#                           e.g. "SAMEA2343670_p2" -> biosample_id = "SAMEA2343670"
#                           biosample_id is extracted automatically; do NOT add
#                           a separate biosample_id column unless you also
#                           remove the prophage_id parsing step below.
#      checkv_quality    : character, one of "CHQ", "MQ", "LQ"
#      prophage_length_bp: numeric, prophage length in BASE PAIRS
#
# If your real files use different column names, rename them in your CSVs
# before running this script -- the script intentionally does NOT guess
# at alternate column names, to avoid silent mis-joins.
# ---------- CONFIG ----------
genome_info_file <- "host_metadata.csv"
prophage_file     <- "prophage_data_deduplicated.csv"
# =================================================================

library(dplyr)
library(readr)
library(tidyr)

# ---------- LOAD ----------
genome_info_df <- read_csv(genome_info_file, show_col_types = FALSE)
prophage_df    <- read_csv(prophage_file,    show_col_types = FALSE)

# ---------- VALIDATE REQUIRED COLUMNS ----------
req <- function(df, cols, name) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(sprintf("%s is missing required column(s): %s", name, paste(missing, collapse = ", ")))
  }
}
req(genome_info_df, c("assembly_id", "biosample_id", "organism", "genome_size_bp"), "genome_info_file")
req(prophage_df,    c("prophage_id", "checkv_quality", "prophage_length_bp"),       "prophage_file")

prophage_df$checkv_quality <- factor(prophage_df$checkv_quality, levels = c("CHQ", "MQ", "LQ"))

# ---------- EXTRACT biosample_id FROM prophage_id ----------
# prophage_id format: "<biosample_id>_p<N>" (e.g. "SAMEA2343670_p2" -> "SAMEA2343670")
prophage_df <- prophage_df %>%
  mutate(biosample_id = sub("_p[0-9]+$", "", prophage_id))

n_unparsed <- sum(prophage_df$biosample_id == prophage_df$prophage_id)
if (n_unparsed > 0) {
  cat(sprintf("WARNING: %d prophage_id values did not match the expected '<biosample_id>_p<N>' pattern\n",
              n_unparsed))
  cat("and were left unchanged -- these will likely fail to join to genome_info_file. Inspect them:\n")
  print(prophage_df$prophage_id[prophage_df$biosample_id == prophage_df$prophage_id])
  cat("\n")
}

# ---------- JOIN ----------
genome_info <- genome_info_df %>%
  mutate(genome_size_mb = genome_size_bp / 1e6)

n_genome_info <- nrow(genome_info)

prophage_species <- prophage_df %>%
  inner_join(genome_info %>% select(biosample_id, organism), by = "biosample_id")

n_prophages_total     <- nrow(prophage_df)
n_prophages_unmatched <- n_prophages_total - nrow(prophage_species)
if (n_prophages_unmatched > 0) {
  cat(sprintf("WARNING: %d of %d prophages could not be matched to a host genome ",
              n_prophages_unmatched, n_prophages_total))
  cat("(biosample_id not found in genome_info_file) and are excluded from species-level stats.\n")
  cat("Check that biosample_id formatting matches exactly between the two files.\n\n")
}

# ---------- GENOME-LEVEL BURDEN ----------
# Genomes with zero prophages will NOT appear in prophage_df, so we
# left_join from genome_info and fill count/length = 0.
prophage_per_genome <- prophage_df %>%
  group_by(biosample_id) %>%
  summarise(
    n_prophages             = n(),
    total_prophage_bp       = sum(prophage_length_bp, na.rm = TRUE),
    mean_prophage_length_bp = mean(prophage_length_bp, na.rm = TRUE),
    .groups = "drop"
  )

genome_level_burden <- genome_info %>%
  left_join(prophage_per_genome, by = "biosample_id") %>%
  mutate(n_prophages             = ifelse(is.na(n_prophages), 0, n_prophages),
         total_prophage_bp       = ifelse(is.na(total_prophage_bp), 0, total_prophage_bp),
         mean_prophage_length_bp = ifelse(is.na(mean_prophage_length_bp), 0, mean_prophage_length_bp),
         pct_genome_prophage     = 100 * total_prophage_bp / genome_size_bp) %>%
  select(assembly_id, biosample_id, organism, genome_size_bp, genome_size_mb,
         n_prophages, total_prophage_bp, mean_prophage_length_bp, pct_genome_prophage)

n_genomes_zero_prophage <- sum(genome_level_burden$n_prophages == 0)
cat(sprintf("Total genomes: %d\n", n_genome_info))
cat(sprintf("Genomes with zero detected prophages: %d (%.1f%%)\n\n",
            n_genomes_zero_prophage, 100 * n_genomes_zero_prophage / n_genome_info))

write_csv(genome_level_burden, "genome_level_burden.csv")
cat(sprintf("Wrote genome_level_burden.csv (%d genomes)\n\n", nrow(genome_level_burden)))

# ---------- SPECIES-LEVEL BURDEN ----------
tier_counts <- prophage_species %>%
  count(organism, checkv_quality) %>%
  pivot_wider(names_from = checkv_quality, values_from = n, values_fill = 0)

# Ensure all three tier columns exist even if a tier is absent for all species
for (tier in c("CHQ", "MQ", "LQ")) {
  if (!tier %in% colnames(tier_counts)) tier_counts[[tier]] <- 0
}

species_level_burden <- genome_level_burden %>%
  group_by(organism) %>%
  summarise(
    n_genomes                         = n(),
    total_prophages                   = sum(n_prophages),
    mean_prophages_per_genome         = mean(n_prophages),
    sd_prophages_per_genome           = sd(n_prophages),
    mean_genome_size_mb               = mean(genome_size_mb),
    mean_prophage_length_bp           = mean(mean_prophage_length_bp[n_prophages > 0], na.rm = TRUE),
    mean_total_prophage_bp_per_genome = mean(total_prophage_bp),
    sd_total_prophage_bp_per_genome   = sd(total_prophage_bp),
    mean_pct_genome_prophage          = mean(pct_genome_prophage),
    sd_pct_genome_prophage            = sd(pct_genome_prophage),
    .groups = "drop"
  ) %>%
  mutate(prophages_per_mb        = total_prophages / (n_genomes * mean_genome_size_mb),
         mean_prophage_length_bp = ifelse(is.nan(mean_prophage_length_bp), 0, mean_prophage_length_bp)) %>%
  left_join(tier_counts, by = "organism") %>%
  mutate(CHQ = ifelse(is.na(CHQ), 0, CHQ),
         MQ  = ifelse(is.na(MQ),  0, MQ),
         LQ  = ifelse(is.na(LQ),  0, LQ),
         CHQ_pct = ifelse(total_prophages > 0, 100 * CHQ / total_prophages, 0),
         MQ_pct  = ifelse(total_prophages > 0, 100 * MQ  / total_prophages, 0),
         LQ_pct  = ifelse(total_prophages > 0, 100 * LQ  / total_prophages, 0)) %>%
  arrange(desc(mean_prophages_per_genome))

write_csv(species_level_burden, "species_level_burden.csv")
cat(sprintf("Wrote species_level_burden.csv (%d species)\n\n", nrow(species_level_burden)))

cat("Done. Run prophage_burden_figures.R next, using:\n")
cat("  genome_level_burden.csv\n")
cat("  species_level_burden.csv\n")
