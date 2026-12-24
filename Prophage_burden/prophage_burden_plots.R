#!/usr/bin/env Rscript
# =================================================================
# PROPHAGE BURDEN -- Plots
# =================================================================
# Reads the two intermediate CSVs produced by burden_deduplictaed_phages.R
# and produces all figures, the genome-size regression table, and a
# text summary for Results writing. Does NOT touch the raw input files.
#
# ---------- OUTPUTS ----------
#   Main figure:
#     prophage_burden_main.pdf / .svg
#       Panel A: prophage count per genome (histogram, whole dataset)
#       Panel B: % genome that is prophage (histogram, whole dataset)
#       Panel C: top species by mean prophage count per genome
#                (violin + every individual genome; diamond = species mean)
#       Panel D: top species by mean % genome that is prophage
#                (violin + every individual genome; diamond = species mean)
#
#   Supplementary figures:
#     prophage_burden_supp_count_vs_pctgenome.pdf / .svg
#       Genome-level scatter: prophage count vs. % genome prophage
#     prophage_burden_supp_genomesize_relationship.pdf / .svg
#       Genome size vs. burden, 2 panels (count, total prophage bp),
#       each with linear + quadratic fit overlaid
#
#   Tables / text:
#     burden_vs_genomesize_regression_table.csv
#       Full coefficients (estimate, SE, t, p) for linear and quadratic
#       models of both burden metrics vs. genome size, plus R2/adj-R2/AIC
#       per model and a linear-vs-quadratic model comparison (F-test).
#     prophage_burden_summary.txt
#       Plain-language summary for Results writing.
#Author: AQIB JAVAID
#
# ---------- REQUIRED INPUT FILES ----------
genome_level_file  <- "genome_level_burden.csv"
species_level_file <- "species_level_burden.csv"

# Minimum number of genomes a species must have to be included in the
# top-species ranking panels (C, D). Does NOT affect any report/table --
# every species in species_level_burden.csv is unaffected by this.
min_genomes_for_ranking <- 10

# Number of top species to display in panels C and D
top_n_species <- 15
# =================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(svglite)
library(patchwork)
library(scales)

# ---------- LOAD ----------
genome_df  <- read_csv(genome_level_file,  show_col_types = FALSE)
species_df <- read_csv(species_level_file, show_col_types = FALSE)

req <- function(df, cols, name) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(sprintf("%s is missing required column(s): %s", name, paste(missing, collapse = ", ")))
  }
}
req(genome_df,  c("organism", "genome_size_bp", "genome_size_mb", "n_prophages",
                   "total_prophage_bp", "pct_genome_prophage"), "genome_level_file")
req(species_df, c("organism", "n_genomes", "mean_prophages_per_genome", "sd_prophages_per_genome",
                   "mean_pct_genome_prophage", "sd_pct_genome_prophage"), "species_level_file")

# =================================================================
# MAIN FIGURE: 4-panel (2x2)
# =================================================================

# ---------- PANEL A: prophage count per genome (histogram) ----------
panel_a <- ggplot(genome_df, aes(x = n_prophages)) +
  geom_histogram(binwidth = 1, fill = "#2c7fb8", color = "white", boundary = -0.5) +
  labs(title = "Prophage count per genome", x = "Prophages per genome", y = "Number of genomes") +
  scale_x_continuous(breaks = pretty_breaks()) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

# ---------- PANEL B: % genome that is prophage (histogram) ----------
panel_b <- ggplot(genome_df, aes(x = pct_genome_prophage)) +
  geom_histogram(bins = 40, fill = "#41ab5d", color = "white") +
  labs(title = "Prophage DNA as % of genome", x = "% of genome that is prophage", y = "Number of genomes") +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

# ---------- PANEL C: top species by mean prophage count ----------
top_by_count_ranked <- species_df %>%
  filter(n_genomes >= min_genomes_for_ranking) %>%
  slice_max(order_by = mean_prophages_per_genome, n = top_n_species)
# Plotting copy only: factor levels reversed so geom_col displays rank-1 at the TOP of the bar chart
top_by_count <- top_by_count_ranked %>%
  mutate(organism = factor(organism, levels = rev(organism)))

n_eligible <- sum(species_df$n_genomes >= min_genomes_for_ranking)
n_total    <- nrow(species_df)
cat(sprintf("Species with >= %d genomes (eligible for ranking panels): %d of %d total species\n",
            min_genomes_for_ranking, n_eligible, n_total))
cat(sprintf("Showing top %d in panels C and D.\n\n", min(top_n_species, n_eligible)))

# Helper: per-genome data for the ranked species, with the same top-to-bottom
# ordering as the ranking, and "n" appended to each axis label.
make_species_dist_data <- function(ranked_df) {
  lab <- setNames(sprintf("%s (n=%d)", ranked_df$organism, ranked_df$n_genomes),
                  ranked_df$organism)
  genome_df %>%
    filter(organism %in% ranked_df$organism) %>%
    mutate(organism_lab = factor(lab[organism], levels = rev(unname(lab))))
}

# Helper: violin + all individual genomes + species mean (diamond).
# scale = "width" gives every violin the same max width so shape (unimodal,
# bimodal, skewed) is comparable across species regardless of n.
make_species_violin <- function(dist_df, x_var, fill_col, title, subtitle, x_lab,
                                bw_adjust = 1) {
  ggplot(dist_df, aes(x = .data[[x_var]], y = organism_lab)) +
    geom_violin(fill = fill_col, alpha = 0.35, color = fill_col, scale = "width",
                adjust = bw_adjust, trim = TRUE, linewidth = 0.4) +
    geom_point(position = position_jitter(height = 0.28, width = 0, seed = 1),
               size = 0.6, alpha = 0.25, color = "grey20") +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.6,
                 fill = "white", color = "black", stroke = 0.8) +
    labs(title = title, subtitle = subtitle, x = x_lab, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
}

dist_count <- make_species_dist_data(top_by_count_ranked)

# Prophage count is an integer, so the density is smoothed over discrete values;
# adjust = 3 avoids spurious comb-like bumps at each integer (needed for large
# species such as V. parahaemolyticus). Legend note: "Violins are kernel-density
# smoothed; prophage counts are integers."
panel_c <- make_species_violin(
  dist_count, "n_prophages", "#d95f02",
  title    = sprintf("Top %d species by prophage count", min(top_n_species, n_eligible)),
  subtitle = sprintf("Each point = one genome; diamond = mean (species with \u2265 %d genomes)", min_genomes_for_ranking),
  x_lab    = "Prophages per genome",
  bw_adjust = 3
) + scale_x_continuous(breaks = pretty_breaks(), limits = c(0, NA))

# ---------- PANEL D: top species by mean % genome prophage ----------
top_by_pct_ranked <- species_df %>%
  filter(n_genomes >= min_genomes_for_ranking) %>%
  slice_max(order_by = mean_pct_genome_prophage, n = top_n_species)
# Plotting copy only: factor levels reversed so geom_col displays rank-1 at the TOP of the bar chart
top_by_pct <- top_by_pct_ranked %>%
  mutate(organism = factor(organism, levels = rev(organism)))

dist_pct <- make_species_dist_data(top_by_pct_ranked)

panel_d <- make_species_violin(
  dist_pct, "pct_genome_prophage", "#7570b3",
  title    = sprintf("Top %d species by prophage DNA burden", min(top_n_species, n_eligible)),
  subtitle = sprintf("Each point = one genome; diamond = mean (species with \u2265 %d genomes)", min_genomes_for_ranking),
  x_lab    = "% of genome that is prophage"
) + scale_x_continuous(limits = c(0, NA))

# ---------- COMBINE & SAVE MAIN FIGURE ----------
main_fig <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_annotation(tag_levels = "A")

ggsave("prophage_burden_main.pdf", main_fig, width = 14, height = 11, device = cairo_pdf)
ggsave("prophage_burden_main.svg", main_fig, width = 14, height = 11, dpi = 300, device = svglite)
cat("Wrote prophage_burden_main.pdf / .svg\n\n")

# Check whether the count-ranking and pct-ranking agree on which species are "top"
top_count_set <- as.character(top_by_count$organism)
top_pct_set   <- as.character(top_by_pct$organism)
overlap_n     <- length(intersect(top_count_set, top_pct_set))
cat(sprintf("Overlap between top-%d-by-count and top-%d-by-%%genome species lists: %d species in common\n\n",
            length(top_count_set), length(top_pct_set), overlap_n))

# =================================================================
# SUPPLEMENTARY FIGURE 1: count vs. % genome prophage (genome-level scatter)
# =================================================================
supp1 <- ggplot(genome_df, aes(x = n_prophages, y = pct_genome_prophage)) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.35, size = 1.2, color = "#3182bd") +
  labs(title = "Prophage count vs. DNA burden (per genome)",
       x = "Prophages per genome",
       y = "% of genome that is prophage") +
  scale_x_continuous(breaks = pretty_breaks()) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))

ggsave("prophage_burden_supp_count_vs_pctgenome.pdf", supp1, width = 7, height = 6, dpi = 300)
ggsave("prophage_burden_supp_count_vs_pctgenome.svg", supp1, width = 7, height = 6, dpi = 300, device = svglite)
cat("Wrote prophage_burden_supp_count_vs_pctgenome.pdf / .svg\n\n")

# =================================================================
# SUPPLEMENTARY FIGURE 2 + REGRESSION TABLE:
# genome size vs. burden -- linear vs. quadratic
# =================================================================
# Genome size is mean-centered before squaring to avoid the severe
# multicollinearity (and resulting numerically unstable SEs) that comes
# from regressing on x and x^2 directly when x has a narrow range
# relative to its mean. Centering does not change model fit (R2, AIC,
# fitted values) -- only coefficient scale/interpretability and
# numerical stability. The regression table below reports coefficients
# on the CENTERED scale (genome_size_mb_c = genome_size_mb - mean(genome_size_mb)).
# The intercept is therefore the predicted burden AT the mean genome size,
# not at genome size = 0 (which would be meaningless for this variable).

genome_df <- genome_df %>%
  mutate(genome_size_mb_c  = genome_size_mb - mean(genome_size_mb, na.rm = TRUE),
         genome_size_mb_c2 = genome_size_mb_c^2)

fit_models <- function(y_var, y_label) {
  f_lin  <- as.formula(paste(y_var, "~ genome_size_mb_c"))
  f_quad <- as.formula(paste(y_var, "~ genome_size_mb_c + genome_size_mb_c2"))

  m_lin  <- lm(f_lin,  data = genome_df)
  m_quad <- lm(f_quad, data = genome_df)

  comp <- anova(m_lin, m_quad)  # nested F-test: does the quadratic term help?

  list(y_label = y_label, m_lin = m_lin, m_quad = m_quad, comp = comp)
}

res_count <- fit_models("n_prophages",       "Prophage count")
res_bp    <- fit_models("total_prophage_bp", "Total prophage DNA (bp)")

# ---------- BUILD REGRESSION TABLE (tidy, all coefficients) ----------
tidy_model <- function(model, y_label, model_type) {
  s <- summary(model)
  coefs <- as.data.frame(s$coefficients)
  coefs$term <- rownames(coefs)
  colnames(coefs) <- c("estimate", "std_error", "t_value", "p_value", "term")
  coefs$y_variable   <- y_label
  coefs$model_type   <- model_type
  coefs$r_squared    <- s$r.squared
  coefs$adj_r_squared <- s$adj.r.squared
  coefs$aic          <- AIC(model)
  coefs[, c("y_variable", "model_type", "term", "estimate", "std_error", "t_value",
            "p_value", "r_squared", "adj_r_squared", "aic")]
}

regression_table <- bind_rows(
  tidy_model(res_count$m_lin,  res_count$y_label, "linear"),
  tidy_model(res_count$m_quad, res_count$y_label, "quadratic"),
  tidy_model(res_bp$m_lin,     res_bp$y_label,     "linear"),
  tidy_model(res_bp$m_quad,    res_bp$y_label,     "quadratic")
)

# Append the linear-vs-quadratic model comparison (F-test) as extra rows
add_comparison_row <- function(comp, y_label) {
  data.frame(
    y_variable = y_label, model_type = "linear_vs_quadratic_Ftest", term = "quadratic_term_added",
    estimate = NA, std_error = NA, t_value = comp$`F`[2], p_value = comp$`Pr(>F)`[2],
    r_squared = NA, adj_r_squared = NA, aic = NA
  )
}

regression_table <- bind_rows(
  regression_table,
  add_comparison_row(res_count$comp, res_count$y_label),
  add_comparison_row(res_bp$comp,    res_bp$y_label)
)

# Record the centering reference value so centered coefficients can be
# related back to the raw genome_size_mb scale if needed downstream.
regression_table$genome_size_mb_centering_value <- mean(genome_df$genome_size_mb, na.rm = TRUE)

write_csv(regression_table, "burden_vs_genomesize_regression_table.csv")
cat("Wrote burden_vs_genomesize_regression_table.csv\n\n")
cat(sprintf("Note: genome_size_mb_c = genome_size_mb - %.4f (mean genome size, Mb)\n\n",
            mean(genome_df$genome_size_mb, na.rm = TRUE)))

cat("--- Linear vs. quadratic model comparison (prophage count ~ genome size) ---\n")
print(res_count$comp)
cat(sprintf("\nLinear R2 = %.4f | Quadratic R2 = %.4f | Linear AIC = %.1f | Quadratic AIC = %.1f\n\n",
            summary(res_count$m_lin)$r.squared, summary(res_count$m_quad)$r.squared,
            AIC(res_count$m_lin), AIC(res_count$m_quad)))

cat("--- Linear vs. quadratic model comparison (total prophage bp ~ genome size) ---\n")
print(res_bp$comp)
cat(sprintf("\nLinear R2 = %.4f | Quadratic R2 = %.4f | Linear AIC = %.1f | Quadratic AIC = %.1f\n\n",
            summary(res_bp$m_lin)$r.squared, summary(res_bp$m_quad)$r.squared,
            AIC(res_bp$m_lin), AIC(res_bp$m_quad)))

# ---------- SUPPLEMENTARY FIGURE 2: scatter + fitted curves ----------
make_fit_panel <- function(y_var, y_label, res, point_color) {
  pred_range <- data.frame(
    genome_size_mb_c = seq(min(genome_df$genome_size_mb_c, na.rm = TRUE),
                            max(genome_df$genome_size_mb_c, na.rm = TRUE), length.out = 200)
  )
  pred_range$genome_size_mb_c2 <- pred_range$genome_size_mb_c^2
  pred_range$genome_size_mb <- pred_range$genome_size_mb_c + mean(genome_df$genome_size_mb, na.rm = TRUE)
  pred_range$fit_lin  <- predict(res$m_lin,  newdata = pred_range)
  pred_range$fit_quad <- predict(res$m_quad, newdata = pred_range)

  ggplot(genome_df, aes(x = genome_size_mb, y = .data[[y_var]])) +
    geom_point(alpha = 0.25, size = 1, color = point_color) +
    geom_line(data = pred_range, aes(x = genome_size_mb, y = fit_lin),
              color = "black", linetype = "dashed", linewidth = 0.8, inherit.aes = FALSE) +
    geom_line(data = pred_range, aes(x = genome_size_mb, y = fit_quad),
              color = "red", linewidth = 0.8, inherit.aes = FALSE) +
    labs(title = sprintf("%s vs. genome size", y_label),
         subtitle = "Dashed = linear fit, red = quadratic fit",
         x = "Genome size (Mb)", y = y_label) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold"))
}

supp2_a <- make_fit_panel("n_prophages",       "Prophage count",          res_count, "#2c7fb8")
supp2_b <- make_fit_panel("total_prophage_bp", "Total prophage DNA (bp)", res_bp,    "#41ab5d")

supp2 <- supp2_a + supp2_b + plot_annotation(tag_levels = "A")

ggsave("prophage_burden_supp_genomesize_relationship.pdf", supp2, width = 13, height = 6, dpi = 300)
ggsave("prophage_burden_supp_genomesize_relationship.svg", supp2, width = 13, height = 6, dpi = 300, device = svglite)
cat("Wrote prophage_burden_supp_genomesize_relationship.pdf / .svg\n\n")

# =================================================================
# TEXT SUMMARY FOR RESULTS WRITING
# =================================================================
summary_lines <- c()
add <- function(...) summary_lines <<- c(summary_lines, sprintf(...))

fmt_p <- function(p) if (is.na(p)) "NA" else if (p < 0.001) "< 0.001" else sprintf("%.4f", p)

add("=================================================================")
add("PROPHAGE BURDEN -- SUMMARY FOR RESULTS WRITING")
add("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
add("=================================================================")
add("")
add("Dataset: %d genomes, %d species", nrow(genome_df), nrow(species_df))
add("Genomes with zero detected prophages: %d (%.1f%%)",
    sum(genome_df$n_prophages == 0), 100 * sum(genome_df$n_prophages == 0) / nrow(genome_df))
add("")
add("Overall prophage count: mean = %.2f +/- %.2f per genome (range %d-%d)",
    mean(genome_df$n_prophages), sd(genome_df$n_prophages),
    min(genome_df$n_prophages), max(genome_df$n_prophages))
add("Overall DNA burden: mean = %.2f%% +/- %.2f%% of genome is prophage (range %.2f-%.2f%%)",
    mean(genome_df$pct_genome_prophage), sd(genome_df$pct_genome_prophage),
    min(genome_df$pct_genome_prophage), max(genome_df$pct_genome_prophage))
add("")
add("Top species by mean prophage COUNT per genome (n >= %d genomes):", min_genomes_for_ranking)
for (i in seq_len(min(5, nrow(top_by_count)))) {
  r <- top_by_count_ranked[i, ]
  add("  %d. %s (n=%d genomes): %.2f +/- %.2f prophages/genome",
      i, r$organism, r$n_genomes, r$mean_prophages_per_genome, r$sd_prophages_per_genome)
}
add("")
add("Top species by mean DNA BURDEN (%% genome prophage; n >= %d genomes):", min_genomes_for_ranking)
for (i in seq_len(min(5, nrow(top_by_pct)))) {
  r <- top_by_pct_ranked[i, ]
  add("  %d. %s (n=%d genomes): %.2f%% +/- %.2f%% genome prophage",
      i, r$organism, r$n_genomes, r$mean_pct_genome_prophage, r$sd_pct_genome_prophage)
}
add("")
add("Overlap between top-%d-by-count and top-%d-by-%%genome species: %d species in common",
    length(top_count_set), length(top_pct_set), overlap_n)
add("(Low overlap suggests burden by count and burden by DNA amount highlight different species --")
add("worth noting whether some species carry few but large prophages, or many small ones.)")
add("")
add("GENOME SIZE RELATIONSHIP")
add("-----------------------------------------------------------------")
add("Prophage count ~ genome size:")
add("  Linear:    R2 = %.4f, AIC = %.1f", summary(res_count$m_lin)$r.squared, AIC(res_count$m_lin))
add("  Quadratic: R2 = %.4f, AIC = %.1f", summary(res_count$m_quad)$r.squared, AIC(res_count$m_quad))
add("  Quadratic term significant? F = %.3f, p = %s",
    res_count$comp$`F`[2], fmt_p(res_count$comp$`Pr(>F)`[2]))
add("")
add("Total prophage DNA (bp) ~ genome size:")
add("  Linear:    R2 = %.4f, AIC = %.1f", summary(res_bp$m_lin)$r.squared, AIC(res_bp$m_lin))
add("  Quadratic: R2 = %.4f, AIC = %.1f", summary(res_bp$m_quad)$r.squared, AIC(res_bp$m_quad))
add("  Quadratic term significant? F = %.3f, p = %s",
    res_bp$comp$`F`[2], fmt_p(res_bp$comp$`Pr(>F)`[2]))
add("")
add("Interpretation guide: if the quadratic term is NOT significant (p > 0.05) and/or")
add("adds negligible R2, the linear model is preferred (simpler, equally good fit) --")
add("i.e., burden scales proportionally with genome size. If the quadratic term IS")
add("significant with a meaningfully higher R2/lower AIC, burden scales non-linearly")
add("with genome size (e.g., disproportionately higher in larger genomes).")
add("")
add("=================================================================")
add("FILES PRODUCED")
add("-----------------------------------------------------------------")
add("  prophage_burden_main.pdf / .svg")
add("  prophage_burden_supp_count_vs_pctgenome.pdf / .svg")
add("  prophage_burden_supp_genomesize_relationship.pdf / .svg")
add("  burden_vs_genomesize_regression_table.csv")
add("  prophage_burden_summary.txt (this file)")
add("=================================================================")

writeLines(summary_lines, "prophage_burden_summary.txt")
cat("Wrote prophage_burden_summary.txt\n\n")

cat("All done.\n")
