#!/usr/bin/env Rscript
# =============================================================================
# Prophage vs host GC content -- revised for reviewer comment on Line 295
#   (1) data are PAIRED (each prophage has one host)  -> paired tests, not rank-sum
#   (2) prophages are NESTED in host genomes (pseudoreplication) -> collapse to
#       genome level and/or fit a mixed model with host genome (+ species) as random effect
# Requires: ggplot2 dplyr readr lme4 lmerTest   (optional: emmeans, svglite)
# =============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr)
  library(lme4);    library(lmerTest)
})
has_svglite <- requireNamespace("svglite", quietly = TRUE)
has_emmeans <- requireNamespace("emmeans", quietly = TRUE)

# ---------- CONFIG ----------
gc_file      <- "prophage_weighted_GC_content.csv"          # prophage_id, biosample_id, genome_id, prophage_gc, host_gc
map_file     <- "checkV_quality_tier_prophage_mapping.csv"  # prophage_id, checkv_quality (CHQ/MQ/LQ)
species_file <- NULL   # optional CSV: genome_id, species   e.g. "genome_species.csv"
cluster_col  <- "genome_id"   # host unit used as random effect. Use "biosample_id" if the same
                              # genome can appear under several genome_ids.
set.seed(1)

# ---------- LOAD ----------
gc_df  <- read_csv(gc_file,  show_col_types = FALSE)
map_df <- read_csv(map_file, show_col_types = FALSE)

need <- c("prophage_id", "prophage_gc", "host_gc", cluster_col)
if (length(miss <- setdiff(need, names(gc_df)))) stop("GC file missing: ", paste(miss, collapse = ", "))
if (length(miss <- setdiff(c("prophage_id", "checkv_quality"), names(map_df))))
  stop("Map file missing: ", paste(miss, collapse = ", "))

df <- gc_df %>%
  inner_join(map_df %>% select(prophage_id, checkv_quality), by = "prophage_id") %>%
  rename(group = checkv_quality) %>%
  mutate(group = factor(group, levels = c("CHQ", "MQ", "LQ")),
         host  = .data[[cluster_col]],
         diff  = prophage_gc - host_gc) %>%          # paired difference per prophage
  filter(!is.na(group), !is.na(prophage_gc), !is.na(host_gc), !is.na(host))

use_species <- FALSE
if (!is.null(species_file)) {
  sp <- read_csv(species_file, show_col_types = FALSE) %>% select(all_of(c(cluster_col, "species"))) %>% distinct()
  df <- df %>% left_join(sp, by = setNames(cluster_col, cluster_col))
  use_species <- any(!is.na(df$species))
  if (use_species) df <- df %>% mutate(species = ifelse(is.na(species), "unknown", species))
}

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.4f", p)))

# ---------- 0. HOW MUCH PSEUDOREPLICATION IS THERE? ----------
n_pro <- nrow(df); n_host <- n_distinct(df$host)
per_host <- df %>% count(host, name = "n_prophages")
cat(sprintf("Prophages: %d | distinct host genomes: %d | prophages per host: median %.0f, max %d\n",
            n_pro, n_host, median(per_host$n_prophages), max(per_host$n_prophages)))
cat("Top 10 most-repeated hosts:\n"); print(head(per_host %>% arrange(desc(n_prophages)), 10))
if (use_species) cat(sprintf("Distinct host species: %d\n", n_distinct(df$species)))
cat("\nTier counts (prophages / distinct hosts):\n")
print(df %>% group_by(group) %>% summarise(prophages = n(), hosts = n_distinct(host), .groups = "drop"))

# ---------- 1. PROPHAGE-LEVEL PAIRED TEST (what the reviewer asked for first) ----------
# NOTE: paired fixes the independence-between-groups error, but still treats every prophage as
# independent, so p-values stay inflated if hosts contribute many prophages. Report alongside (2)/(3).
paired_wilcox <- function(x, y) wilcox.test(x, y, paired = TRUE, conf.int = TRUE, exact = FALSE)
pw_all  <- paired_wilcox(df$prophage_gc, df$host_gc)
pw_tier <- lapply(levels(df$group), function(g) { s <- filter(df, group == g); paired_wilcox(s$prophage_gc, s$host_gc) })
names(pw_tier) <- levels(df$group)

cat("\n--- 1. Prophage-level paired Wilcoxon signed-rank (pseudoreplicated; for comparison) ---\n")
cat(sprintf("All: V = %.0f, p %s, Hodges-Lehmann shift = %.3f\n", pw_all$statistic, fmt_p(pw_all$p.value), pw_all$estimate))
for (g in names(pw_tier)) cat(sprintf("%s: V = %.0f, p %s, HL shift = %.3f\n", g, pw_tier[[g]]$statistic,
                                       fmt_p(pw_tier[[g]]$p.value), pw_tier[[g]]$estimate))

# ---------- 2. GENOME-LEVEL (one observation per host) ----------
# Average the prophage-host difference within each host, so each host counts once.
g_all <- df %>% group_by(host) %>%
  summarise(n_pro = n(), host_gc = first(host_gc), prophage_gc = mean(prophage_gc), diff = mean(diff), .groups = "drop")
g_tier <- df %>% group_by(group, host) %>%
  summarise(n_pro = n(), host_gc = first(host_gc), prophage_gc = mean(prophage_gc), diff = mean(diff), .groups = "drop")

gw_all  <- paired_wilcox(g_all$prophage_gc, g_all$host_gc)
gw_tier <- lapply(levels(df$group), function(g) { s <- filter(g_tier, group == g); paired_wilcox(s$prophage_gc, s$host_gc) })
names(gw_tier) <- levels(df$group)

cat("\n--- 2. Host-genome-level paired Wilcoxon (one value per host) ---\n")
cat(sprintf("All (n hosts = %d): V = %.0f, p %s, mean diff = %.3f, HL shift = %.3f\n",
            nrow(g_all), gw_all$statistic, fmt_p(gw_all$p.value), mean(g_all$diff), gw_all$estimate))
for (g in names(gw_tier)) {
  s <- filter(g_tier, group == g)
  cat(sprintf("%s (n hosts = %d): V = %.0f, p %s, mean diff = %.3f, HL shift = %.3f\n", g, nrow(s),
              gw_tier[[g]]$statistic, fmt_p(gw_tier[[g]]$p.value), mean(s$diff), gw_tier[[g]]$estimate))
}

# ---------- 3. MIXED MODELS (host genome [+ species] random effect) ----------
# Response = per-prophage difference (prophage GC - host GC), so the pairing is built in.
# Intercept = mean difference; random intercept absorbs non-independence of prophages in the same host.
re <- if (use_species) "(1 | species) + (1 | host)" else "(1 | host)"
f_all  <- as.formula(paste("diff ~ 1 +", re))
f_tier <- as.formula(paste("diff ~ 0 + group +", re))   # one estimate per tier
f_null <- as.formula(paste("diff ~ 1 +", re))
f_alt  <- as.formula(paste("diff ~ group +", re))

m_all  <- lmer(f_all,  data = df)
m_tier <- lmer(f_tier, data = df)

cat("\n--- 3. Linear mixed model:", deparse(f_all), "---\n")
print(summary(m_all)$coefficients)
cat("Random-effect variances:\n"); print(VarCorr(m_all), comp = "Variance")
cat("\nPer-tier mean difference:", deparse(f_tier), "\n")
tier_coef <- as.data.frame(summary(m_tier)$coefficients)
tier_ci   <- confint(m_tier, method = "Wald")[grep("^group", rownames(confint(m_tier, method = "Wald"))), ]
tier_tab  <- data.frame(tier = levels(df$group), estimate = tier_coef$Estimate, se = tier_coef$`Std. Error`,
                        lwr = tier_ci[, 1], upr = tier_ci[, 2], p = tier_coef$`Pr(>|t|)`)
print(tier_tab, digits = 4)

# Do tiers differ in the prophage-host gap?
m_noTier <- update(m_all, REML = FALSE); m_tierFx <- lmer(f_alt, data = df, REML = FALSE)
lrt <- anova(m_noTier, m_tierFx)
cat("\nTier effect on the gap (LRT, tier vs no tier):\n"); print(lrt)
if (has_emmeans) {
  cat("\nPairwise tier contrasts (Tukey):\n")
  print(emmeans::emmeans(lmer(f_alt, data = df), pairwise ~ group, adjust = "tukey")$contrasts)
}
if (isSingular(m_all)) cat("\nWARNING: singular fit -- random-effect variance ~0.\n")

# Diagnostics (check residuals + random effects look sane)
pdf("gc_mixed_model_diagnostics.pdf", width = 8, height = 4)
par(mfrow = c(1, 2)); qqnorm(resid(m_all), main = "Residual Q-Q"); qqline(resid(m_all))
plot(fitted(m_all), resid(m_all), pch = 16, cex = 0.4, main = "Residuals vs fitted", xlab = "Fitted", ylab = "Residual")
dev.off()

# ---------- 4. FIGURES ----------
# The thick horizontal bars in the old Fig. S3 came from each host's GC being repeated once per
# prophage. These plots use ONE point per host (per tier), so no repeats.
tier_lab <- tier_tab %>% mutate(label = sprintf("est = %.2f%%\np %s", estimate, fmt_p(p)))
lab_df <- tier_lab %>% transmute(group = factor(tier, levels = levels(df$group)), label)

p_diff <- ggplot(g_tier, aes(group, diff, colour = group)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(outlier.shape = NA, linewidth = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8) +
  geom_text(data = lab_df, aes(y = Inf, label = label), vjust = 1.1, colour = "black", size = 4) +
  labs(title = "Prophage - host GC difference (one value per host genome)",
       x = "CheckV quality tier", y = "GC difference (percentage points)") +
  theme_bw(base_size = 14) + theme(legend.position = "none")

p_scatter <- ggplot(g_tier, aes(host_gc, prophage_gc, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.3, size = 0.9) +
  facet_wrap(~ group) +
  labs(title = "Prophage vs host GC (one point per host genome; dashed = equal GC)",
       x = "Host GC (%)", y = "Mean prophage GC (%)") +
  theme_bw(base_size = 14) + theme(legend.position = "none")

ggsave("gc_diff_by_tier.pdf",       p_diff,    width = 6,  height = 6)
ggsave("gc_host_vs_prophage_scatter.pdf", p_scatter, width = 10, height = 4.5)
if (has_svglite) {
  ggsave("gc_diff_by_tier.svg",       p_diff,    width = 6,  height = 6,   device = svglite::svglite)
  ggsave("gc_host_vs_prophage_scatter.svg", p_scatter, width = 10, height = 4.5, device = svglite::svglite)
}

# ---------- 5. TEXT SUMMARY FOR RESULTS / RESPONSE LETTER ----------
ca <- summary(m_all)$coefficients
ci_all <- confint(m_all, method = "Wald")["(Intercept)", ]
L <- c(
  "GC CONTENT: PROPHAGE vs HOST -- REVISED STATS",
  sprintf("Prophages = %d; host genomes = %d%s", n_pro, n_host,
          if (use_species) sprintf("; host species = %d", n_distinct(df$species)) else ""),
  "",
  "A. Prophage-level paired Wilcoxon signed-rank (pseudoreplicated):",
  sprintf("   all: p %s; HL shift %.2f; CHQ p %s; MQ p %s; LQ p %s", fmt_p(pw_all$p.value), pw_all$estimate,
          fmt_p(pw_tier$CHQ$p.value), fmt_p(pw_tier$MQ$p.value), fmt_p(pw_tier$LQ$p.value)),
  "B. Host-genome-level paired Wilcoxon signed-rank:",
  sprintf("   all (n = %d): p %s; mean diff %.2f; CHQ p %s; MQ p %s; LQ p %s", nrow(g_all), fmt_p(gw_all$p.value),
          mean(g_all$diff), fmt_p(gw_tier$CHQ$p.value), fmt_p(gw_tier$MQ$p.value), fmt_p(gw_tier$LQ$p.value)),
  sprintf("C. Mixed model %s:", deparse(f_all)),
  sprintf("   mean diff = %.2f pp (95%% CI %.2f to %.2f), t = %.2f, p %s",
          ca["(Intercept)", "Estimate"], ci_all[1], ci_all[2], ca["(Intercept)", "t value"], fmt_p(ca["(Intercept)", "Pr(>|t|)"])),
  "   per tier: " %>% paste0(paste(sprintf("%s %.2f [%.2f, %.2f] p %s", tier_tab$tier, tier_tab$estimate,
                                             tier_tab$lwr, tier_tab$upr, fmt_p(tier_tab$p)), collapse = "; ")),
  sprintf("   tier effect on gap: LRT chi2 = %.2f, df = %d, p %s", lrt$Chisq[2], lrt$Df[2], fmt_p(lrt$`Pr(>Chisq)`[2]))
)
writeLines(L, "gc_content_summary_v2.txt"); cat("\n", paste(L, collapse = "\n"), "\n")
