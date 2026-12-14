# =============================================================================
# 01. Richness (Chao1) and diversity (Shannon) of SCB  (data for Figure 5B-C)
# -----------------------------------------------------------------------------
# Manuscript: Methods "Data analysis and visualisation"; Results "Composition,
# richness, and diversity of the subcuticular bacteria (SCB)".
#   - Chao1: ANOVA + Tukey HSD (normality and homoscedasticity checked first)
#   - Shannon: not normal -> Kruskal-Wallis + pairwise Wilcoxon (Bonferroni)
# Outputs (results/):
#   Fig5BC_alpha_diversity.tsv  Chao1 and Shannon of each individual
#   Fig5BC_letters.tsv          compact letter display of the post-hoc tests
#   Fig5BC_alpha_diversity_stats.txt  normality, homoscedasticity and tests
# =============================================================================

source(file.path("R", "00_setup.R"))

# -----------------------------------------------------------------------------
# Indices per sample
# -----------------------------------------------------------------------------
samples_x_otus <- t(scb_counts)

div <- data.frame(
  code     = rownames(samples_x_otus),
  observed = specnumber(samples_x_otus),
  chao1    = estimateR(samples_x_otus)["S.chao1", ],   # bias-corrected Chao1
  shannon  = diversity(samples_x_otus, index = "shannon")
)
div <- merge(div, meta_scb, by = "code")
div$sp <- factor(div$sp, levels = species)
div <- div[order(div$sp, div$code), ]

save_table(div, "Fig5BC_alpha_diversity.tsv")

# -----------------------------------------------------------------------------
# Statistics
# -----------------------------------------------------------------------------
stats_file <- file.path(res_dir, "Fig5BC_alpha_diversity_stats.txt")
sink(stats_file)

cat("===== Chao1 =====\n")
print(shapiro.test(div$chao1))                 # normality
print(levene_bf(div$chao1, div$sp))            # homoscedasticity
chao_aov <- aov(chao1 ~ sp, data = div)
print(summary(chao_aov))
chao_tukey <- TukeyHSD(chao_aov)
print(chao_tukey)

cat("\n===== Shannon =====\n")
print(shapiro.test(div$shannon))               # not normal
print(levene_bf(div$shannon, div$sp))
print(kruskal.test(shannon ~ sp, data = div))
shannon_pw <- pairwise.wilcox.test(div$shannon, div$sp, p.adjust.method = "bonferroni")
print(shannon_pw)

sink()

# -----------------------------------------------------------------------------
# Compact letter display (same letter = no significant difference)
# -----------------------------------------------------------------------------
chao_letters <- multcompLetters4(chao_aov, chao_tukey)$sp$Letters

# Pairwise Wilcoxon p-values as a named vector "sp1-sp2"
pw  <- shannon_pw$p.value
idx <- which(!is.na(pw), arr.ind = TRUE)
pw_vec <- setNames(pw[idx], paste(rownames(pw)[idx[, 1]], colnames(pw)[idx[, 2]], sep = "-"))
shannon_letters <- multcompLetters(pw_vec, threshold = 0.05)$Letters

save_table(data.frame(sp              = species,
                      chao1_letters   = chao_letters[species],
                      shannon_letters = shannon_letters[species]),
           "Fig5BC_letters.tsv")

message("Figure 5B-C data done. Statistics in ", stats_file)
