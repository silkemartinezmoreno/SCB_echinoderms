# =============================================================================
# 03. Beta diversity: NMDS, PERMANOVA and PERMDISP  (data for Figure 6A-B)
# -----------------------------------------------------------------------------
# Manuscript: Methods "Data analysis and visualisation"; Results "Host identity
# and geography".
# Done twice, on Bray-Curtis dissimilarities of:
#   all_SCB  - the whole SCB community (rarefied counts)
#   core_SCB - the core microbiome (relative abundances of core OTUs, see 00_setup.R)
# For each:
#   - NMDS (k = 2)
#   - PERMANOVA, sequential terms: ~ host species + site
#   - PERMDISP (betadisper + permutest) for host species and for site
#   - Marginal PERMANOVA (by = "margin")
#   - PERMANOVA with restricted permutations: site within host species, and
#     host species within site
# "site" is the sampling site (10 sites; metadata column site).
# Outputs (results/):
#   Fig6A_NMDS_scores_all_SCB.tsv, Fig6B_NMDS_scores_core_SCB.tsv
#       NMDS coordinates of each individual (stress in the file header line)
#   Fig6_beta_diversity_stats_all_SCB.txt, Fig6_beta_diversity_stats_core_SCB.txt
# =============================================================================

source(file.path("R", "00_setup.R"))

n_perm <- 999
# Restricted-permutation PERMANOVAs were run with the default of how(),
# 199 permutations (minimum possible p = 0.005, as reported in the manuscript).
n_perm_restricted <- 199

# -----------------------------------------------------------------------------
# Bray-Curtis dissimilarities (samples in the order of meta_scb)
# -----------------------------------------------------------------------------
dist_all  <- vegdist(t(scb_counts), method = "bray")
core      <- core_matrix(to_relab(scb_counts), meta_scb)
dist_core <- vegdist(t(core), method = "bray")

stopifnot(identical(labels(dist_all), meta_scb$code),
          identical(labels(dist_core), meta_scb$code))

# -----------------------------------------------------------------------------
# Statistics
# -----------------------------------------------------------------------------
beta_stats <- function(d, meta, label) {
  out <- file.path(res_dir, paste0("Fig6_beta_diversity_stats_", label, ".txt"))
  sink(out)
  cat("=====", label, "=====\n\n")

  cat("--- PERMANOVA (sequential): ~ sp + site ---\n")
  set.seed(42)
  print(adonis2(d ~ sp + site, data = meta, permutations = n_perm, by = "terms"))

  cat("\n--- PERMDISP: host species ---\n")
  set.seed(42)
  print(permutest(betadisper(d, meta$sp), permutations = n_perm))

  cat("\n--- PERMDISP: site ---\n")
  set.seed(42)
  print(permutest(betadisper(d, factor(meta$site)), permutations = n_perm))

  cat("\n--- Marginal PERMANOVA: ~ sp + site, by = 'margin' ---\n")
  set.seed(42)
  print(adonis2(d ~ sp + site, data = meta, permutations = n_perm, by = "margin"))

  cat("\n--- PERMANOVA site, permutations restricted within host species ---\n")
  set.seed(42)
  print(adonis2(d ~ site, data = meta,
                permutations = how(blocks = meta$sp, nperm = n_perm_restricted)))

  cat("\n--- PERMANOVA host species, permutations restricted within site ---\n")
  set.seed(42)
  print(adonis2(d ~ sp, data = meta,
                permutations = how(blocks = factor(meta$site), nperm = n_perm_restricted)))
  sink()
  message("Statistics written to ", out)
}

beta_stats(dist_all,  meta_scb, "all_SCB")
beta_stats(dist_core, meta_scb, "core_SCB")

# -----------------------------------------------------------------------------
# NMDS coordinates
# -----------------------------------------------------------------------------
nmds_scores <- function(d, meta, file) {
  set.seed(42)
  nmds <- metaMDS(d, k = 2, trymax = 100, trace = 0)
  sc <- as.data.frame(scores(nmds, display = "sites"))
  sc <- data.frame(code = rownames(sc), sc,
                   meta[match(rownames(sc), meta$code), c("sp", "site", "site_loc")])
  path <- file.path(res_dir, file)
  writeLines(sprintf("# NMDS k = 2, Bray-Curtis; stress = %.3f", nmds$stress), path)
  suppressWarnings(write.table(sc, path, sep = "\t", quote = FALSE,
                               row.names = FALSE, append = TRUE))
  invisible(nmds)
}

nmds_scores(dist_all,  meta_scb, "Fig6A_NMDS_scores_all_SCB.tsv")
nmds_scores(dist_core, meta_scb, "Fig6B_NMDS_scores_core_SCB.tsv")

message("Figure 6 data done.")
