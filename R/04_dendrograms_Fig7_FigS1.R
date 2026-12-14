# =============================================================================
# 04. Host phylogeny and SCB similarity dendrograms  (data for Figure 7, Figure S1)
# -----------------------------------------------------------------------------
# Manuscript: Methods "Data analysis and visualisation" (phylosymbiosis);
# Results "Host phylogeny and microbiome".
#   - Host tree: TimeTree 5 phylogeny of echinoderms pruned to the four study
#     species (see 00_setup.R).
#   - Dendrograms: hierarchical clustering (complete linkage) of Bray-Curtis
#     dissimilarities between individuals, computed on relative abundances of
#       Figure 7:  core SCB
#       Figure S1: whole SCB community
# Outputs (results/):
#   Fig7_host_tree.nwk                    pruned host phylogeny (Newick)
#   Fig7_core_SCB_dendrogram.nwk          dendrogram of individuals (Newick,
#   FigS1_all_SCB_dendrogram.nwk          tips = sample codes)
#   Fig7_core_SCB_braycurtis.tsv          Bray-Curtis matrices used for the
#   FigS1_all_SCB_braycurtis.tsv          dendrograms
#   Fig7_FigS1_samples.tsv                host species, site and region of each
#                                         sample, with its position in each
#                                         dendrogram (left to right)
# =============================================================================

source(file.path("R", "00_setup.R"))

relab_scb <- to_relab(scb_counts)
core      <- core_matrix(relab_scb, meta_scb)

# -----------------------------------------------------------------------------
# Host phylogeny
# -----------------------------------------------------------------------------
write.tree(host_tree, file.path(res_dir, "Fig7_host_tree.nwk"))

# -----------------------------------------------------------------------------
# Dendrograms
# -----------------------------------------------------------------------------
dendrogram_data <- function(x, prefix) {
  d  <- vegdist(t(x), method = "bray")
  hc <- hclust(d, method = "complete")

  write.tree(as.phylo(hc), file.path(res_dir, paste0(prefix, "_dendrogram.nwk")))
  dm <- as.matrix(d)
  save_table(data.frame(code = rownames(dm), round(dm, 6), check.names = FALSE),
             paste0(prefix, "_braycurtis.tsv"))

  setNames(match(hc$labels, hc$labels[hc$order]), hc$labels)   # leaf position
}

pos_core <- dendrogram_data(core,      "Fig7_core_SCB")
pos_all  <- dendrogram_data(relab_scb, "FigS1_all_SCB")

samples <- meta_scb[, c("code", "sp", "site", "site_loc")]
samples$position_Fig7  <- pos_core[samples$code]
samples$position_FigS1 <- pos_all[samples$code]
save_table(samples[order(samples$position_Fig7), ], "Fig7_FigS1_samples.tsv")

message("Figure 7 and Figure S1 data done.")
