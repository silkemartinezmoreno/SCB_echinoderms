# =============================================================================
# 05. Phylosymbiosis test: Mantel tests
# -----------------------------------------------------------------------------
# Manuscript: Methods "Data analysis and visualisation" (phylosymbiosis).
# Correlation between host phylogenetic distances (cophenetic distances of the
# TimeTree phylogeny) and Bray-Curtis dissimilarities of SCB communities, for
# the core and for the whole SCB assemblage. Relative abundances are averaged
# per host species before computing Bray-Curtis.
# Output (results/): mantel_phylosymbiosis.txt
# =============================================================================

source(file.path("R", "00_setup.R"))

relab_scb <- to_relab(scb_counts)
core      <- core_matrix(relab_scb, meta_scb)
sp_vec    <- as.character(meta_scb$sp)

host_dist <- cophenetic.phylo(host_tree)[species, species]

mantel_host <- function(x) {
  means <- group_means(x, sp_vec)[, species]
  microb_dist <- as.matrix(vegdist(t(means), method = "bray"))[species, species]
  set.seed(42)
  mantel(as.dist(host_dist), as.dist(microb_dist), method = "pearson",
         permutations = 9999)
}

out <- file.path(res_dir, "mantel_phylosymbiosis.txt")
sink(out)
cat("===== Host phylogeny vs core SCB (species means) =====\n")
print(mantel_host(core))
cat("\n===== Host phylogeny vs all SCB (species means) =====\n")
print(mantel_host(relab_scb))
sink()

message("Mantel tests written to ", out)
