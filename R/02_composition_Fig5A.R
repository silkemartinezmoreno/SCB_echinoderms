# =============================================================================
# 02. Taxonomic composition of SCB, seawater and sediment  (data for Figure 5A)
# -----------------------------------------------------------------------------
# Manuscript: Methods "Data analysis and visualisation"; Results "Composition,
# richness, and diversity of the subcuticular bacteria (SCB)".
# OTU counts are converted to relative abundances per sample and averaged per
# host species (and for seawater and sediment). OTUs are grouped by class
# (Curated_class); low-abundance classes are grouped as "Others", and the two
# unclassified OTUs OTU193 and OTU35301 are kept separately.
# Output (results/):
#   Fig5A_relative_abundance_by_class.tsv  mean relative abundance (%) of each
#                                          class (rows) in each group (columns)
# =============================================================================

source(file.path("R", "00_setup.R"))

# -----------------------------------------------------------------------------
# Samples: SCB of the four host species + seawater + sediment
# -----------------------------------------------------------------------------
meta_comp <- subset(metadata, (type == "subcuticle" & sp %in% species) |
                              type %in% c("agua", "sedimento"))
env_labels <- c(agua = "Water", sedimento = "Sediment")
meta_comp$group <- ifelse(meta_comp$type == "subcuticle", meta_comp$sp,
                          env_labels[meta_comp$type])
group_order <- c(species, "Water", "Sediment")

relab <- to_relab(otu_table[, meta_comp$code])

# Mean relative abundance of each OTU per group (OTUs x groups)
relab_mean <- group_means(relab, meta_comp$group)[, group_order]

# Sum OTUs by class
class_order <- c("Gammaproteobacteria", "Alphaproteobacteria", "Bacteroidia",
                 "Bacilli", "Clostridia", "Chlamydiae", "Actinobacteria",
                 "Acidimicrobiia", "Verrucomicrobiae", "Spirochaetia",
                 "Phycisphaerae", "Planctomycetes", "Bdellovibrionia",
                 "OTU193", "OTU35301", "Others")

otu_class   <- taxonomy$Curated_class[match(rownames(relab_mean), taxonomy$otu)]
class_abund <- rowsum(relab_mean, otu_class)
stopifnot(all(rownames(class_abund) %in% class_order))
class_abund <- class_abund[intersect(class_order, rownames(class_abund)), ]

save_table(data.frame(class = rownames(class_abund), round(class_abund, 4),
                      check.names = FALSE),
           "Fig5A_relative_abundance_by_class.tsv")

message("Figure 5A data done.")
