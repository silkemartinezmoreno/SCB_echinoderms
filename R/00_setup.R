# =============================================================================
# 00. Setup: packages, paths, shared objects and helper functions
# -----------------------------------------------------------------------------
# Sourced at the start of every analysis script. Run from the repository root
# (open SCB_echinoderms.Rproj in RStudio, or setwd() to this folder).
# =============================================================================

suppressPackageStartupMessages({
  library(vegan)         # diversity, Bray-Curtis, NMDS, PERMANOVA, PERMDISP, Mantel
  library(ape)           # host phylogeny, Newick export of dendrograms
  library(multcompView)  # compact letter display for post-hoc tests
})

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
# Scripts produce the data and results behind each figure (tables, ordination
# scores, trees), not the figures themselves.
data_dir <- "data"
res_dir  <- "results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# Write a tab-separated table to results/
save_table <- function(x, file, ...) {
  write.table(x, file.path(res_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE, ...)
}

# -----------------------------------------------------------------------------
# Study design
# -----------------------------------------------------------------------------
# Host species (Ophiuroidea, Asteroidea, Echinoidea,
# Holothuroidea)
species <- c("Ophioderma_longicauda",
             "Marthasterias_glacialis",
             "Arbacia_lixula",
             "Holothuria_tubulosa")

# -----------------------------------------------------------------------------
# Data
# -----------------------------------------------------------------------------
# OTU table: OTUs in rows, samples in columns. Counts are rarefied (mean of
# 100 rarefactions to 43,100 reads; see preprocessing/).
otu_table <- read.delim(file.path(data_dir, "otu_table_study.tsv"),
                        row.names = 1, check.names = FALSE,
                        quote = "", comment.char = "")

# Sample metadata. type: subcuticle (SCB), agua (seawater), sedimento (sediment)
# site: sampling site (10 sites); site_loc: sampling region (5 regions)
metadata <- read.delim(file.path(data_dir, "sample_metadata.tsv"),
                       quote = "", comment.char = "", stringsAsFactors = FALSE)

# Taxonomy (SILVA 138.1). Curated_class groups OTUs into the bacterial classes
# shown in Figure 5A; the rest are "Others".
taxonomy <- read.delim(file.path(data_dir, "otu_taxonomy_study.tsv"),
                       quote = "", comment.char = "", stringsAsFactors = FALSE)

# Host phylogeny from TimeTree 5 (all echinoderms available in the database)
host_tree_full <- read.tree(file.path(data_dir, "host_tree_timetree.nwk"))

stopifnot(all(metadata$code %in% colnames(otu_table)))

# -----------------------------------------------------------------------------
# Subcuticular bacteria (SCB) samples of the four host species
# -----------------------------------------------------------------------------
meta_scb <- subset(metadata, type == "subcuticle" & sp %in% species)
scb_counts <- otu_table[, meta_scb$code]            # OTUs x samples, same order
meta_scb$sp <- factor(meta_scb$sp, levels = species)

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

# Relative abundance (%) of each OTU in each sample (columns = samples)
to_relab <- function(x) sweep(x, 2, colSums(x), "/") * 100

# Core microbiome: for each host species, the OTUs present in 100 % of its
# individuals. Each species' core table keeps only its own core OTUs; tables
# are merged and OTUs absent from a species' core are set to 0.
core_matrix <- function(relab, meta) {
  per_species <- lapply(levels(droplevels(meta$sp)), function(s) {
    x <- relab[, meta$code[meta$sp == s], drop = FALSE]
    x <- x[rowSums(x > 0) == ncol(x), , drop = FALSE]
    data.frame(OTU = rownames(x), x, check.names = FALSE)
  })
  core <- Reduce(function(a, b) merge(a, b, by = "OTU", all = TRUE), per_species)
  core[is.na(core)] <- 0
  rownames(core) <- core$OTU
  core$OTU <- NULL
  core[, meta$code]                                   # same sample order as meta
}

# Levene test for homogeneity of variances, Brown-Forsythe version (deviations
# from the group median); same result as lawstat::levene.test() defaults
levene_bf <- function(y, group) {
  group <- factor(group)
  dev <- abs(y - ave(y, group, FUN = median))
  res <- anova(lm(dev ~ group))
  data.frame(test = "Levene (Brown-Forsythe)", F = res$`F value`[1],
             df1 = res$Df[1], df2 = res$Df[2], p.value = res$`Pr(>F)`[1])
}

# Mean of the columns that share the same group label
group_means <- function(x, groups) {
  sapply(unique(groups), function(g) rowMeans(x[, groups == g, drop = FALSE]))
}

# Host tree pruned to the study species
host_tree <- drop.tip(host_tree_full,
                      setdiff(host_tree_full$tip.label, species))
