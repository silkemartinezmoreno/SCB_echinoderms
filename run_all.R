# =============================================================================
# Reproduce all analyses of:
#   Martínez-Moreno et al. "Host identity drives spatial distribution and
#   composition of subcuticular bacteria in echinoderms"
#   (submitted to The ISME Journal)
# -----------------------------------------------------------------------------
# Run from the repository root:
#   Rscript run_all.R        (or open SCB_echinoderms.Rproj and source this file)
# The scripts write to results/ the data and statistics behind each figure
# (tables, ordination scores, trees); the figures themselves are not drawn.
# Sequence processing (preprocessing/) is not run here: it needs the raw reads.
# =============================================================================

# Install missing CRAN packages
required <- c("vegan", "ape", "multcompView")
missing  <- setdiff(required, rownames(installed.packages()))
if (length(missing) > 0) install.packages(missing)

scripts <- c(
  "01_diversity_Fig5BC.R",           # Figure 5B-C: Chao1, Shannon and tests
  "02_composition_Fig5A.R",          # Figure 5A: relative abundance by class
  "03_NMDS_PERMANOVA_Fig6.R",        # Figure 6A-B: NMDS, PERMANOVA, PERMDISP
  "04_dendrograms_Fig7_FigS1.R",     # Figure 7, Figure S1: host tree, dendrograms
  "05_mantel_phylosymbiosis.R"       # Mantel tests (phylosymbiosis)
)

for (s in scripts) {
  message("\n>>> Running ", s)
  source(file.path("R", s), local = new.env())
}

writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))
message("\nAll done. Session information saved to results/sessionInfo.txt")
