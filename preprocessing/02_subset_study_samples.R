# =============================================================================
# 02. Selection of the samples used in this study
# -----------------------------------------------------------------------------
# From the OTU table of the whole sequencing dataset (01_sequence_processing.R),
# keep the samples analysed in this study:
#   - subcuticular bacteria (type "subcuticle") of Ophioderma longicauda,
#     Marthasterias glacialis, Arbacia lixula and Holothuria tubulosa (n = 50)
#   - seawater ("agua", n = 16) and sediment ("sedimento", n = 16) controls
# OTUs absent from all of these samples are dropped (this does not change any
# downstream result).
#
# Inputs (whole dataset, not included in this repository):
#   OTU_table.txt     OTU table (column "otunames" + one column per sample)
#   orden.xlsx        sample metadata
#   OTU_Taxonomy.xlsx SILVA taxonomy of each OTU plus Curated_class, the class
#                     label used in Figure 5A
# Outputs (included in data/):
#   otu_table_study.tsv, sample_metadata.tsv, otu_taxonomy_study.tsv
# =============================================================================

library(readxl)

input_dir <- file.path("preprocessing", "full_dataset")
out_dir   <- "data"

all_otus <- read.table(file.path(input_dir, "OTU_table.txt"), header = TRUE,
                       row.names = 1, sep = "")
rownames(all_otus) <- all_otus$otunames
all_otus$otunames  <- NULL

metadata <- as.data.frame(read_excel(file.path(input_dir, "orden.xlsx")))
taxonomy <- as.data.frame(read_excel(file.path(input_dir, "OTU_Taxonomy.xlsx")))

species <- c("Ophioderma_longicauda", "Marthasterias_glacialis",
             "Arbacia_lixula", "Holothuria_tubulosa")

study <- subset(metadata, (type == "subcuticle" & sp %in% species) |
                          type %in% c("agua", "sedimento"))
study <- study[, c("code", "sample", "sp", "type", "site", "site_loc", "ind")]
stopifnot(nrow(study) == 82, all(study$code %in% colnames(all_otus)))

otu_study <- all_otus[, colnames(all_otus) %in% study$code]
otu_study <- otu_study[rowSums(otu_study) > 0, ]
tax_study <- taxonomy[taxonomy$otu %in% rownames(otu_study), ]

write.table(data.frame(otu = rownames(otu_study), otu_study, check.names = FALSE),
            file.path(out_dir, "otu_table_study.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(study, file.path(out_dir, "sample_metadata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tax_study, file.path(out_dir, "otu_taxonomy_study.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
