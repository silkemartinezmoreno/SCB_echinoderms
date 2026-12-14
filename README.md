# Subcuticular bacteria in echinoderms

Code and data to reproduce the analyses of:

> Martínez-Moreno S, Sepúlveda MR, Ferrera I, Reche I.
> *Host identity drives spatial distribution and composition of subcuticular
> bacteria in echinoderms.*


Raw 16S rRNA gene sequences are available at NCBI under BioProject
[PRJNA1454003](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1454003).

The 82 samples of this study are a subset of that BioProject. Their Sequence
Read Archive (SRA) accession numbers are:

<details>
<summary>Show the 82 SRA accession numbers</summary>

SRR38118411; SRR38118646; SRR38118463; SRR38118511; SRR38118603; SRR38118622;
SRR38118591; SRR38118589; SRR38118587; SRR38118479; SRR38118645; SRR38118555;
SRR38118410; SRR38118408; SRR38118406; SRR38118585; SRR38118467; SRR38118638;
SRR38118461; SRR38118506; SRR38118399; SRR38118397; SRR38118610; SRR38118478;
SRR38118655; SRR38118633; SRR38118365; SRR38118363; SRR38118360; SRR38118557;
SRR38118483; SRR38118481; SRR38118657; SRR38118654; SRR38118652; SRR38118634;
SRR38118631; SRR38118629; SRR38118545; SRR38118543; SRR38118541; SRR38118530;
SRR38118527; SRR38118525; SRR38118436; SRR38118434; SRR38118432; SRR38118417;
SRR38118415; SRR38118413; SRR38118668; SRR38118379; SRR38118374; SRR38118575;
SRR38118570; SRR38118566; SRR38118665; SRR38118637; SRR38118548; SRR38118535;
SRR38118452; SRR38118446; SRR38118427; SRR38118396; SRR38118596; SRR38118382;
SRR38118667; SRR38118378; SRR38118373; SRR38118571; SRR38118567; SRR38118664;
SRR38118636; SRR38118547; SRR38118454; SRR38118445; SRR38118503; SRR38118495;
SRR38118488; SRR38118426; SRR38118597; SRR38118395

</details>

## Quick start

Requires R (≥ 4.2).

1. Download the repository (on GitHub: **Code > Download ZIP**) and unzip it.
2. Open `SCB_echinoderms.Rproj` in RStudio, or set the working directory to the
   repository folder.
3. Run:

```r
source("run_all.R")
```

or, from a terminal:

```bash
Rscript run_all.R
```

Missing CRAN packages (`vegan`, `ape`, `multcompView`) are installed
automatically. The scripts write to `results/` the data and statistics behind
each figure (tables, ordination scores, dissimilarity matrices and trees). The
figures themselves are not drawn. The R session information is saved to
`results/sessionInfo.txt`.

The outputs reported in the manuscript are already included in `results/`;
running the code overwrites them. They were obtained with R 4.2.2 and
vegan 2.7-3.

## Repository structure

```
run_all.R                         Runs every analysis script in order
R/
  00_setup.R                      Packages, paths, data loading, helper functions
  01_diversity_Fig5BC.R           Chao1 and Shannon; ANOVA/Tukey, Kruskal-Wallis/Wilcoxon
  02_composition_Fig5A.R          Relative abundance by bacterial class
  03_NMDS_PERMANOVA_Fig6.R        NMDS, PERMANOVA, PERMDISP (all SCB and core SCB)
  04_dendrograms_Fig7_FigS1.R     Host phylogeny and Bray-Curtis dendrograms
  05_mantel_phylosymbiosis.R      Mantel tests, host phylogeny vs SCB dissimilarity
data/
  otu_table_study.tsv             OTU counts (OTUs x 82 samples), rarefied
  sample_metadata.tsv             Sample information
  otu_taxonomy_study.tsv          SILVA 138.1 taxonomy of each OTU
  host_tree_timetree.nwk          Echinoderm phylogeny from TimeTree 5
preprocessing/                    Not run by run_all.R (see below)
  01_sequence_processing.R        DADA2 -> rarefaction -> 97 % OTUs (DECIPHER)
  02_subset_study_samples.R       Selection of the samples of this study
results/                          Output of run_all.R
```

## Results by figure

| Manuscript item | Script | Files in `results/` |
|---|---|---|
| Figure 5A | `02_composition_Fig5A.R` | `Fig5A_relative_abundance_by_class.tsv` |
| Figure 5B-C | `01_diversity_Fig5BC.R` | `Fig5BC_alpha_diversity.tsv`, `Fig5BC_letters.tsv`, `Fig5BC_alpha_diversity_stats.txt` |
| Figure 6A-B, PERMANOVA, PERMDISP | `03_NMDS_PERMANOVA_Fig6.R` | `Fig6A_NMDS_scores_all_SCB.tsv`, `Fig6B_NMDS_scores_core_SCB.tsv`, `Fig6_beta_diversity_stats_*.txt` |
| Figure 7 | `04_dendrograms_Fig7_FigS1.R` | `Fig7_host_tree.nwk`, `Fig7_core_SCB_dendrogram.nwk`, `Fig7_core_SCB_braycurtis.tsv`, `Fig7_FigS1_samples.tsv` |
| Figure S1 | `04_dendrograms_Fig7_FigS1.R` | `FigS1_all_SCB_dendrogram.nwk`, `FigS1_all_SCB_braycurtis.tsv`, `Fig7_FigS1_samples.tsv` |
| Mantel tests | `05_mantel_phylosymbiosis.R` | `mantel_phylosymbiosis.txt` |

Figures 1–4 are microscopy images (H&E and CARD-FISH) and are not produced by code.

## Data

**Samples (`sample_metadata.tsv`).** 82 samples: subcuticular bacteria
(`type = subcuticle`) of *Ophioderma longicauda*, *Marthasterias glacialis*,
*Arbacia lixula* and *Holothuria tubulosa* (n = 50), and seawater (`agua`, n = 16)
and sediment (`sedimento`, n = 16) controls. `site` is the sampling site
(10 sites) used in PERMANOVA and PERMDISP. `site_loc` is the sampling region
(Granada, Málaga, Ceuta, Chafarinas Islands, Canary Islands).

**OTU table (`otu_table_study.tsv`).** Reads were processed with DADA2.
Archaea, mitochondria and chloroplasts were removed, and the table was rarefied
to 43,100 reads (mean of 100 rarefactions with `vegan::rrarefy`, rounded).
ASVs were then clustered into 97 % OTUs with DECIPHER. Because of rounding,
samples contain 43,001–43,167 reads.

**Taxonomy (`otu_taxonomy_study.tsv`).** SILVA 138.1. The column `Curated_class`
holds the class label used in Figure 5A: the most abundant bacterial classes,
the unclassified OTUs OTU193 and OTU35301, and `Others` for everything else.

**Host phylogeny (`host_tree_timetree.nwk`).** Time-calibrated phylogeny of all
echinoderm species available in TimeTree 5, pruned in the scripts to the four
study species.

## Preprocessing

The scripts in `preprocessing/` document how `data/` was produced. They are
**not** run by `run_all.R`.

1. `01_sequence_processing.R` was run on a larger 16S dataset of echinoderm
   and environmental samples. Rarefaction and OTU clustering were done on that
   whole dataset. To rerun it, download the raw reads from PRJNA1454003 and the
   SILVA 138.1 training set.
2. `02_subset_study_samples.R` keeps the 82 samples of this study and drops
   OTUs absent from all of them. OTU names (e.g. OTU193) are therefore the same
   as in the whole dataset.



## License

Code: MIT License (`LICENSE`). Data and results: CC BY 4.0 (`LICENSE-DATA.md`).
The host phylogeny comes from TimeTree 5 and is not covered by these licenses.

## Contact

Silke Martínez-Moreno (silke@ugr.es, silkemartinezmoreno@gmail.com)
