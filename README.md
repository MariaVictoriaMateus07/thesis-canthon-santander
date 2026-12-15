# Morphometrics of *Canthon* (*Glaphyrocanthon*) from Santander, Colombia — analysis code

R code for the analyses of the BSc thesis:

> Mateus Pedrozo, M. V. *Morphological characterisation of morphotypes of the subgenus Canthon (Glaphyrocanthon) (Coleoptera: Scarabaeidae: Scarabaeinae: Deltochilini) from the localities La Bodega and La Belleza (municipality of El Carmen de Chucurí) and Salinas (municipality of Santa Bárbara), Santander, Colombia.* Universidad Industrial de Santander.

The repository contains **code only**. The landmark and measurement data are not included.

## Structure

One script per subsection of the Results, in the order in which they appear in the thesis. The scripts build on each other and must be run in order, in the same R session (`run_all.R` does this).

| Script | Analyses |
|---|---|
| `R/01_data_quality_shape_size.R` | Data import, measurement error (% ME, repeatability), Procrustes ANOVA of bilateral symmetry |
| `R/02_landmark_contribution.R` | Landmark dispersion, leave-one-out information loss, backward elimination (head and protibia) |
| `R/03_pca_head.R` | PCA of head shape (three configurations), allometry of head PC1, PCA of head linear distances |
| `R/04_pca_protibia.R` | PCA of protibial shape and linear distances, protibial centroid size |
| `R/05_upgma_clustering.R` | UPGMA dendrograms, cophenetic correlation, cut selection |
| `R/06_colour_morphs.R` | Colour-morph frequencies among localities (Fisher tests, Cramér's V, adjusted residuals, rarefaction) |
| `R/07_cva_localities.R` | CVA with leave-one-out classification, sensitivity and robustness checks, size-corrected shape, equality of covariance matrices |
| `R/08_elytron_head_covariation.R` | Elytron/head ratio (Welch ANOVA, Games–Howell) and ANCOVA of elytron length |
| `R/09_colour_shape_la_bodega.R` | Shape and centroid size of blue vs green specimens within La Bodega |
| `R/10_genitalia.R` | Summary of dissected males |
| `R/11_supplementary.R` | Supplementary tables and figures |

The scripts were extracted with `knitr::purl()` from the Quarto source of the thesis; the `#|` lines are the chunk options of the original document (labels and captions of the tables and figures).

## Data

The scripts expect the following files, relative to the project root (located with `here::here()`):

```
data/raw/head.tps                 # 25 head landmarks, 119 specimens
data/raw/protibia.tps             # 10 protibial landmarks, left and right sides
data/raw/replicas_head.tps        # repeated digitisations for measurement error
data/raw/replicas_protbia.tps
data/raw/tm_head_distances.csv    # head linear distances
data/raw/tm_elytra_distances.csv  # elytron length
data/metadata/metadatacolors.csv  # specimen ID, code, locality, coordinates, colour morph
data/metadata/elevation.csv       # specimen ID, elevation, collection date
```

The data are available from the author on reasonable request.

## Computational environment

R 4.3.3. Package versions are recorded in `renv.lock`; to install them:

```r
install.packages("renv")
renv::restore()
```

Then, with the data in place:

```r
source("run_all.R")
```
