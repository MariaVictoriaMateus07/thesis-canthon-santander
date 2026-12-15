## -----------------------------------------------------------------------------
#| label: data-load
#| echo: false
#| output: false

# Table format used throughout: booktabs LaTeX table in a small font, shrunk only if wider than the page
# Colour-morph palette for all figures (distinct hues, shown in a legend)
morph_pal <- c(blue = "#011C6B", green = "#1A7F37", brown = "#8B4513", copper = "#D4A017")
morph_lab <- c(blue = "Blue", green = "Green", brown = "Brown", copper = "Coppery green")

# P values for display: "<0.001" or three decimals (NA stays empty)
fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# Three significant digits, for sums of squares and mean squares of very different magnitude
fmt_sig <- function(x) ifelse(is.na(x), NA, formatC(x, digits = 3, format = "g"))

kbl_small <- function(x, ..., font_size = 9) {
  knitr::kable(x, format = "latex", booktabs = TRUE, linesep = "", ...) |>
    kableExtra::kable_styling(font_size = font_size, latex_options = c("hold_position", "scale_down"))
}

library(geomorph)
library(stringr)
library(here)

### Read TPS landmark arrays
tps_head_replicates_file     <- here::here("data", "raw", "replicas_head.tps")
tps_protibia_replicates_file <- here::here("data", "raw", "replicas_protbia.tps")

LM_head     <- geomorph::readland.tps(here::here("data", "raw", "head.tps"), specID = "ID")
LM_protibia <- geomorph::readland.tps(here::here("data", "raw", "protibia.tps"), specID = "ID")

### Replicated digitisations (measurement error)
LM_head_rep <- readland.tps(tps_head_replicates_file, specID = "ID", warnmsg = FALSE)
LM_prot_rep <- readland.tps(tps_protibia_replicates_file, specID = "ID", warnmsg = FALSE)

### Protibiae with missing landmarks, then estimate them separately by side
missing_prot <- apply(is.na(LM_protibia[, 1, ]), 2, sum)
missing_prot <- missing_prot[missing_prot > 0]   # landmarks missing per protibia
stopifnot(sum(is.na(LM_head)) == 0)

left <- grepl("_l$", dimnames(LM_protibia)[[3]])
LM_protibia[, , left]  <- geomorph::estimate.missing(LM_protibia[, , left],  method = "TPS")
LM_protibia[, , !left] <- geomorph::estimate.missing(LM_protibia[, , !left], method = "TPS")

### Reflect right protibiae once, before any GPA, so both sides share the same orientation
LM_protibia[, 2, !left] <- -LM_protibia[, 2, !left]

### Metadata aligned to TPS order
meta_colors <- readr::read_csv(here::here("data", "metadata", "metadatacolors.csv"),
                               show_col_types = FALSE)
meta_colors$locality    <- factor(meta_colors$locality)
meta_colors$color_group <- factor(meta_colors$color_group)

meta_head <- meta_colors[match(dimnames(LM_head)[[3]], meta_colors$ID), ]
meta_head$ID_TPS <- meta_head$ID_base <- dimnames(LM_head)[[3]]

meta_protibia <- meta_colors[match(sub("_[lr]$", "", dimnames(LM_protibia)[[3]]), meta_colors$ID), ]
meta_protibia$ID_TPS  <- dimnames(LM_protibia)[[3]]
meta_protibia$ID_base <- sub("_[lr]$", "", meta_protibia$ID_TPS)
meta_protibia$side    <- factor(sub("^.*_", "", meta_protibia$ID_TPS), levels = c("l", "r"))

stopifnot(!anyNA(meta_head$ID), !anyNA(meta_protibia$ID))


## -----------------------------------------------------------------------------
#| label: tbl-measurement-error
#| tbl-cap: "Measurement error. Mean squares among and within units (Procrustes ANOVA) from three digitisations of each replicated unit, percentage of measurement error (% ME) and repeatability (R)."
#| message: false

# Head
ids_head    <- str_match(dimnames(LM_head_rep)[[3]], "^(.+)_([0-9]+)$")

gpa_head_rep <- gpagen(LM_head_rep, print.progress = FALSE)
gdf_head <- geomorph.data.frame(coords = gpa_head_rep$coords,
                                unit   = factor(ids_head[, 2]))
aov_head <- anova(procD.lm(coords ~ unit, data = gdf_head,
                           iter = 999, print.progress = FALSE))

# Protibia
ids_prot    <- str_match(dimnames(LM_prot_rep)[[3]], "^(.+)_([lr])_([0-9]+)$")

# Reflect right protibiae
right_rep <- ids_prot[, 3] == "r"
LM_prot_rep[, 1, right_rep] <- -LM_prot_rep[, 1, right_rep]

gpa_prot_rep <- gpagen(LM_prot_rep, print.progress = FALSE)
gdf_prot <- geomorph.data.frame(coords = gpa_prot_rep$coords,
                                unit   = factor(paste(ids_prot[, 2], ids_prot[, 3])))
aov_prot <- anova(procD.lm(coords ~ unit, data = gdf_prot,
                           iter = 999, print.progress = FALSE))

# ME table
MS_head <- aov_head$table$MS
MS_prot <- aov_prot$table$MS
r_head  <- length(unique(ids_head[, 3]))
r_prot  <- length(unique(ids_prot[, 4]))

var_head <- (MS_head[1] - MS_head[2]) / r_head
var_prot <- (MS_prot[1] - MS_prot[2]) / r_prot

table_ME <- data.frame(
  Structure  = c("Head", "Protibia"),
  Units      = c(nlevels(gdf_head$unit), nlevels(gdf_prot$unit)),
  Replicates = c(r_head, r_prot),
  MS_among   = c(MS_head[1], MS_prot[1]),
  MS_within  = c(MS_head[2], MS_prot[2]),
  Pct_ME     = 100 * c(MS_head[2] / (var_head + MS_head[2]),
                       MS_prot[2] / (var_prot + MS_prot[2]))
)
table_ME$Repeatability <- 1 - table_ME$Pct_ME / 100

# Head: measurement error of each landmark (% of its x + y variance among replicates)
unit_head <- ids_head[, 2]
me_landmark_head <- sapply(seq_len(dim(gpa_head_rep$coords)[1]), function(l) {
  X <- t(gpa_head_rep$coords[l, , ])
  within <- sum(sapply(unique(unit_head), function(u) {
    Y <- X[unit_head == u, , drop = FALSE]
    sum(sweep(Y, 2, colMeans(Y))^2)
  }))
  100 * within / sum(sweep(X, 2, colMeans(X))^2)
})
names(me_landmark_head) <- seq_along(me_landmark_head)

table_ME_show <- table_ME
table_ME_show$MS_among  <- 1e4 * table_ME_show$MS_among
table_ME_show$MS_within <- 1e4 * table_ME_show$MS_within
kbl_small(table_ME_show, digits = c(0, 0, 0, 2, 2, 1, 3), row.names = FALSE, escape = FALSE,
          col.names = c("Structure", "Units", "Replicates", "MS among ($\\times 10^{-4}$)",
                        "MS within ($\\times 10^{-4}$)", "\\% ME", "\\textit{R}"))


## -----------------------------------------------------------------------------
#| label: symmetry
#| message: false

library(geomorph)

# Head: object symmetry (landmark 24 is on the midline)
LMpairs_head <- matrix(c(23, 25,  22, 1,  21, 2,  19, 3,  18, 5,  17, 6,
                         13, 10,  20, 4,  12, 9,  14, 11, 15, 8,  16, 7),
                       ncol = 2, byrow = TRUE)

sym_head <- bilat.symmetry(A = LM_head, ind = meta_head$ID_base,
                           object.sym = TRUE, land.pairs = LMpairs_head,
                           iter = 9999, print.progress = FALSE)

# Symmetric component of head shape, in the same specimen order as meta_head
symm_head <- sym_head$symm.shape[, , match(meta_head$ID_base, dimnames(sym_head$symm.shape)[[3]])]
stopifnot(identical(dimnames(symm_head)[[3]], meta_head$ID_base))

# Does directional asymmetry of the head differ among localities? (asymmetric component ~ locality)
asymm_head <- sym_head$asymm.shape[, , match(meta_head$ID_base, dimnames(sym_head$asymm.shape)[[3]])]
da_loc <- anova(RRPP::lm.rrpp(X ~ loc, iter = 999, print.progress = FALSE,
                data = RRPP::rrpp.data.frame(X = two.d.array(asymm_head), loc = meta_head$locality)))$table

# Separate GPA for PCA and plots
gpa_head    <- gpagen(LM_head, print.progress = FALSE)
coords_head <- gpa_head$coords
Csize_head  <- gpa_head$Csize

# Protibia: matching symmetry
paired <- duplicated(meta_protibia$ID_base) | duplicated(meta_protibia$ID_base, fromLast = TRUE)
meta_protibia_complete <- droplevels(meta_protibia[paired, ])
LM_protibia_complete   <- LM_protibia[, , paired]   # right protibiae already reflected in data-load

sym_protibia_complete <- bilat.symmetry(A = LM_protibia_complete,
                                        ind = meta_protibia_complete$ID_base,
                                        side = meta_protibia_complete$side,
                                        object.sym = FALSE,
                                        iter = 9999, print.progress = FALSE)

# Procrustes ANOVA table
table_sym <- rbind(
  data.frame(Structure = "Head", Component = "Shape",
             Source = rownames(sym_head$shape.anova), sym_head$shape.anova, check.names = FALSE),
  data.frame(Structure = "Protibia", Component = "Shape",
             Source = rownames(sym_protibia_complete$shape.anova), sym_protibia_complete$shape.anova, check.names = FALSE),
  data.frame(Structure = "Protibia", Component = "Centroid size",
             Source = rownames(sym_protibia_complete$size.anova), sym_protibia_complete$size.anova, check.names = FALSE)
)

terms <- c(ind = "Individual", side = "Side (DA)", "ind:side" = "Individual × side (FA + ME)")
table_sym <- table_sym[table_sym$Source %in% names(terms), ]
table_sym$Source <- unname(terms[table_sym$Source])
names(table_sym)[names(table_sym) == "Pr(>F)"] <- "p"
table_sym$p  <- fmt_p(table_sym$p)
table_sym$SS <- fmt_sig(table_sym$SS)
table_sym$MS <- fmt_sig(table_sym$MS)
rownames(table_sym) <- NULL



## -----------------------------------------------------------------------------
#| label: tbl-procrustes-anova
#| tbl-cap: "Procrustes ANOVA of bilateral symmetry for head shape, protibial shape and protibial centroid size. Individual × side includes fluctuating asymmetry and measurement error (FA + ME); as the error term of models without replicates, it has no F, Z or P."

options(knitr.kable.NA = "")
knitr::kable(table_sym, format = "latex", booktabs = TRUE, linesep = "",
             digits = c(0, 0, 0, 0, 0, 0, 3, 3, 3, 0), row.names = FALSE,
             col.names = c("Structure", "Component", "Source", "df", "SS", "MS", "R²", "F", "Z", "P")) |>
  kableExtra::kable_styling(font_size = 9, latex_options = "hold_position")

