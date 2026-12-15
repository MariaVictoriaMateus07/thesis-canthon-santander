## -----------------------------------------------------------------------------
#| label: pca-head-allometry
#| output: false

# Allometry of head PC1 (GM): correlation with log centroid size of each configuration
# (|r|, because the sign of a PC is arbitrary), and PC1 z-scores of g2-g6 and of the other
# specimens with heads as small as or smaller than the largest g2-g6 head
g26      <- meta_head$code %in% c("g2", "g3", "g4", "g5", "g6")
pc1_allo <- NULL
for (k in names(confs)) {
  pc1   <- gm.prcomp(coords_head[confs[[k]], , ])$x[, 1]
  lcs_k <- log(gpagen(LM_head[confs[[k]], , ], print.progress = FALSE)$Csize)
  z1    <- as.vector(scale(pc1))
  small <- !g26 & lcs_k <= max(lcs_k[g26])
  pc1_allo <- rbind(pc1_allo, data.frame(
    conf = k, r_all = abs(cor(pc1, lcs_k)), r_wo = abs(cor(pc1[!g26], lcs_k[!g26])),
    p_wo = cor.test(pc1[!g26], lcs_k[!g26])$p.value,
    z_g26_min = min(z1[g26]), z_g26_max = max(z1[g26]),
    n_small = sum(small), z_small_min = min(z1[small]), z_small_max = max(z1[small])))
}


## -----------------------------------------------------------------------------
#| label: pca-head
#| message: false

library(ggplot2)

loc_levels <- c("La Bodega", "La Belleza", "Salinas")
loc_cols   <- c("La Bodega" = "#8C2BE2", "La Belleza" = "#E4572E", "Salinas" = "#2CA02C")

var_head    <- NULL   # % variance of PC1 and PC2
scores_head <- NULL   # PC1-PC2 scores for the plots
load_head   <- matrix(NA, 25, 3, dimnames = list(1:25, names(confs)))

# 1. GM head: three configurations
for (k in names(confs)) {
  pca <- gm.prcomp(coords_head[confs[[k]], , ])
  v   <- unname(100 * pca$sdev^2 / sum(pca$sdev^2))

  var_head <- rbind(var_head, data.frame(Analysis = paste("GM", k), PC1 = v[1], PC2 = v[2],
                                         "PC1 + PC2" = v[1] + v[2], check.names = FALSE))
  scores_head <- rbind(scores_head, data.frame(
    Analysis = "GM", Panel = sprintf("GM %s\nPC1 %.1f%%, PC2 %.1f%%", k, v[1], v[2]),
    ID = meta_head$code, PC1 = pca$x[, 1], PC2 = pca$x[, 2],
    Locality = factor(as.character(meta_head$locality), levels = loc_levels),
    Color = factor(meta_head$color_group, levels = names(morph_pal))
  ))

  # PC1 loading of each landmark (rotation rows are x1, y1, x2, y2, ...)
  L <- matrix(pca$rotation[, 1], ncol = 2, byrow = TRUE)
  load_head[confs[[k]], k] <- sqrt(rowSums(L^2))
}

# 2. TM head: measured distances
tm_head <- read.csv(here::here("data", "raw", "tm_head_distances.csv"))
tm_head <- tm_head[match(meta_head$ID, tm_head$ID), ]
stopifnot(!anyNA(tm_head$ID))

pca_tm <- prcomp(tm_head[, -1], scale. = TRUE)
v      <- unname(100 * pca_tm$sdev^2 / sum(pca_tm$sdev^2))

var_head <- rbind(var_head, data.frame(Analysis = "TM", PC1 = v[1], PC2 = v[2],
                                       "PC1 + PC2" = v[1] + v[2], check.names = FALSE))
scores_head <- rbind(scores_head, data.frame(
  Analysis = "TM", Panel = sprintf("TM\nPC1 %.1f%%, PC2 %.1f%%", v[1], v[2]),
  ID = meta_head$code, PC1 = pca_tm$x[, 1], PC2 = pca_tm$x[, 2],
  Locality = factor(as.character(meta_head$locality), levels = loc_levels),
  Color = factor(meta_head$color_group, levels = names(morph_pal))
))

# Convex hull of each locality in each panel
hulls_head <- NULL
for (p in unique(scores_head$Panel)) {
  for (l in loc_levels) {
    d <- scores_head[scores_head$Panel == p & scores_head$Locality == l, ]
    if (nrow(d) >= 3) hulls_head <- rbind(hulls_head, d[chull(d$PC1, d$PC2), ])
  }
}

# TM distance names for the tables
tm_names <- sub("Head_(h[0-9]+)_(h[0-9]+)", "\\1–\\2", names(tm_head)[-1])


## -----------------------------------------------------------------------------
#| label: tbl-pca-head-1
#| tbl-cap: "Variance explained by the head PCAs. Percentage of variance explained by PC1 and PC2 in each GM configuration and in TM."
kbl_small(var_head, digits = 1, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-pca-head-1
#| fig-cap: "PCA of head shape (GM) in the three landmark configurations. Points are coloured by colour morph and hulls by locality; grey lines are 68% ellipses for each locality. Open circles and labels mark the five dissected males with a recovered aedeagus, and the label g2-g6 marks the five La Bodega specimens with a distinct head shape.`\\joinnextfloat`{=latex}"
#| fig-width: 6.5
#| fig-height: 3.5
ggplot(subset(scores_head, Analysis == "GM"), aes(PC1, PC2)) +
  geom_polygon(data = subset(hulls_head, Analysis == "GM"),
               aes(fill = Locality, group = Locality), alpha = 0.15) +
  stat_ellipse(aes(group = Locality), level = 0.68, colour = "grey40", linewidth = 0.4) +
  geom_point(aes(colour = Color), size = 1.8) +
  # Dissected males with a recovered aedeagus
  geom_point(data = subset(scores_head, Analysis == "GM" & ID %in% c("b21", "g38", "g39", "g58", "c9")),
             shape = 21, size = 3.2, stroke = 0.8, colour = "black", fill = NA) +
  ggrepel::geom_text_repel(data = subset(scores_head, Analysis == "GM" & ID %in% c("b21", "g38", "g39", "g58", "c9")),
                           aes(label = ID), size = 2.3, min.segment.length = 0, box.padding = 0.4, seed = 1) +
  # g2-g6: one label at the centre of the group in each panel
  ggrepel::geom_text_repel(data = aggregate(cbind(PC1, PC2) ~ Panel, FUN = mean,
                                            data = subset(scores_head, Analysis == "GM" & ID %in% paste0("g", 2:6))),
                           aes(label = "g2-g6"), size = 2.3, fontface = "bold", nudge_y = 0.012,
                           min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = morph_pal, labels = morph_lab, name = "Colour morph", drop = FALSE) +
  scale_fill_manual(values = loc_cols, name = "Locality") +
  facet_wrap(~ Panel, ncol = 3) +
  coord_equal() +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", panel.grid.minor = element_blank())

