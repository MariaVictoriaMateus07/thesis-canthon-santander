## -----------------------------------------------------------------------------
#| label: tm-protibia-cor
#| output: false

# Pairwise correlations among the three protibial distances (1-9, 1-7 and 1-10), by side
tm_prot_d <- data.frame(
  totalLen     = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[9, , ])^2)),
  firstToThird = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[7, , ])^2)),
  apexToFirst  = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[10, , ])^2))
)
tm_prot_r <- unlist(lapply(c("l", "r"), function(sd) {
  r <- cor(tm_prot_d[meta_protibia$side == sd, ])
  r[upper.tri(r)]
}))
# The distal width (1-10) is the least correlated distance on both sides
stopifnot(all(sapply(c("l", "r"), function(sd) {
  r <- cor(tm_prot_d[meta_protibia$side == sd, ])
  which.min(colSums(r)) == 3
})))


## -----------------------------------------------------------------------------
#| label: pca-protibia
#| message: false

library(ggplot2)

loc_levels <- c("La Bodega", "La Belleza", "Salinas")
loc_cols   <- c("La Bodega" = "#8C2BE2", "La Belleza" = "#E4572E", "Salinas" = "#2CA02C")
sides      <- c(Left = "l", Right = "r")

# TM variables: distances between landmarks 1-9, 1-7 and 1-10
tm_prot <- data.frame(
  totalLen     = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[9, , ])^2)),
  firstToThird = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[7, , ])^2)),
  apexToFirst  = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[10, , ])^2))
)

var_prot     <- NULL   # % variance of PC1 and PC2
scores_prot  <- NULL   # PC1-PC2 scores for the plots
loading_prot <- data.frame(Landmark = 1:10)   # GM PC1 loading per landmark

for (a in c("GM", "TM")) {
  for (k in names(sides)) {
    keep <- meta_protibia$side == sides[k]

    # GM: separate GPA per side; TM: distances centred and scaled
    if (a == "GM") {
      pca <- gm.prcomp(gpagen(LM_protibia[, , keep], print.progress = FALSE)$coords)
      r   <- pca$rotation[, 1]
      loading_prot[[k]] <- sqrt(r[seq(1, 19, 2)]^2 + r[seq(2, 20, 2)]^2)   # length of (x, y) loading
    } else {
      pca <- prcomp(tm_prot[keep, ], scale. = TRUE)
    }
    v <- unname(100 * pca$sdev^2 / sum(pca$sdev^2))

    var_prot <- rbind(var_prot, data.frame(Analysis = paste(a, k), n = sum(keep),
                                           PC1 = v[1], PC2 = v[2],
                                           "PC1 + PC2" = v[1] + v[2], check.names = FALSE))
    scores_prot <- rbind(scores_prot, data.frame(
      Analysis = a, Panel = sprintf("%s %s\nPC1 %.1f%%, PC2 %.1f%%", a, k, v[1], v[2]),
      PC1 = pca$x[, 1], PC2 = pca$x[, 2],
      Locality = factor(as.character(meta_protibia$locality[keep]), levels = loc_levels),
      Color = factor(meta_protibia$color_group[keep], levels = names(morph_pal))
    ))
  }
}

# Convex hull of each locality in each panel
hulls_prot <- NULL
for (p in unique(scores_prot$Panel)) {
  for (l in loc_levels) {
    d <- scores_prot[scores_prot$Panel == p & scores_prot$Locality == l, ]
    if (nrow(d) >= 3) hulls_prot <- rbind(hulls_prot, d[chull(d$PC1, d$PC2), ])
  }
}


## -----------------------------------------------------------------------------
#| label: tbl-pca-protibia
#| tbl-cap: "Variance explained by the protibial PCAs. Percentage of variance explained by PC1 and PC2 in GM and TM, by side."
kbl_small(var_prot, digits = 1, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-pca-protibia-gm
#| fig-cap: "PCA of protibial shape (GM). Left and right protibiae; points are coloured by colour morph and hulls by locality."
#| fig-width: 6.5
#| fig-height: 3.5
p_pca_prot <- ggplot(subset(scores_prot, Analysis == "GM"), aes(PC1, PC2)) +
  geom_polygon(data = subset(hulls_prot, Analysis == "GM"),
               aes(fill = Locality, group = Locality), alpha = 0.15) +
  stat_ellipse(aes(group = Locality), level = 0.68, colour = "grey40", linewidth = 0.4) +
  geom_point(aes(colour = Color), size = 1.8) +
  scale_colour_manual(values = morph_pal, labels = morph_lab, name = "Colour morph", drop = FALSE) +
  scale_fill_manual(values = loc_cols, name = "Locality") +
  facet_wrap(~ Panel, ncol = 3) +
  coord_equal() +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", panel.grid.minor = element_blank())
p_pca_prot

