## -----------------------------------------------------------------------------
#| include: false
# In the supplement, keep each table and figure under its own heading (no floating)
kbl_small <- function(x, ..., font_size = 9) {
  knitr::kable(x, format = "latex", booktabs = TRUE, linesep = "", ...) |>
    kableExtra::kable_styling(font_size = font_size, latex_options = c("HOLD_position", "scale_down"))
}
knitr::opts_chunk$set(fig.pos = "H")


## -----------------------------------------------------------------------------
#| label: tbl-symmetry-replicates
#| tbl-pos: "H"
#| tbl-cap: "Procrustes ANOVA of head bilateral symmetry in the replicated subset. Twelve specimens digitised three times; individual × side is tested against digitising error."

# Head: FA tested against measurement error (replicated subset)
sym_head_rep <- bilat.symmetry(A = LM_head_rep, ind = ids_head[, 2], replicate = ids_head[, 3],
                               object.sym = TRUE, land.pairs = LMpairs_head,
                               iter = 9999, print.progress = FALSE)

table_sym_rep <- data.frame(Source = c("Individual", "Side (DA)", "Individual × side (FA)", "Measurement error"),
                            sym_head_rep$shape.anova[1:4, ], check.names = FALSE)
table_sym_rep$SS <- fmt_sig(table_sym_rep$SS)
table_sym_rep$MS <- fmt_sig(table_sym_rep$MS)
table_sym_rep$`Pr(>F)` <- fmt_p(table_sym_rep$`Pr(>F)`)
kbl_small(table_sym_rep, digits = c(0, 0, 0, 0, 3, 2, 2, 0), row.names = FALSE,
          col.names = c("Source", "df", "SS", "MS", "R²", "F", "Z", "P"))


## -----------------------------------------------------------------------------
#| label: fig-head-symmetry
#| fig-cap: "Head bilateral symmetry. Thin-plate spline warp grids of the directional and fluctuating asymmetry components of head shape."
#| fig-width: 6.5
#| fig-height: 6.5
plot(sym_head, warpgrids = TRUE)


## -----------------------------------------------------------------------------
#| label: tbl-head-dispersion
#| tbl-cap: "Head landmark dispersion and measurement error. Dispersion (variance of x plus variance of y, multiplied by 100,000) in each configuration, and measurement error of each landmark (% ME: percentage of its x plus y variance due to differences among the three digitisations of the replicated subset). Landmarks are ordered from the highest to the lowest % ME."
stopifnot(length(me_landmark_head) == 25)
tab_me <- data.frame(Landmark = 1:25, disp_head * 1e5, "% ME" = me_landmark_head, check.names = FALSE)
tab_me <- tab_me[order(-tab_me[["% ME"]]), ]   # landmarks ordered by measurement error, highest first
kbl_small(tab_me, digits = c(0, 2, 2, 2, 1), row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-head-loo
#| tbl-cap: "Leave-one-out information loss of the head landmarks. Information loss (1 − r, ‰) for each landmark and configuration. Landmarks are ordered from the highest to the lowest information loss in configuration 3, which includes all 25 landmarks."
ord_loo <- order(-loss_head[, "Conf3"])   # landmarks ordered by contribution (configuration 3)
kbl_small(data.frame(Landmark = 1:25, loss_head * 1000)[ord_loo, ], digits = 1, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-head-loo
#| fig-cap: "Leave-one-out information loss of the head landmarks. Information loss (1 − r, ‰) for each landmark and configuration, with landmarks ordered from the highest to the lowest information loss in configuration 3."
#| fig-width: 6.5
#| fig-height: 2.6
loo_long <- na.omit(as.data.frame(as.table(loss_head)))
loo_long$Var1 <- factor(loo_long$Var1, levels = rownames(loss_head)[order(-loss_head[, "Conf3"])])

ggplot(loo_long, aes(Var1, Freq * 1000, fill = Var2)) +
  geom_col(position = position_dodge(preserve = "single"), width = 0.85) +
  scale_fill_manual(values = c("grey20", "grey50", "grey75"), name = "Configuration") +
  labs(x = "Dropped landmark", y = "Information loss, (1 - r) × 1000") +
  theme_classic(base_size = 9) +
  theme(legend.position = "top", legend.key.size = unit(3, "mm"))


## -----------------------------------------------------------------------------
#| label: tbl-head-backward
#| tbl-cap: "Backward elimination on head configuration 3. Landmark removed at each step and similarity to the full configuration."
kbl_small(table_bk, digits = 3, row.names = FALSE,
          col.names = c("Landmarks", "Removed", "r (distances)", "r (mean shape)", "Composite"))


## -----------------------------------------------------------------------------
#| label: tbl-backward-cva
#| tbl-cap: "Locality classification during the backward elimination. Leave-one-out classification among localities at each step of the backward elimination on head configuration 3 (number of correctly classified specimens per locality)."

g_bk <- factor(meta_head$locality, levels = c("La Bodega", "La Belleza", "Salinas"))
table_bk_cva <- NULL

for (n in table_bk$Landmarks) {
  lms <- setdiff(1:25, table_bk$Removed[table_bk$Landmarks >= n])
  pca <- prcomp(two.d.array(coords_head[lms, , ]))
  v   <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  Z   <- pca$x[, 1:which(v >= 0.95)[1], drop = FALSE]

  tab <- table(g_bk, MASS::lda(Z, g_bk, CV = TRUE)$class)
  po  <- sum(diag(tab)) / sum(tab)
  pe  <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2

  table_bk_cva <- rbind(table_bk_cva, data.frame(
    Landmarks = n, "Accuracy (%)" = 100 * po, "κ" = (po - pe) / (1 - pe),
    "La Bodega" = tab[1, 1], "La Belleza" = tab[2, 2], Salinas = tab[3, 3],
    check.names = FALSE))
}

kbl_small(table_bk_cva, digits = c(0, 1, 2, 0, 0, 0), row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-protibia-dispersion
#| tbl-cap: "Protibial landmark dispersion. Variance of x plus variance of y, multiplied by 10,000, by side. Landmarks are ordered from the highest to the lowest mean dispersion of the two sides."
kbl_small(data.frame(Landmark = 1:10, disp_prot * 1e4)[order(-rowMeans(disp_prot)), ], digits = 2, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-protibia-dispersion
#| fig-cap: "Protibial landmark dispersion. Relative dispersion of the protibial landmarks on the mean shape of each side."
#| fig-width: 6.5
#| fig-height: 3
p_disp %+% subset(disp_long, startsWith(Panel, "Protibia"))


## -----------------------------------------------------------------------------
#| label: tbl-pca-head-2
#| tbl-cap: "PC1 loadings of the head landmarks (GM). Length of the x, y loading vector of each landmark in each configuration; empty cells are landmarks not included in that configuration."
options(knitr.kable.NA = "")
kbl_small(data.frame(Landmark = 1:25, load_head), digits = 3, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-pca-head-tm-loadings
#| tbl-cap: "Loadings of the head TM PCA. Loadings of the four distances on PC1 and PC2, and correlation of each distance with the mean of the four distances."
kbl_small(data.frame(Distance = tm_names,
                        PC1 = pca_tm$rotation[, 1], PC2 = pca_tm$rotation[, 2],
                        "r with mean distance" = cor(tm_head[, -1], rowMeans(tm_head[, -1]))[, 1],
                        check.names = FALSE),
             digits = 2, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-pca-head-tm-cor
#| tbl-cap: "Correlations among the head distances. Pearson correlations among the four head distances used in the TM PCA."
cor_tm <- cor(tm_head[, -1])
dimnames(cor_tm) <- list(tm_names, tm_names)
kbl_small(cor_tm, digits = 2)


## -----------------------------------------------------------------------------
#| label: fig-pca-head-2
#| fig-cap: "PCA of head linear distances (TM). Points are coloured by colour morph and hulls by locality."
#| fig-width: 4
#| fig-height: 3.5
ggplot(subset(scores_head, Analysis == "TM"), aes(PC1, PC2)) +
  geom_polygon(data = subset(hulls_head, Analysis == "TM"),
               aes(fill = Locality, group = Locality), alpha = 0.15) +
  stat_ellipse(aes(group = Locality), level = 0.68, colour = "grey40", linewidth = 0.4) +
  geom_point(aes(colour = Color), size = 1.8) +
  scale_colour_manual(values = morph_pal, labels = morph_lab, name = "Colour morph", drop = FALSE) +
  scale_fill_manual(values = loc_cols, name = "Locality") +
  facet_wrap(~ Panel, ncol = 3) +
  coord_equal() +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-pca-protibia-loadings
#| tbl-cap: "PC1 loadings of the protibial landmarks (GM). Length of the x, y loading vector of each landmark, by side."
kbl_small(loading_prot, digits = 2, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-pca-protibia-tm
#| fig-cap: "PCA of protibial linear distances (TM). Left and right protibiae; points are coloured by colour morph and hulls by locality."
#| fig-width: 6.5
#| fig-height: 3.5
ggplot(subset(scores_prot, Analysis == "TM"), aes(PC1, PC2)) +
  geom_polygon(data = subset(hulls_prot, Analysis == "TM"),
               aes(fill = Locality, group = Locality), alpha = 0.15) +
  stat_ellipse(aes(group = Locality), level = 0.68, colour = "grey40", linewidth = 0.4) +
  geom_point(aes(colour = Color), size = 1.8) +
  scale_colour_manual(values = morph_pal, labels = morph_lab, name = "Colour morph", drop = FALSE) +
  scale_fill_manual(values = loc_cols, name = "Locality") +
  facet_wrap(~ Panel, ncol = 3) +
  coord_equal() +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-protibia-size
#| tbl-cap: "Protibial centroid size by locality and side. Median (mm) per locality and Kruskal–Wallis test, with effect size ε² = (H − k + 1) / (n − k)."

cs_prot  <- gpagen(LM_protibia, print.progress = FALSE)$Csize   # centroid size of each protibia
table_cs <- NULL

for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  loc  <- factor(as.character(meta_protibia$locality[keep]), levels = loc_levels)
  kw   <- kruskal.test(cs_prot[keep] ~ loc)

  table_cs <- rbind(table_cs, data.frame(
    Side = k, t(tapply(cs_prot[keep], loc, median)), n = sum(keep),
    H = unname(kw$statistic), df = unname(kw$parameter), P = kw$p.value,
    "ε²" = (unname(kw$statistic) - nlevels(loc) + 1) / (sum(keep) - nlevels(loc)),
    check.names = FALSE
  ))
}

kbl_small(table_cs, digits = c(0, 3, 3, 3, 0, 2, 0, 3, 3), row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-upgma-salinas
#| tbl-cap: "Cohesion of Salinas specimens in the GM head UPGMA dendrograms. Smallest group containing all Salinas specimens and largest group formed only by Salinas specimens, below the cut."

table_salinas <- NULL
for (a in paste("GM Head", names(confs))) {
  hc  <- hcs[[a]]
  loc <- as.character(metas[[a]]$locality)

  # Members (tip numbers) of each internal node, in merge order
  mem <- list()
  for (i in 1:nrow(hc$merge)) {
    mem[[i]] <- c(if (hc$merge[i, 1] < 0) -hc$merge[i, 1] else mem[[hc$merge[i, 1]]],
                  if (hc$merge[i, 2] < 0) -hc$merge[i, 2] else mem[[hc$merge[i, 2]]])
  }
  all_sal  <- which(sapply(mem, \(m) all(which(loc == "Salinas") %in% m)))[1]
  pure_sal <- max(sapply(mem, \(m) if (all(loc[m] == "Salinas")) length(m) else 0))

  table_salinas <- rbind(table_salinas, data.frame(
    Analysis = a, "Group with all Salinas (n)" = length(mem[[all_sal]]),
    "Non-Salinas in that group" = sum(loc[mem[[all_sal]]] != "Salinas"),
    "Largest Salinas-only group (n)" = pure_sal, check.names = FALSE))
}
kbl_small(table_salinas, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-elytron-ratio
#| tbl-cap: "Elytron-length/head-size ratio by locality. Number of specimens, mean, standard deviation, minimum and maximum."
kbl_small(table_ratio, digits = 3, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-elytron-gameshowell
#| tbl-cap: "Games–Howell comparisons of the elytron-length/head-size ratio. Difference between localities (mean of group 2 − mean of group 1) with its 95% confidence interval."
gh_show <- as.data.frame(gh_ratio)[, c("group1", "group2", "estimate", "conf.low", "conf.high", "p.adj")]
gh_show$p.adj <- fmt_p(gh_show$p.adj)
kbl_small(gh_show, digits = 3, row.names = FALSE,
          col.names = c("Group 1", "Group 2", "Difference", "95% CI lower", "95% CI upper", "P (adjusted)"))


## -----------------------------------------------------------------------------
#| label: tbl-elytron-ancova
#| tbl-cap: "ANCOVA of elytron length with interaction. Head size as covariate, including the head size × locality interaction (test of homogeneity of slopes)."
anc_int <- as.data.frame(anova(m_int))
anc_int$`Pr(>F)` <- fmt_p(anc_int$`Pr(>F)`)
rownames(anc_int) <- c("Head size", "Locality", "Head size × locality", "Residuals")
kbl_small(anc_int, digits = c(0, 4, 4, 3, 0), col.names = c("df", "SS", "MS", "F", "P"))


## -----------------------------------------------------------------------------
#| label: tbl-elytron-diagnostics
#| tbl-cap: "Residual diagnostics for the elytron analyses. Shapiro–Wilk test of normality and Levene test of equal variances among localities, for the elytron-length/head-size ratio and the additive ANCOVA."
kbl_small(table_diag, digits = 3, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-allometry
#| tbl-cap: "Allometry of head and protibial shape. Procrustes ANOVA of shape on log centroid size (size), locality and their interaction (size × locality), and locality effect after size in the additive model; R², F (df: size 1, size × locality 2, locality 2) and *P* values from 999 residual randomisation permutations."
#| echo: false

allometry_test <- function(coords, csize, locality) {
  dat <- geomorph.data.frame(shape = coords, lcs = log(csize),
                             loc = factor(as.character(locality), levels = loc_levels))
  int <- anova(procD.lm(shape ~ lcs * loc, data = dat, iter = 999, print.progress = FALSE))$table
  add <- anova(procD.lm(shape ~ lcs + loc, data = dat, iter = 999, print.progress = FALSE))$table
  data.frame("R² size" = add["lcs", "Rsq"], "F size" = add["lcs", "F"], "P size" = add["lcs", "Pr(>F)"],
             "R² size × locality" = int["lcs:loc", "Rsq"], "F size × locality" = int["lcs:loc", "F"],
             "P size × locality" = int["lcs:loc", "Pr(>F)"],
             "R² locality" = add["loc", "Rsq"], "F locality" = add["loc", "F"], "P locality" = add["loc", "Pr(>F)"],
             check.names = FALSE)
}

table_allo <- NULL
for (k in names(confs)) {
  g <- gpagen(LM_head[confs[[k]], , ], print.progress = FALSE)
  table_allo <- rbind(table_allo, data.frame(Analysis = paste("Head", k),
                      allometry_test(g$coords, g$Csize, meta_head$locality), check.names = FALSE))
}
for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  g <- gpagen(LM_protibia[, , keep], print.progress = FALSE)
  table_allo <- rbind(table_allo, data.frame(Analysis = paste("Protibia", tolower(k)),
                      allometry_test(g$coords, g$Csize, meta_protibia$locality[keep]), check.names = FALSE))
}
for (j in grep("^P ", names(table_allo))) {
  table_allo[[j]] <- fmt_p(table_allo[[j]])
}
kbl_small(table_allo, row.names = FALSE, digits = c(0, 3, 2, 0, 3, 2, 0, 3, 2, 0),
          col.names = c("Analysis", rep(c("R²", "F", "P"), 3))) |>
  kableExtra::add_header_above(c(" " = 1, "Size" = 3, "Size × locality" = 3, "Locality (after size)" = 3))


## -----------------------------------------------------------------------------
#| label: tbl-cva-sensitivity
#| tbl-cap: "Sensitivity of GM analyses to the exclusion of g2–g6 and c12. PC1 variance, CVA (Wilks' lambda, RRPP R², leave-one-out classification) and UPGMA (number of clusters and composition of the main cluster: La Bodega/La Belleza/Salinas)."
#| echo: false

out_ids <- c("g2", "g3", "g4", "g5", "g6", "c12")
table_sens <- NULL

for (excl in c("All specimens", "Excluded")) {
  Xo <- list()
  go <- list()

  # GM head: new GPA on the retained specimens
  kh <- if (excl == "Excluded") !meta_head$code %in% out_ids else rep(TRUE, nrow(meta_head))
  C_s <- gpagen(LM_head[, , kh], print.progress = FALSE)$coords
  for (k in names(confs)) {
    Xo[[paste("GM Head", k)]] <- two.d.array(C_s[confs[[k]], , ])
    go[[paste("GM Head", k)]] <- meta_head$locality[kh]
  }
  Xo[["GM Head reduced"]] <- two.d.array(C_s[lm10, , ])
  go[["GM Head reduced"]] <- meta_head$locality[kh]

  # GM protibia: new GPA per side
  for (k in names(sides)) {
    keep <- meta_protibia$side == sides[k]
    if (excl == "Excluded") keep <- keep & !meta_protibia$code %in% out_ids
    Xo[[paste("GM Protibia", k)]] <- two.d.array(gpagen(LM_protibia[, , keep], print.progress = FALSE)$coords)
    go[[paste("GM Protibia", k)]] <- meta_protibia$locality[keep]
  }

  for (a in names(Xo)) {
    g   <- factor(as.character(go[[a]]), levels = loc_levels)
    pca <- prcomp(Xo[[a]])
    v   <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
    Z   <- pca$x[, 1:which(v >= 0.95)[1], drop = FALSE]

    w   <- summary(manova(Z ~ g), test = "Wilks")$stats[1, ]
    r2  <- anova(RRPP::lm.rrpp(Xo[[a]] ~ g, iter = 999, print.progress = FALSE))$table$Rsq[1]
    tab <- table(g, MASS::lda(Z, g, CV = TRUE)$class)
    po  <- sum(diag(tab)) / sum(tab)
    pe  <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2

    # UPGMA: cut at the largest gap between merge heights
    hc <- hclust(dist(Xo[[a]]), method = "average")
    h  <- sort(hc$height)
    kc <- max(2, min(10, length(h) + 1 - which.max(diff(h))))
    cl <- table(cutree(hc, kc), g)
    main_cl <- cl[which.max(rowSums(cl)), ]

    table_sens <- rbind(table_sens, data.frame(
      Data = excl, Analysis = a, n = length(g), "PC1 (%)" = 100 * pca$sdev[1]^2 / sum(pca$sdev^2),
      "Wilks' λ" = w["Wilks"], "R²" = r2, "Accuracy (%)" = 100 * po, "κ" = (po - pe) / (1 - pe),
      "Salinas (%)" = 100 * tab[3, 3] / sum(tab[3, ]),
      "UPGMA k" = kc, "Main cluster" = paste(main_cl, collapse = "/"),
      check.names = FALSE
    ))
  }
}

kbl_small(table_sens, digits = c(0, 0, 0, 1, 3, 2, 1, 2, 1, 0, 0), row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-cva-symmetry
#| tbl-cap: "CVA among localities with alternative shape data. Wilks' lambda, RRPP R² and leave-one-out classification for the complete shape, the size-corrected shape (residuals from the pooled within-locality regression on log centroid size), the symmetric component of head shape and each head configuration without the landmarks with more than 30% measurement error."
#| echo: false

cva_loc <- function(X, g) {
  g   <- factor(as.character(g), levels = loc_levels)
  pca <- prcomp(X)
  v   <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  k   <- min(which(v >= 0.95)[1], nrow(X) - nlevels(g) - 1)
  Z   <- pca$x[, 1:k, drop = FALSE]
  w   <- summary(manova(Z ~ g), test = "Wilks")$stats[1, ]
  pr  <- anova(RRPP::lm.rrpp(X ~ g, data = RRPP::rrpp.data.frame(X = X, g = g),
                             iter = 999, print.progress = FALSE))$table
  tab <- table(g, MASS::lda(Z, g, CV = TRUE)$class)
  po  <- sum(diag(tab)) / sum(tab)
  pe  <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
  data.frame(PCs = k, "Wilks' λ" = w["Wilks"], P = w["Pr(>F)"], "R²" = pr$Rsq[1],
             "Acc. (%)" = 100 * po, "κ" = (po - pe) / (1 - pe),
             "Bal. acc. (%)" = 100 * mean(diag(tab) / rowSums(tab)),
             t(setNames(100 * diag(tab) / rowSums(tab), levels(g))), check.names = FALSE)
}

# Size-corrected shape: remove the pooled within-locality allometric slope
# (allometric slopes did not differ among localities; @tbl-allometry)
size_corrected <- function(X, csize, g) {
  lcs <- log(csize) - mean(log(csize))
  b   <- coef(lm(X ~ lcs + g))["lcs", ]
  X - outer(lcs, b)
}

high_me <- as.integer(names(me_landmark_head)[me_landmark_head > 30])
table_symm <- NULL
for (k in names(confs)) {
  lm_k  <- setdiff(confs[[k]], high_me)
  X_k   <- two.d.array(coords_head[confs[[k]], , ])
  cs_k  <- gpagen(LM_head[confs[[k]], , ], print.progress = FALSE)$Csize
  shape <- list(
    "Complete shape"     = X_k,
    "Size-corrected shape" = size_corrected(X_k, cs_k, meta_head$locality),
    "Symmetric component" = two.d.array(gpagen(symm_head[confs[[k]], , ], print.progress = FALSE)$coords),
    "Without high-error landmarks" = two.d.array(gpagen(LM_head[lm_k, , ], print.progress = FALSE)$coords)
  )
  for (a in names(shape)) {
    table_symm <- rbind(table_symm, data.frame(Configuration = paste("Head", k), Shape = a,
      Landmarks = if (a == "Without high-error landmarks") length(lm_k) else length(confs[[k]]),
      cva_loc(shape[[a]], meta_head$locality), check.names = FALSE))
  }
}
for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  g_k  <- gpagen(LM_protibia[, , keep], print.progress = FALSE)
  X_k  <- two.d.array(g_k$coords)
  shape <- list("Complete shape" = X_k,
                "Size-corrected shape" = size_corrected(X_k, g_k$Csize, meta_protibia$locality[keep]))
  for (a in names(shape)) {
    table_symm <- rbind(table_symm, data.frame(Configuration = paste("Protibia", tolower(k)), Shape = a,
      Landmarks = dim(LM_protibia)[1], cva_loc(shape[[a]], meta_protibia$locality[keep]), check.names = FALSE))
  }
}
rownames(table_symm) <- NULL
table_symm$P <- ifelse(table_symm$P < 0.001, "<0.001", sprintf("%.3f", table_symm$P))
kbl_small(table_symm, row.names = FALSE, digits = c(0, 0, 0, 0, 3, 0, 3, 1, 2, 1, 0, 0, 0)) |>
  kableExtra::add_header_above(c(" " = 10, "Correct classification (%)" = 3))


## -----------------------------------------------------------------------------
#| label: tbl-cva-robustness
#| tbl-cap: "Robustness of GM classification among localities. Leave-one-out classification with the first five PCs in the full sample, and balanced subsampling (n per locality equal to the smallest locality; five PCs; 1,000 replicates; mean and 95% interval)."
#| echo: false

set.seed(2026)
table_rob <- NULL

for (a in names(Xs)[startsWith(names(Xs), "GM")]) {
  g <- factor(as.character(gs[[a]]), levels = loc_levels)
  Z <- prcomp(Xs[[a]])$x[, 1:5]

  # Full sample, five PCs
  tab <- table(g, MASS::lda(Z, g, CV = TRUE)$class)
  po  <- sum(diag(tab)) / sum(tab)
  pe  <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2

  # Balanced subsampling: same n per locality
  n_min <- min(table(g))
  sub   <- matrix(NA, 1000, 3, dimnames = list(NULL, c("acc", "kappa", "belleza")))
  for (i in 1:1000) {
    idx <- c(sample(which(g == loc_levels[1]), n_min), sample(which(g == loc_levels[2]), n_min),
             sample(which(g == loc_levels[3]), n_min))
    t2  <- table(g[idx], MASS::lda(Z[idx, ], g[idx], CV = TRUE)$class)
    p2  <- sum(diag(t2)) / sum(t2)
    e2  <- sum(rowSums(t2) * colSums(t2)) / sum(t2)^2
    sub[i, ] <- c(100 * p2, (p2 - e2) / (1 - e2), 100 * t2[2, 2] / sum(t2[2, ]))
  }

  table_rob <- rbind(table_rob, data.frame(
    Analysis = a, "Accuracy, 5 PCs (%)" = 100 * po, "κ, 5 PCs" = (po - pe) / (1 - pe),
    "Balanced accuracy, 5 PCs (%)" = 100 * mean(diag(tab) / rowSums(tab)),
    "Salinas, 5 PCs (%)" = 100 * tab[3, 3] / sum(tab[3, ]),
    "n per locality" = n_min,
    "Subsampled accuracy (%)" = sprintf("%.1f (%.1f–%.1f)", mean(sub[, "acc"]), quantile(sub[, "acc"], 0.025), quantile(sub[, "acc"], 0.975)),
    "Subsampled κ" = sprintf("%.2f (%.2f–%.2f)", mean(sub[, "kappa"]), quantile(sub[, "kappa"], 0.025), quantile(sub[, "kappa"], 0.975)),
    "Subsampled La Belleza (%)" = mean(sub[, "belleza"]),
    check.names = FALSE
  ))
}

kbl_small(table_rob, digits = c(0, 1, 2, 1, 1, 0, 0, 0, 1), row.names = FALSE,
          col.names = c("Analysis", "Acc. (%)", "κ", "Bal. acc. (%)", "Salinas (%)",
                        "n per locality", "Acc. (%)", "κ", "La Belleza (%)")) |>
  kableExtra::add_header_above(c(" " = 1, "Full sample, five PCs" = 4, "Balanced subsampling (mean, 95% interval)" = 4))


## -----------------------------------------------------------------------------
#| label: tbl-cva-assumptions
#| tbl-cap: "Assumption of equal covariance matrices in the CVA among localities. Multivariate dispersion of each locality (mean Euclidean distance to the locality centroid in the PC space used by the CVA) and permutation test of homogeneity of dispersion (PERMDISP; 999 permutations), and leave-one-out classification with the first five PCs (or all PCs, if fewer) by linear (LDA) and quadratic discriminant analysis (QDA), which does not assume equal covariance matrices."
#| echo: false

table_disp <- NULL
for (a in names(Xs)) {
  g  <- factor(as.character(gs[[a]]), levels = loc_levels)
  Z  <- Zs[[a]]
  bd <- vegan::betadisper(dist(Z), g, type = "centroid")
  pt <- withr::with_seed(2026, vegan::permutest(bd, permutations = 999))$tab

  # LDA and QDA on the same, few PCs (QDA needs more specimens than variables in each locality)
  Z5   <- Z[, 1:min(5, ncol(Z)), drop = FALSE]
  c_ld <- class_stats(g, MASS::lda(Z5, g, CV = TRUE)$class)
  c_qd <- class_stats(g, MASS::qda(Z5, g, CV = TRUE)$class)

  table_disp <- rbind(table_disp, data.frame(
    Analysis = a, t(tapply(bd$distances, g, mean)),
    F = pt[1, "F"], df1 = pt[1, "Df"], df2 = pt[2, "Df"], P = pt[1, "Pr(>F)"], PCs = ncol(Z5),
    "LDA acc." = c_ld$acc, "LDA bal. acc." = c_ld$bal,
    "QDA acc." = c_qd$acc, "QDA bal. acc." = c_qd$bal, check.names = FALSE
  ))
}
table_disp$P <- fmt_p(table_disp$P)
kbl_small(table_disp, row.names = FALSE, digits = c(0, 3, 3, 3, 2, 0, 0, 0, 0, 1, 1, 1, 1),
          col.names = c("Analysis", loc_levels, "F", "df1", "df2", "P", "PCs",
                        "Acc. (%)", "Bal. acc. (%)", "Acc. (%)", "Bal. acc. (%)")) |>
  kableExtra::add_header_above(c(" " = 1, "Dispersion" = 3, "PERMDISP" = 4, " " = 1, "LDA" = 2, "QDA" = 2))

