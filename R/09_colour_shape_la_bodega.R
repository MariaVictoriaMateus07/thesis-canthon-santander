## -----------------------------------------------------------------------------
#| label: tbl-colour-shape
#| tbl-cap: "Shape and size of blue and green specimens within La Bodega. Procrustes ANOVA of shape (size, then colour), test of centroid size (CS) and leave-one-out classification of morphs, with 95% confidence intervals for balanced accuracy and κ; Symmetric, symmetric component of head shape."

# Colour morph and shape within La Bodega: blue vs green
atypical <- c("g2", "g3", "g4", "g5", "g6")   # La Bodega specimens with a distinct head shape

colour_test <- function(A, colour, csize = NULL) {
  colour <- factor(colour, levels = c("blue", "green"))
  gpa <- gpagen(A, print.progress = FALSE)
  X   <- two.d.array(gpa$coords)
  # Centroid size of the raw landmarks (symmetric shapes are already scaled)
  lcs <- log(if (is.null(csize)) gpa$Csize else csize)

  # Procrustes ANOVA: colour effect after removing size (allometry)
  dat <- RRPP::rrpp.data.frame(X = X, lcs = lcs, colour = colour)
  fit <- anova(RRPP::lm.rrpp(X ~ lcs + colour, data = dat, iter = 999, print.progress = FALSE))$table
  # Centroid size difference between morphs
  siz <- anova(RRPP::lm.rrpp(lcs ~ colour, data = dat, iter = 999, print.progress = FALSE))$table

  # Leave-one-out classification on PCs explaining >= 95% of variance
  pca  <- prcomp(X)
  v    <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  k    <- min(which(v >= 0.95)[1], nrow(X) - 3)
  pred <- MASS::lda(pca$x[, 1:k], colour, CV = TRUE)$class
  tab  <- table(colour, pred)
  rate <- 100 * diag(tab) / rowSums(tab)
  cs   <- class_stats(colour, pred)

  data.frame(
    "n blue" = sum(colour == "blue"), "n green" = sum(colour == "green"),
    "R² size" = fit["lcs", "Rsq"], "P size" = fit["lcs", "Pr(>F)"],
    "R² colour" = fit["colour", "Rsq"], F = fit["colour", "F"], P = fit["colour", "Pr(>F)"],
    "F (CS)" = siz["colour", "F"], "P (CS)" = siz["colour", "Pr(>F)"], PCs = k,
    "Bal. acc. (%)" = fmt_ci(cs$bal, cs$bal_lo, cs$bal_hi), "κ" = fmt_ci(cs$kappa, cs$kappa_lo, cs$kappa_hi, 2),
    "Blue (%)" = rate["blue"], "Green (%)" = rate["green"],
    check.names = FALSE
  )
}

table_colour <- NULL
for (smp in c("Excluding g2–g6", "All specimens")) {
  drop <- if (smp == "All specimens") character(0) else atypical

  kh <- meta_head$locality == "La Bodega" & meta_head$color_group %in% c("blue", "green") &
        !meta_head$code %in% drop
  for (k in names(confs)) {
    table_colour <- rbind(table_colour, data.frame(Sample = smp, Analysis = paste("Head", k),
      colour_test(LM_head[confs[[k]], , kh], meta_head$color_group[kh]), check.names = FALSE))
  }
  # Symmetric component of head shape (removes directional asymmetry)
  for (k in names(confs)) {
    table_colour <- rbind(table_colour, data.frame(Sample = smp, Analysis = paste("Head", k, "(symmetric)"),
      colour_test(symm_head[confs[[k]], , kh], meta_head$color_group[kh],
                  csize = gpagen(LM_head[confs[[k]], , kh], print.progress = FALSE)$Csize),
      check.names = FALSE))
  }
  for (k in names(sides)) {
    kp <- meta_protibia$side == sides[k] & meta_protibia$locality == "La Bodega" &
          meta_protibia$color_group %in% c("blue", "green") & !meta_protibia$code %in% drop
    table_colour <- rbind(table_colour, data.frame(Sample = smp, Analysis = paste("Protibia", tolower(k)),
      colour_test(LM_protibia[, , kp], meta_protibia$color_group[kp]), check.names = FALSE))
  }
}
rownames(table_colour) <- NULL

table_colour_show <- table_colour
for (j in c("P size", "P", "P (CS)")) {
  table_colour_show[[j]] <- fmt_p(table_colour[[j]])
}
kbl_small(table_colour_show[, -1], row.names = FALSE,
          digits = c(0, 0, 0, 3, 0, 3, 2, 0, 2, 0, 0, 0, 0, 1, 1),
          col.names = c("Analysis", "Blue", "Green", "R²", "P", "R²", "F", "P", "F", "P",
                        "PCs", "Bal. acc. (%)", "κ", "Blue (%)", "Green (%)")) |>
  kableExtra::add_header_above(c(" " = 1, "n" = 2, "Size" = 2, "Colour" = 3, "CS" = 2, " " = 1,
                                 "LOO classification" = 4)) |>
  kableExtra::pack_rows(index = table(factor(table_colour$Sample, levels = unique(table_colour$Sample))))


## -----------------------------------------------------------------------------
#| label: colour-elevation
#| output: false

# Elevation of each collecting point, to check that colour is not confounded with elevation
elev <- read.csv(here::here("data", "metadata", "elevation.csv"))
kh   <- meta_head$locality == "La Bodega" & meta_head$color_group %in% c("blue", "green") &
        !meta_head$code %in% atypical
el   <- elev$elevation_m[match(meta_head$ID[kh], elev$ID)]
col  <- factor(meta_head$color_group[kh], levels = c("blue", "green"))
elev_range <- tapply(el, col, range)
blue_high  <- sum(el[col == "blue"] > 1750)

colour_elev <- NULL
for (k in names(confs)) {
  g <- gpagen(LM_head[confs[[k]], , kh], print.progress = FALSE)
  d <- RRPP::rrpp.data.frame(X = two.d.array(g$coords), lcs = log(g$Csize), elev = el, colour = col)
  a1 <- anova(RRPP::lm.rrpp(X ~ lcs + elev + colour, data = d, iter = 999, print.progress = FALSE))$table
  a2 <- anova(RRPP::lm.rrpp(X ~ lcs + colour + elev, data = d, iter = 999, print.progress = FALSE))$table
  # Only specimens collected above 1,750 m, where both morphs occur
  hi <- el > 1750
  g2 <- gpagen(LM_head[confs[[k]], , kh][, , hi], print.progress = FALSE)
  d2 <- RRPP::rrpp.data.frame(X = two.d.array(g2$coords), lcs = log(g2$Csize), colour = col[hi])
  a3 <- anova(RRPP::lm.rrpp(X ~ lcs + colour, data = d2, iter = 999, print.progress = FALSE))$table
  colour_elev <- rbind(colour_elev, data.frame(
    conf = k, R2_colour = a1["colour", "Rsq"], P_colour = a1["colour", "Pr(>F)"],
    P_elev_after = a2["elev", "Pr(>F)"], n_blue_hi = sum(col[hi] == "blue"),
    n_green_hi = sum(col[hi] == "green"), R2_colour_hi = a3["colour", "Rsq"], P_colour_hi = a3["colour", "Pr(>F)"]))
}
rng <- function(x, d = 3) paste0(formatC(min(x), format = "f", digits = d), "–", formatC(max(x), format = "f", digits = d))

