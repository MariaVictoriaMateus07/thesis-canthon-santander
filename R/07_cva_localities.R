## -----------------------------------------------------------------------------
#| label: class-ci
#| echo: false
#| output: false

# Leave-one-out classification summary with 95% confidence intervals:
# accuracy (Clopper–Pearson), Cohen's κ and balanced accuracy (bootstrap of specimens
# within each observed group, 2,000 replicates; own seed, so other random streams are unchanged)
class_stats <- function(obs, pred, B = 2000) {
  stat <- function(o, p) {
    tab <- table(o, p)
    po  <- sum(diag(tab)) / sum(tab)
    pe  <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
    c(acc = 100 * po, kappa = (po - pe) / (1 - pe), bal = 100 * mean(diag(tab) / rowSums(tab)))
  }
  est  <- stat(obs, pred)
  idx  <- split(seq_along(obs), obs)
  boot <- withr::with_seed(2026, replicate(B, {
    i <- unlist(lapply(idx, function(j) j[sample.int(length(j), replace = TRUE)]))
    stat(obs[i], pred[i])
  }))
  ci_acc <- 100 * binom.test(sum(obs == pred), length(obs))$conf.int
  q <- function(x, p) quantile(x, p, names = FALSE, na.rm = TRUE)
  data.frame(acc = est[["acc"]], acc_lo = ci_acc[1], acc_hi = ci_acc[2],
             kappa = est[["kappa"]], kappa_lo = q(boot["kappa", ], 0.025), kappa_hi = q(boot["kappa", ], 0.975),
             bal = est[["bal"]], bal_lo = q(boot["bal", ], 0.025), bal_hi = q(boot["bal", ], 0.975))
}
# Estimate with its 95% interval, e.g. "94.1 (88.2–97.6)"
fmt_ci <- function(x, lo, hi, d = 1) sprintf("%.*f (%.*f–%.*f)", d, x, d, lo, d, hi)


## -----------------------------------------------------------------------------
#| label: tbl-cva
#| tbl-cap: "CVA among localities. Wilks' lambda, RRPP R² and leave-one-out classification, overall and per locality. Accuracy, κ and balanced accuracy are given with their 95% confidence intervals."
#| echo: false

loc_levels <- c("La Bodega", "La Belleza", "Salinas")
sides      <- c(Left = "l", Right = "r")

Xs <- list()
gs <- list()
Zs <- list()   # PC scores used in each CVA (also for the tests of its assumptions)

# GM head: three configurations
for (k in names(confs)) {
  Xs[[paste("GM Head", k)]] <- two.d.array(coords_head[confs[[k]], , ])
  gs[[paste("GM Head", k)]] <- meta_head$locality
}

# GM head: reduced configuration (10 landmarks retained in the backward elimination)
lm10 <- setdiff(1:25, table_bk$Removed[table_bk$Landmarks >= 10])
Xs[["GM Head reduced"]] <- two.d.array(coords_head[lm10, , ])
gs[["GM Head reduced"]] <- meta_head$locality

# TM head
tm_head <- read.csv(here::here("data", "raw", "tm_head_distances.csv"))
tm_head <- tm_head[match(meta_head$ID, tm_head$ID), ]
stopifnot(!anyNA(tm_head$ID))
Xs[["TM Head"]] <- as.matrix(tm_head[, -1])
gs[["TM Head"]] <- meta_head$locality

# Protibia: GM and TM
tm_prot <- cbind(
  totalLen     = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[9, , ])^2)),
  firstToThird = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[7, , ])^2)),
  apexToFirst  = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[10, , ])^2))
)
for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  Xs[[paste("GM Protibia", k)]] <- two.d.array(gpagen(LM_protibia[, , keep], print.progress = FALSE)$coords)
  Xs[[paste("TM Protibia", k)]] <- tm_prot[keep, ]
  gs[[paste("GM Protibia", k)]] <- gs[[paste("TM Protibia", k)]] <- meta_protibia$locality[keep]
}
Xs <- Xs[c(paste("GM Head", names(confs)), "GM Head reduced", "TM Head",
           paste("GM Protibia", names(sides)), paste("TM Protibia", names(sides)))]

# CVA: PCA (>= 95% variance)- MANOVA (Wilks) + LDA with leave-one-out
table_cva  <- NULL
table_conf <- NULL

for (a in names(Xs)) {
  g <- factor(as.character(gs[[a]]), levels = loc_levels)

  # GM: PCA of Procrustes coordinates; TM: PCA of standardised distances
  pca <- prcomp(Xs[[a]], scale. = startsWith(a, "TM"))
  v   <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  k   <- min(which(v >= 0.95)[1], nrow(Xs[[a]]) - nlevels(g) - 1)
  Z   <- pca$x[, 1:k, drop = FALSE]
  Zs[[a]] <- Z

  # Wilks' lambda for differences among localities
  w <- summary(manova(Z ~ g), test = "Wilks")$stats[1, ]
  Y  <- if (startsWith(a, "TM")) scale(Xs[[a]]) else Xs[[a]]
  pr <- anova(RRPP::lm.rrpp(Y ~ g, iter = 999, print.progress = FALSE))$table

  # Leave-one-out classification
  pred <- MASS::lda(Z, g, CV = TRUE)$class
  tab  <- table(Observed = g, Predicted = pred)
  cs   <- class_stats(g, pred)

  table_cva <- rbind(table_cva, data.frame(
    Analysis = a, n = length(g), PCs = k, "Var. (%)" = 100 * v[k],
    "Wilks' λ" = w["Wilks"], F = w["approx F"], df1 = w["num Df"], df2 = w["den Df"], P = w["Pr(>F)"],  "R²" = pr$Rsq[1], "P (perm.)" = pr$"Pr(>F)"[1],
    "Accuracy (%)" = fmt_ci(cs$acc, cs$acc_lo, cs$acc_hi), "κ" = fmt_ci(cs$kappa, cs$kappa_lo, cs$kappa_hi, 2),
    "Balanced accuracy (%)" = fmt_ci(cs$bal, cs$bal_lo, cs$bal_hi),
    t(setNames(100 * diag(tab) / rowSums(tab), paste(levels(g), "(%)"))),
    check.names = FALSE
  ))
  table_conf <- rbind(table_conf, data.frame(
    Analysis = a, Observed = levels(g), as.data.frame.matrix(tab), check.names = FALSE
  ))
}
rownames(table_cva) <- rownames(table_conf) <- NULL

# Display version: P-values formatted, per-locality columns grouped under one header
table_cva_show <- table_cva
table_cva_show$P <- fmt_p(table_cva_show$P)
table_cva_show$"P (perm.)" <- fmt_p(table_cva_show$"P (perm.)")
names(table_cva_show) <- sub("^Balanced accuracy \\(%\\)$", "Bal. acc. (%)", names(table_cva_show))
names(table_cva_show) <- sub("^Accuracy \\(%\\)$", "Acc. (%)", names(table_cva_show))
names(table_cva_show) <- sub("^(La Bodega|La Belleza|Salinas) \\(%\\)$", "\\1", names(table_cva_show))
knitr::kable(table_cva_show, format = "latex", booktabs = TRUE, linesep = "",
             digits = c(0, 0, 0, 1, 3, 2, 0, 0, 0, 2, 0, 0, 0, 0, 1, 1, 1)) |>
  kableExtra::kable_styling(font_size = 8, latex_options = c("hold_position", "scale_down")) |>
  kableExtra::add_header_above(c(" " = 14, "Correct classification (%)" = 3))


## -----------------------------------------------------------------------------
#| label: tbl-cva-confusion
#| tbl-cap: "Leave-one-out confusion matrices of the CVA among localities. Rows are observed localities and columns predicted localities."
#| echo: false
kbl_small(table_conf, row.names = FALSE)

