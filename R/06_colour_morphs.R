## -----------------------------------------------------------------------------
#| label: color-morph-tests
#| output: false
library(readr)
library(here)

meta <- read_csv(here("data", "metadata", "metadatacolors.csv"), show_col_types = FALSE)
meta$locality    <- factor(meta$locality, levels = c("La Bodega", "La Belleza", "Salinas"))
meta$color_group <- factor(meta$color_group, levels = c("blue", "green", "brown", "copper"))


# Sensitivity analysis: brown (n = 4) merged with green
meta$color_group3 <- as.character(meta$color_group)
meta$color_group3[meta$color_group3 == "brown"] <- "green"
meta$color_group3 <- factor(meta$color_group3, levels = c("blue", "green", "copper"))

# 1. Contingency tables: counts and row percentages
tab4 <- table(meta$locality, meta$color_group)
tab3 <- table(meta$locality, meta$color_group3)
addmargins(tab4)
round(prop.table(tab4, 1) * 100, 1)

# 2. Fisher-Freeman-Halton exact test
#    (used instead of chi-square: 58% of expected counts < 5)
chi4 <- suppressWarnings(chisq.test(tab4))
mean(chi4$expected < 5)

fisher.test(tab4, workspace = 2e8)
fisher.test(tab3, workspace = 2e8)

# 3. Effect size: bias-corrected Cramer's V (Bergsma 2013) with a bootstrap 95% CI
#    (resampling within each locality, so locality sample sizes stay fixed)
cramer_v_bc <- function(tab) {
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  n <- sum(tab); r <- nrow(tab); k <- ncol(tab)
  phi2  <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic) / n
  phi2c <- max(0, phi2 - (k - 1) * (r - 1) / (n - 1))
  rc <- r - (r - 1)^2 / (n - 1)
  kc <- k - (k - 1)^2 / (n - 1)
  unname(sqrt(phi2c / min(kc - 1, rc - 1)))
}
cramer_v_bc(tab4)

set.seed(2026)
boot_v <- replicate(10000, {
  i <- unlist(lapply(split(seq_len(nrow(meta)), meta$locality),
                     function(x) x[sample.int(length(x), replace = TRUE)]))
  cramer_v_bc(table(meta$locality[i], meta$color_group[i]))
})
quantile(boot_v, c(0.025, 0.975))

# Adjusted standardised residuals (|r| > 1.96)
round(chi4$stdres, 2)

# 4. Pairwise Fisher tests between localities (Holm correction)
bod_bel <- tab4[c("La Bodega", "La Belleza"), ]
bod_sal <- tab4[c("La Bodega", "Salinas"), ]
bel_sal <- tab4[c("La Belleza", "Salinas"), ]

p.adjust(c(Bodega_Belleza  = fisher.test(bod_bel[, colSums(bod_bel) > 0])$p.value,
           Bodega_Salinas  = fisher.test(bod_sal[, colSums(bod_sal) > 0])$p.value,
           Belleza_Salinas = fisher.test(bel_sal[, colSums(bel_sal) > 0])$p.value),
         method = "holm")

bod_bel3 <- tab3[c("La Bodega", "La Belleza"), ]
fisher.test(bod_bel3[, colSums(bod_bel3) > 0])$p.value

# 5. Rarefaction: morph richness in La Bodega subsampled to n = 10
bod <- droplevels(meta$color_group[meta$locality == "La Bodega"])
set.seed(2026)
sims <- replicate(10000, length(unique(sample(bod, 10))))
mean(sims)        # expected number of morphs
mean(sims == 1)   # probability of observing a single morph

