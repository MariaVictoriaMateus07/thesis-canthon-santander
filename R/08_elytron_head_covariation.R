## -----------------------------------------------------------------------------
#| label: tm-elytron-head-ancova
#| echo: false

library(ggplot2)

loc_levels <- c("La Bodega", "La Belleza", "Salinas")
loc_cols   <- c("La Bodega" = "#8C2BE2", "La Belleza" = "#E4572E", "Salinas" = "#2CA02C")

# Elytron length (IDs carry a ".jpg" suffix) and head distances, in the order of meta_head
ely     <- read.csv(here::here("data", "raw", "tm_elytra_distances.csv"))
ely$ID  <- sub("\\.jpg$", "", ely$ID)
tm_head <- read.csv(here::here("data", "raw", "tm_head_distances.csv"))

d <- data.frame(
  ID         = meta_head$ID,
  Locality   = factor(as.character(meta_head$locality), levels = loc_levels),
  Elytron    = ely$Elytra_elytra_len[match(meta_head$ID, ely$ID)],
  # Head size: mean of the four head distances
  HeadSize   = rowMeans(tm_head[match(meta_head$ID, tm_head$ID), -1])
)
d$Ratio <- d$Elytron / d$HeadSize
stopifnot(!anyNA(d))

# Ratio summary by locality
table_ratio <- data.frame(
  Locality = levels(d$Locality),
  n        = as.vector(table(d$Locality)),
  Mean     = tapply(d$Ratio, d$Locality, mean),
  SD       = tapply(d$Ratio, d$Locality, sd),
  Min      = tapply(d$Ratio, d$Locality, min),
  Max      = tapply(d$Ratio, d$Locality, max)
)

# Welch ANOVA and Games-Howell post hoc for the ratio
welch_ratio <- oneway.test(Ratio ~ Locality, data = d)
gh_ratio    <- rstatix::games_howell_test(d, Ratio ~ Locality)[, -1]

# ANCOVA: the interaction model tests the difference in slopes among localities
m_int <- lm(Elytron ~ HeadSize * Locality, data = d)
# Interaction not significant: additive model (common slope) for locality effects and contrasts
m_add <- lm(Elytron ~ HeadSize + Locality, data = d)
d$Fit <- fitted(m_add)

# Pairwise differences adjusted for head size: Tukey and HC3 (robust to unequal variances and n)
tukey <- as.data.frame(pairs(emmeans::emmeans(m_add, ~ Locality)))
hc3   <- as.data.frame(pairs(emmeans::emmeans(m_add, ~ Locality, vcov. = sandwich::vcovHC(m_add, type = "HC3"))))
tukey$"P (HC3)" <- hc3$p.value

# Residual diagnostics: Shapiro-Wilk (normality) and Levene (equal variances among localities)
r_ratio <- d$Ratio - ave(d$Ratio, d$Locality)
table_diag <- data.frame(
  Model = c("Ratio (Welch ANOVA)", "ANCOVA (additive model)"),
  "Shapiro–Wilk W" = c(shapiro.test(r_ratio)$statistic, shapiro.test(resid(m_add))$statistic),
  "P (normality)"  = c(shapiro.test(r_ratio)$p.value,   shapiro.test(resid(m_add))$p.value),
  "Levene F"       = c(car::leveneTest(r_ratio ~ d$Locality)[1, 2], car::leveneTest(resid(m_add) ~ d$Locality)[1, 2]),
  "P (equal variances)" = c(car::leveneTest(r_ratio ~ d$Locality)[1, 3], car::leveneTest(resid(m_add) ~ d$Locality)[1, 3]),
  check.names = FALSE
)


## -----------------------------------------------------------------------------
#| label: tbl-elytron-ancova-add
#| tbl-cap: "Additive ANCOVA of elytron length. Common-slope model fitted after removing the non-significant head size × locality interaction; Type II tests."
anc_add <- as.data.frame(car::Anova(m_add, type = 2))
anc_add$`Pr(>F)` <- fmt_p(anc_add$`Pr(>F)`)
rownames(anc_add) <- c("Head size", "Locality", "Residuals")
kbl_small(anc_add, digits = c(4, 0, 3, 0), col.names = c("SS", "df", "F", "P"))


## -----------------------------------------------------------------------------
#| label: tbl-elytron-tukey
#| tbl-cap: "Pairwise comparisons of elytron length adjusted for head size. Comparisons from the additive ANCOVA (Tukey adjustment), with *P* values from heteroscedasticity-consistent (HC3) standard errors; estimate = first − second locality of each contrast."
tukey_show <- tukey
tukey_show$p.value   <- fmt_p(tukey_show$p.value)
tukey_show$"P (HC3)" <- fmt_p(tukey_show$"P (HC3)")
kbl_small(tukey_show, digits = 3, row.names = FALSE,
          col.names = c("Contrast", "Estimate", "SE", "df", "t", "P (Tukey)", "P (HC3)"))


## -----------------------------------------------------------------------------
#| label: fig-elytron
#| echo: false
#| fig-cap: "Elytron–head covariation by locality. (a) Elytron-length/head-size ratio in each locality: violins show the distribution of the ratio, boxes the median and interquartile range, and points the individual specimens. (b) Elytron length against head size (mean of the four head distances); the lines are the parallel fits of the additive ANCOVA, and their vertical separation shows the difference in elytron length between localities for a given head size. Colours indicate locality (purple, La Bodega; orange, La Belleza; green, Salinas)."
#| fig-width: 9
#| fig-height: 4.2
#| out-width: "100%"

p_ratio <- ggplot(d, aes(Locality, Ratio)) +
  geom_violin(aes(fill = Locality), alpha = 0.25, colour = NA) +
  geom_boxplot(width = 0.35, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(aes(colour = Locality), width = 0.08, size = 1.8, alpha = 0.7) +
  scale_fill_manual(values = loc_cols) +
  scale_colour_manual(values = loc_cols) +
  labs(x = NULL, y = "Elytron length / head size") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", panel.grid.minor = element_blank())

# Lines: fitted values of the additive ANCOVA (common slope, one intercept per locality)
p_ancova <- ggplot(d, aes(HeadSize, Elytron, colour = Locality)) +
  geom_point(size = 2, alpha = 0.75) +
  geom_line(aes(y = Fit), linewidth = 0.8) +
  scale_colour_manual(values = loc_cols) +
  labs(x = "Head size (mean of four head distances, mm)", y = "Elytron length (mm)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

# Both panels in one figure, tagged (a) and (b); descriptions are in the caption
patchwork::wrap_plots(p_ratio, p_ancova, ncol = 2) +
  patchwork::plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")

