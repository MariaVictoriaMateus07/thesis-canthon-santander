## -----------------------------------------------------------------------------
#| label: landmark-contribution
#| message: false

library(ggplot2)

# Head: landmark configurations
confs <- list(
  Conf1 = c(1, 2, 3, 5, 6, 7, 8, 10, 11, 13, 14, 15, 16, 17, 18, 19, 21, 22, 23, 25),
  Conf2 = c(1, 2, 3, 4, 6, 8, 9, 10, 11, 12, 13, 14, 15, 17, 19, 20, 21, 22, 24),
  Conf3 = 1:25
)

# Head: dispersion (var x + var y) and leave-one-out loss (1 - r) ---
disp_head <- matrix(NA, 25, 3, dimnames = list(1:25, names(confs)))
loss_head <- disp_head
disp_long <- NULL

for (k in names(confs)) {
  lms <- confs[[k]]
  C   <- gpagen(LM_head[lms, , ], print.progress = FALSE)$coords
  M   <- mshape(C)
  d   <- rowSums(apply(C, c(1, 2), var))
  disp_head[lms, k] <- d
  disp_long <- rbind(disp_long, data.frame(Panel = paste("Head", k), Landmark = lms,
                                           x = M[, 1], y = M[, 2],
                                           Scaled = (d - min(d)) / (max(d) - min(d))))

  D_full <- as.vector(dist(two.d.array(C)))
  for (lm in lms) {
    C_sub <- gpagen(LM_head[setdiff(lms, lm), , ], print.progress = FALSE)$coords
    loss_head[lm, k] <- 1 - cor(D_full, as.vector(dist(two.d.array(C_sub))))
  }
}

# Protibia: dispersion by side 
sides     <- c(Left = "l", Right = "r")
disp_prot <- matrix(NA, 10, 2, dimnames = list(1:10, names(sides)))

for (k in names(sides)) {
  C <- gpagen(LM_protibia[, , meta_protibia$side == sides[k]], print.progress = FALSE)$coords
  M <- mshape(C)
  d <- rowSums(apply(C, c(1, 2), var))
  disp_prot[, k] <- d
  disp_long <- rbind(disp_long, data.frame(Panel = paste("Protibia", k), Landmark = 1:10,
                                           x = M[, 1], y = M[, 2],
                                           Scaled = (d - min(d)) / (max(d) - min(d))))
}

# Head: backward elimination on Conf3 
C_full <- gpagen(LM_head, print.progress = FALSE)$coords
D_full <- as.vector(dist(two.d.array(C_full)))
current <- 1:25
table_bk <- data.frame(Landmarks = 25, Removed = NA, r_dist = 1, r_shape = 1, Composite = 1)

while (length(current) > 5) {
  best <- NULL
  for (lm in current) {
    keep  <- setdiff(current, lm)
    C_sub <- gpagen(LM_head[keep, , ], print.progress = FALSE)$coords
    r_dist  <- cor(D_full, as.vector(dist(two.d.array(C_sub))))
    r_shape <- cor(as.vector(mshape(C_full[keep, , ])), as.vector(mshape(C_sub)))
    if (is.null(best) || (r_dist + r_shape) / 2 > best$Composite) {
      best <- data.frame(Landmarks = length(keep), Removed = lm, r_dist = r_dist,
                         r_shape = r_shape, Composite = (r_dist + r_shape) / 2)
    }
  }
  table_bk <- rbind(table_bk, best)
  current  <- setdiff(current, best$Removed)
}



## -----------------------------------------------------------------------------
#| label: fig-head-dispersion
#| fig-cap: "Relative dispersion of head landmarks on the mean shape of each configuration. Dispersion is rescaled within each configuration, so colours are comparable only within a panel.`\\joinnextfloat`{=latex}"
#| fig-width: 6
#| fig-height: 5
# Labels of landmarks 23 and 25 overlap in configurations 1 and 3, so they go below the point
# (vj is stored in disp_long because the protibial figure reuses this plot with other data)
low <- disp_long$Landmark %in% c(23, 25) & disp_long$Panel %in% c("Head Conf1", "Head Conf3")
disp_long$vj <- ifelse(low, 1.8, -0.8)
disp_long$hj <- ifelse(low & disp_long$Landmark == 23, 1, ifelse(low & disp_long$Landmark == 25, 0, 0.5))
d_head <- subset(disp_long, startsWith(Panel, "Head"))
p_disp <- ggplot(d_head, aes(x, y)) +
  geom_point(aes(colour = Scaled), size = 2.5) +
  geom_text(aes(label = Landmark, vjust = vj, hjust = hj), size = 2.5) +
  scale_colour_gradientn(colours = c("purple", "deeppink", "gold"), name = "Relative\ndispersion") +
  facet_wrap(~ Panel, ncol = 2) +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10)
p_disp


## -----------------------------------------------------------------------------
#| label: fig-head-backward
#| fig-cap: "Similarity during the backward elimination. Similarity to the full configuration at each step of the backward elimination on head configuration 3."
#| fig-width: 4.5
#| fig-height: 2.5
bk_long <- data.frame(Landmarks = table_bk$Landmarks,
                      stack(table_bk[, c("r_dist", "r_shape", "Composite")]))

ggplot(bk_long, aes(Landmarks, values, colour = ind)) +
  geom_line() +
  geom_point(size = 1.5) +
  scale_x_reverse() +
  scale_colour_manual(values = c(r_dist = "steelblue", r_shape = "firebrick", Composite = "darkgoldenrod3"),
                      labels = c("Distance structure", "Mean shape", "Composite"), name = NULL) +
  labs(x = "Landmarks retained", y = "Geometric similarity") +
  theme_classic(base_size = 10) +
  theme(legend.position = "top")

