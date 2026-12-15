## -----------------------------------------------------------------------------
#| label: upgma
#| message: false

loc_levels <- c("La Bodega", "La Belleza", "Salinas")
loc_cols   <- c("La Bodega" = "#8C2BE2", "La Belleza" = "#E4572E", "Salinas" = "#2CA02C")
sides      <- c(Left = "l", Right = "r")

hcs   <- list()
hcs_X <- list()   # data matrix of each dendrogram
metas <- list()

# GM head: three configurations
for (k in names(confs)) {
  X <- two.d.array(coords_head[confs[[k]], , ])
  rownames(X) <- meta_head$code
  hcs[[paste("GM Head", k)]]   <- hclust(dist(X), method = "average")
  hcs_X[[paste("GM Head", k)]] <- X
  metas[[paste("GM Head", k)]] <- meta_head
}

# TM head: measured distances, standardised
tm_head <- read.csv(here::here("data", "raw", "tm_head_distances.csv"))
tm_head <- tm_head[match(meta_head$ID, tm_head$ID), ]
stopifnot(!anyNA(tm_head$ID))

X <- scale(tm_head[, -1])
rownames(X) <- meta_head$code
hcs[["TM Head"]]   <- hclust(dist(X), method = "average")
hcs_X[["TM Head"]] <- X
metas[["TM Head"]] <- meta_head

# GM protibia: separate GPA for each side
for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  X <- two.d.array(gpagen(LM_protibia[, , keep], print.progress = FALSE)$coords)
  rownames(X) <- meta_protibia$code[keep]
  hcs[[paste("GM Protibia", k)]]   <- hclust(dist(X), method = "average")
  hcs_X[[paste("GM Protibia", k)]] <- X
  metas[[paste("GM Protibia", k)]] <- meta_protibia[keep, ]
}

# TM protibia: distances 
tm_prot <- data.frame(
  totalLen     = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[9, , ])^2)),
  firstToThird = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[7, , ])^2)),
  apexToFirst  = sqrt(colSums((LM_protibia[1, , ] - LM_protibia[10, , ])^2))
)

for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  X <- scale(tm_prot[keep, ])
  rownames(X) <- meta_protibia$code[keep]
  hcs[[paste("TM Protibia", k)]]   <- hclust(dist(X), method = "average")
  hcs_X[[paste("TM Protibia", k)]] <- X
  metas[[paste("TM Protibia", k)]] <- meta_protibia[keep, ]
}

# Number of clusters-largest gap between merge heights, k = 2-10
ks <- list()
table_upgma <- NULL

for (a in names(hcs)) {
  h <- sort(hcs[[a]]$height)
  ks[[a]] <- max(2, min(10, length(h) + 1 - which.max(diff(h))))

  cl  <- cutree(hcs[[a]], k = ks[[a]])
  loc <- factor(as.character(metas[[a]]$locality), levels = loc_levels)
  tab <- as.data.frame.matrix(table(cl, loc))
  # Cophenetic correlation: agreement between dendrogram and original distances
  r_coph <- cor(cophenetic(hcs[[a]]), dist(hcs_X[[a]]))

  table_upgma <- rbind(table_upgma, data.frame(
    Analysis = a, "Cophenetic r" = r_coph, Cluster = rownames(tab), tab, n = rowSums(tab),
    Specimens = ifelse(rowSums(tab) <= 10, tapply(names(cl), cl, paste, collapse = ", "), ""),
    check.names = FALSE
  ))
}
rownames(table_upgma) <- NULL


## -----------------------------------------------------------------------------
#| label: tbl-upgma
#| tbl-cap: "UPGMA clusters. Number of specimens from each locality in each cluster; specimen codes are listed for clusters of 10 or fewer."
kbl_small(table_upgma, digits = 3, row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: fig-upgma-head-tm
#| fig-cap: "UPGMA dendrogram of the head (TM), based on Euclidean distances between standardised linear measurements. The dashed red line marks the cut selected by the largest-gap criterion (*k* = 3), and grey boxes enclose the resulting clusters."
#| fig-width: 6.5
#| fig-height: 8
#| fig-align: "center"
#| fig-pos: "p"

# One dendrogram, styled as the GM head figure: branches coloured by locality,
# tips and specimen codes by colour morph, one closed box per cluster ending at the tips
draw_upgma <- function(a, title = NULL, label_cex = 0.32, tip_cex = 0.4, lwd = 0.9) {
  hc  <- hcs[[a]]
  k   <- ks[[a]]
  m   <- metas[[a]][hc$order, ]                  # metadata in leaf order
  n   <- nrow(m)
  loc <- factor(as.character(m$locality), levels = loc_levels)
  tip_col <- unname(morph_pal[as.character(m$color_group)])

  dend <- as.dendrogram(hc)
  dend <- dendextend::color_branches(dend, clusters = as.integer(loc),
                                     col = unname(loc_cols[unique(as.integer(loc))]))
  dend <- dendextend::set(dend, "branches_lwd", lwd)

  h_top <- sort(hc$height, decreasing = TRUE)
  h_cut <- mean(h_top[k - c(1, 0)])               # cut between the k-1 and k highest merges
  h_box <- mean(c(h_top[k], h_cut))               # boxes start between the cut and the cluster roots
  x_max <- max(hc$height) * 1.02

  plot(dend, horiz = TRUE, leaflab = "none", xlim = c(x_max, 0), ylim = c(0.5, n + 0.5), yaxs = "i",
       xlab = if (startsWith(a, "GM")) "Procrustes distance" else "Euclidean distance", main = title)
  cl   <- cutree(hc, k = k)[hc$order]
  runs <- split(seq_len(n), cumsum(c(1, diff(cl) != 0)))
  for (r in runs) rect(h_box, min(r) - 0.5, 0, max(r) + 0.5, border = "grey50", lwd = 1)
  abline(v = h_cut, col = "red", lty = 2, lwd = 1.2)  # drawn after the boxes so that it stays visible
  points(rep(0, n), seq_len(n), pch = 16, cex = tip_cex, col = tip_col)

  par(xpd = NA)
  text(-0.02 * x_max, seq_len(n), m$code, adj = 0, cex = label_cex, col = tip_col)
  par(xpd = FALSE)
}

# Legend strip below the dendrograms
upgma_legend <- function(cex = 0.7) {
  par(mai = c(0, 0, 0, 0))
  plot.new()
  legend(0.04, 0.95, yjust = 1, ncol = 3, bty = "n", cex = cex, title = "Locality (branches)", title.adj = 0,
         legend = loc_levels, col = loc_cols[loc_levels], lwd = 3)
  legend(0.56, 0.95, yjust = 1, ncol = 2, bty = "n", cex = cex, title = "Colour morph (tips and IDs)", title.adj = 0,
         legend = morph_lab, col = morph_pal, pch = 16)
}

layout(matrix(1:2, ncol = 1), heights = c(1, 0.09))
par(cex = 1, mai = c(0.5, 0.05, 0.05, 0.3), mgp = c(1.6, 0.45, 0), cex.lab = 0.8, cex.axis = 0.7, tcl = -0.3)
draw_upgma("TM Head")
upgma_legend()


## -----------------------------------------------------------------------------
#| label: fig-upgma-protibia
#| fig-cap: "UPGMA dendrograms of protibial shape (GM), based on Procrustes distances: (a) left and (b) right protibia. The dashed red line marks the cut selected by the largest-gap criterion (*k* = 2 in both dendrograms), and grey boxes enclose the resulting clusters."
#| fig-width: 6.5
#| fig-height: 8
#| fig-align: "center"
#| fig-pos: "p"
# Two dendrograms per page (GM here, TM in the next figure), so that each panel is twice as wide
prot_pair <- function(an) {
  layout(rbind(1:2, 3), heights = c(1, 0.09))
  par(cex = 1, mai = c(0.5, 0.05, 0.25, 0.32), mgp = c(1.6, 0.45, 0),
      cex.main = 0.85, cex.lab = 0.8, cex.axis = 0.7, tcl = -0.3)
  for (i in seq_along(an)) draw_upgma(an[i], title = c("(a) Left protibia", "(b) Right protibia")[i])
  upgma_legend()
}
prot_pair(c("GM Protibia Left", "GM Protibia Right"))


## -----------------------------------------------------------------------------
#| label: fig-upgma-protibia-tm
#| fig-cap: "UPGMA dendrograms of the protibiae (TM), based on Euclidean distances between standardised linear measurements: (a) left and (b) right protibia. The dashed red line marks the cut selected by the largest-gap criterion (*k* = 2 in both dendrograms), and grey boxes enclose the resulting clusters."
#| fig-width: 6.5
#| fig-height: 8
#| fig-align: "center"
#| fig-pos: "p"
prot_pair(c("TM Protibia Left", "TM Protibia Right"))

