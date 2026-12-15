## -----------------------------------------------------------------------------
#| label: tbl-genitalia
#| tbl-cap: "Dissected males with a recovered aedeagus. Aedeagal type (provisional), protibial spur, locality, colour morph, head-shape PC1 and PC2 scores (configuration 3), CVA assignment and UPGMA clusters; —, protibia not available."

gen_ids   <- c("b21", "g38", "g39", "g58", "c9")
gen_morph <- c(b21 = "A", g38 = "A", g39 = "B", g58 = "C", c9 = "D")
gen_spur  <- c(b21 = "flat", g38 = "broad, bifid", g39 = "flat", g58 = "simple, acute", c9 = "broad, bifid")

# Head GM, configuration 3: PCA scores, CVA assignment and UPGMA cluster
X3  <- two.d.array(coords_head[confs$Conf3, , ])
g3  <- factor(as.character(meta_head$locality), levels = loc_levels)
p3  <- prcomp(X3)
z3  <- scale(p3$x[, 1:2])
v3  <- cumsum(p3$sdev^2) / sum(p3$sdev^2)
cv3 <- MASS::lda(p3$x[, 1:which(v3 >= 0.95)[1]], g3, CV = TRUE)$class
hc3 <- hclust(dist(X3), method = "average")
h3  <- sort(hc3$height)
cl3 <- cutree(hc3, k = max(2, min(10, length(h3) + 1 - which.max(diff(h3)))))

i <- match(gen_ids, meta_head$code)
table_gen <- data.frame(
  Specimen           = gen_ids,
  "Aedeagal type" = gen_morph[gen_ids],
  "Spur"             = gen_spur[gen_ids],
  Locality           = as.character(meta_head$locality[i]),
  "Colour morph"     = sub("^copper$", "coppery green", as.character(meta_head$color_group[i])),
  "Head PC1 (z)"     = z3[i, 1],
  "Head PC2 (z)"     = z3[i, 2],
  "CVA assignment"   = as.character(cv3[i]),
  "UPGMA head"       = cl3[i],
  check.names = FALSE
)

# Protibia GM: UPGMA cluster on each side
for (k in names(sides)) {
  keep <- meta_protibia$side == sides[k]
  Xp   <- two.d.array(gpagen(LM_protibia[, , keep], print.progress = FALSE)$coords)
  hp   <- hclust(dist(Xp), method = "average")
  hh   <- sort(hp$height)
  clp  <- cutree(hp, k = max(2, min(10, length(hh) + 1 - which.max(diff(hh)))))
  table_gen[[paste("UPGMA protibia", tolower(k))]] <- clp[match(gen_ids, meta_protibia$code[keep])]
}

# Specimens without a protibia on one side: show a dash instead of an empty cell
for (j in grep("^UPGMA protibia", names(table_gen))) {
  table_gen[[j]] <- ifelse(is.na(table_gen[[j]]), "—", as.character(table_gen[[j]]))
}

kbl_small(table_gen, digits = 2, row.names = FALSE,
          col.names = c("Specimen", "Aedeagal type", "Protibial spur", "Locality", "Colour", "PC1 (z)", "PC2 (z)",
                        "CVA", "Head", "Left", "Right")) |>
  kableExtra::add_header_above(c(" " = 8, "UPGMA cluster" = 1, "UPGMA protibia" = 2))

