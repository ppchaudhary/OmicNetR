## 05_figures.R -- Figures 1-4 (vector PDF + 300-dpi TIFF). Run after scripts 00-04.
suppressPackageStartupMessages({ library(OmicNetR); library(grid) })
dir.create("figures", showWarnings = FALSE)
col_gene <- "#1F77B4"; col_met <- "#FF7F0E"; col_dil <- "#4D4D4D"; col_oa <- "#C51B7D"
stab_col <- c("stable (>=0.8)" = "#1B7837", "intermediate (0.5-0.8)" = "#E08214", "unstable (<0.5)" = "#B2182B")

both <- function(name, w, h, fun) {
  pdf(file.path("figures", paste0(name, ".pdf")), width = w, height = h, family = "Helvetica"); fun(); dev.off()
  tiff(file.path("figures", paste0(name, ".tif")), width = w, height = h, units = "in", res = 300,
       compression = "lzw", family = "sans"); fun(); dev.off()
}
panel <- function(l) mtext(l, side = 3, line = 1.2, adj = -0.12, font = 2, cex = 1.2)

## ---------------- Figure 1: workflow ----------------
fig1 <- function() {
  grid.newpage()
  box <- function(x, y, w, h, title, body, fill) {
    grid.roundrect(x, y, w, h, r = unit(2, "mm"), gp = gpar(fill = fill, col = "grey30", lwd = 1))
    grid.text(title, x, y + h / 2 - unit(5, "mm"), gp = gpar(fontface = "bold", fontsize = 9.5))
    grid.text(body, x, y - unit(2.5, "mm"), gp = gpar(fontsize = 7.6, lineheight = 1.05))
  }
  arr <- function(x0, y0, x1, y1) grid.lines(unit(c(x0, x1), "npc"), unit(c(y0, y1), "npc"),
                                             arrow = arrow(length = unit(2, "mm"), type = "closed"),
                                             gp = gpar(fill = "grey30", col = "grey30"))
  W <- unit(0.215, "npc"); H <- unit(0.40, "npc"); yy <- unit(0.66, "npc")
  box(unit(0.12, "npc"), yy, W, H, "Input",
      "Two normalised matrices\n(samples x features),\ne.g. log2 RNA-seq counts\nand log2 PQN-normalised\nmetabolite intensities.\nFiltering and normalisation\nare done before OmicNetR.", "#F2F2F2")
  box(unit(0.37, "npc"), yy, W, H, "align_omics()",
      "Keeps samples present in\nboth matrices and puts\nthem in the same order.", "#DEEBF7")
  box(unit(0.62, "npc"), yy, W, H, "omic_scca()",
      "mixOmics::spls(mode =\n\"canonical\"), scale = TRUE.\npenalty -> keepX, keepY:\nround(p x (1 - penalty)).\nReturns loadings u_k, v_k,\nsample scores and the\nlatent-variable correlation.", "#DEEBF7")
  box(unit(0.87, "npc"), yy, W, H, "scca_to_network()",
      "For component k, every pair\nof selected features gets\nw_ij = u_ik x v_jk.\nEdges kept if |w_ij| >= tau.\nSign = concordant (+) or\ndiscordant (-) loadings.", "#DEEBF7")
  arr(0.228, 0.66, 0.262, 0.66); arr(0.478, 0.66, 0.512, 0.66); arr(0.728, 0.66, 0.762, 0.66)
  box(unit(0.37, "npc"), unit(0.2, "npc"), unit(0.44, "npc"), unit(0.28, "npc"), "Plots",
      "plot_bipartite_network(): edge list as a bipartite graph\nplot_pathway_circle(): largest absolute component-1 loadings\nplot_correlation_heatmap(): pairwise r of top-loading features", "#FFF2CC")
  box(unit(0.8, "npc"), unit(0.2, "npc"), unit(0.36, "npc"), unit(0.28, "npc"), "Checks used in this paper",
      "Permutation null for the latent correlation\nSubsampling stability of each edge\nComparison with pairwise r + BH-FDR\nReplication in an independent cohort", "#E5F5E0")
  arr(0.87, 0.46, 0.87, 0.345); arr(0.80, 0.46, 0.55, 0.345)
}
both("Figure1", 7.2, 4.0, fig1)

## ---------------- Figure 2: nutrimouse ----------------
E <- read.csv("results/01_nutrimouse_edges.csv", stringsAsFactors = FALSE)
nullN <- read.csv("results/01_nutrimouse_permutation_null.csv")$null_comp1_cor
fitN <- readRDS("results/01_nutrimouse_fit.rds")
obsN <- abs(cor(fitN$variates$X[, 1], fitN$variates$Y[, 1]))
data(nutrimouse, package = "mixOmics")
Xn <- as.matrix(nutrimouse$gene); Yn <- as.matrix(nutrimouse$lipid)
selg <- names(which(fitN$loadings$X[, 1] != 0)); sell <- names(which(fitN$loadings$Y[, 1] != 0))
allp <- expand.grid(Gene = selg, Metabolite = sell, stringsAsFactors = FALSE)
allp$r <- mapply(function(g, l) cor(Xn[, g], Yn[, l]), allp$Gene, allp$Metabolite)
allp$w <- fitN$loadings$X[allp$Gene, 1] * fitN$loadings$Y[allp$Metabolite, 1]
allp$key <- paste(allp$Gene, allp$Metabolite); E$key <- paste(E$Gene, E$Metabolite)
allp$cls <- E$Stability[match(allp$key, E$key)]
fig2 <- function() {
  layout(matrix(c(1, 2, 3, 2), 2, byrow = TRUE), widths = c(1, 1.25))
  par(mar = c(4.2, 4.2, 3, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.85)
  hist(nullN, breaks = 30, col = "grey80", border = "white", xlim = c(0.3, 1),
       main = "", xlab = "Component-1 latent-variable correlation", ylab = "Permutations")
  abline(v = obsN, col = "#B2182B", lwd = 2)
  text(obsN, par("usr")[4] * 0.9, sprintf("observed\n%.2f", obsN), pos = 2, cex = 0.8, col = "#B2182B")
  panel("A")
  st <- E[E$Selection_Frequency >= 0.8, ]
  par(mar = c(1, 1, 3, 1))
  set.seed(7)
  suppressMessages(plot_bipartite_network(st[, c("Gene", "Metabolite", "Weight_Product", "Interaction_Type")]))
  panel("B")
  par(mar = c(4.2, 4.2, 3, 1))
  cl <- ifelse(is.na(allp$cls), "grey75", stab_col[allp$cls])
  plot(allp$r, allp$w, pch = 21, bg = cl, col = "grey30", lwd = 0.4, cex = 0.9,
       xlab = "Pairwise Pearson r (gene, lipid)", ylab = "Loading product w (component 1)")
  abline(h = c(-0.05, 0.05), lty = 2, col = "grey50"); abline(h = 0, v = 0, col = "grey85")
  legend("bottomright", c(names(stab_col), "below tau = 0.05"), pt.bg = c(stab_col, "grey75"),
         pch = 21, bty = "n", cex = 0.72, title = "Edge stability")
  panel("C")
}
both("Figure2", 7.2, 6.4, fig2)

## ---------------- Figure 3: IBD (Franzosa et al. 2019) ----------------
I <- read.csv("results/04_IBD_edges.csv", stringsAsFactors = FALSE, check.names = FALSE)
nullI <- read.csv("results/04_IBD_permutation_null.csv")$null_comp1_cor
fitI <- readRDS("results/04_IBD_fit.rds")
obsI <- abs(cor(fitI$variates$X[, 1], fitI$variates$Y[, 1]))
scI <- read.csv("results/04_IBD_comp1_scores.csv", stringsAsFactors = FALSE)
short_met <- function(x) {
  nm <- sub("^[^:]+: ", "", x); nm <- sub("\\*$", "", nm)
  u <- unique(x); lab <- setNames(make.unique(sub("^[^:]+: ", "", sub("\\*$", "", u)), sep = " "), u)
  unname(lab[x])
}
fig3 <- function() {
  layout(matrix(c(1, 2, 3, 4), 2, byrow = TRUE), widths = c(1, 1.25))
  par(mar = c(4.2, 4.2, 3, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.85)
  hist(nullI, breaks = 30, col = "grey80", border = "white", xlim = c(0.3, 1),
       main = "", xlab = "Component-1 latent-variable correlation", ylab = "Permutations")
  abline(v = obsI, col = "#B2182B", lwd = 2)
  text(obsI, par("usr")[4] * 0.9, sprintf("observed\n%.2f", obsI), pos = 2, cex = 0.8, col = "#B2182B")
  panel("A")
  st <- I[I$Selection_Frequency >= 0.8, ]
  net <- data.frame(Gene = st$Genus, Metabolite = short_met(st$Metabolite), Weight_Product = st$Weight_Product,
                    Interaction_Type = st$Interaction_Type, stringsAsFactors = FALSE)
  par(mar = c(1, 1, 3, 1)); set.seed(5)
  suppressMessages(plot_bipartite_network(net))
  panel("B")
  par(mar = c(4.2, 4.2, 3, 1))
  scI$Group <- factor(scI$Group, levels = c("Control", "UC", "CD"))
  scI$Cohort <- factor(scI$Cohort, levels = c("PRISM", "Validation"))
  bx <- boxplot(X_score ~ Group + Cohort, data = scI, col = rep(c("#D9D9D9", "#9ECAE1", "#3182BD"), 2),
                outline = FALSE, xaxt = "n", ylab = "Component-1 microbial score", xlab = "",
                at = c(1, 2, 3, 5, 6, 7), ylim = range(scI$X_score))
  set.seed(4)
  points(jitter(c(1, 2, 3, 5, 6, 7)[as.integer(interaction(scI$Group, scI$Cohort))], 0.5), scI$X_score,
         pch = 16, cex = 0.35, col = adjustcolor("black", 0.45))
  axis(1, at = c(1, 2, 3, 5, 6, 7), labels = rep(c("Ctrl", "UC", "CD"), 2), cex.axis = 0.8)
  mtext(c("Discovery (PRISM)", "Validation"), side = 1, line = 2.3, at = c(2, 6), cex = 0.75)
  panel("C")
  cl <- stab_col[I$Stability]
  par(mar = c(4.2, 4.2, 3, 1), pty = "s")
  plot(I$r, I$r_validation, pch = 21, bg = cl, col = "grey30", lwd = 0.4, xlim = c(-0.9, 0.9), ylim = c(-0.9, 0.9),
       xlab = "Pairwise r, discovery cohort", ylab = "Pairwise r, validation cohort")
  abline(0, 1, lty = 2, col = "grey50"); abline(h = 0, v = 0, col = "grey85")
  legend("topleft", names(stab_col), pt.bg = stab_col, pch = 21, bty = "n", cex = 0.72, title = "Edge stability")
  panel("D"); par(pty = "m")
}
both("Figure3", 7.2, 7.0, fig3)

## ---------------- Figure 4: MC903 ----------------
M <- read.csv("results/03_MC903_edges.csv", stringsAsFactors = FALSE)
nullM <- read.csv("results/03_MC903_permutation_null.csv")$null_comp1_cor
fitM <- readRDS("results/03_MC903_fit.rds")
obsM <- abs(cor(fitM$variates$X[, 1], fitM$variates$Y[, 1]))
sc <- read.csv("results/03_MC903_comp1_scores.csv", stringsAsFactors = FALSE)
pq <- readRDS("results/02_MC903_processed.rds")
fig4 <- function() {
  par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.85)
  hist(nullM, breaks = 30, col = "grey80", border = "white", xlim = c(0.85, 1),
       main = "", xlab = "Component-1 latent-variable correlation", ylab = "Permutations")
  abline(v = obsM, col = "#B2182B", lwd = 2)
  text(obsM, par("usr")[4] * 0.9, sprintf("observed\n%.2f", obsM), pos = 2, cex = 0.8, col = "#B2182B")
  panel("A")
  boxplot(list(IBD = I$Selection_Frequency, nutrimouse = E$Selection_Frequency, MC903 = M$Selection_Frequency), ylim = c(0, 1),
          col = "white", outline = FALSE, ylab = "Edge selection frequency",
          names = c("IBD\n(n = 155)", "nutrimouse\n(n = 40)", "MC903\n(n = 10)"), mgp = c(2.4, 1.6, 0), cex.axis = 0.8)
  set.seed(3)
  points(jitter(rep(1, nrow(I)), 0.5), I$Selection_Frequency, pch = 16, cex = 0.45, col = adjustcolor("#3182BD", 0.6))
  points(jitter(rep(2, nrow(E)), 0.5), E$Selection_Frequency, pch = 16, cex = 0.45, col = adjustcolor(col_gene, 0.6))
  points(jitter(rep(3, nrow(M)), 0.4), M$Selection_Frequency, pch = 16, cex = 0.45, col = adjustcolor(col_met, 0.6))
  abline(h = c(0.5, 0.8), lty = 2, col = "grey50")
  panel("B")
  gcol <- ifelse(sc$Group == "OA", col_oa, col_dil)
  plot(sc$X_score, sc$Y_score, pch = 21, bg = gcol, col = "white", cex = 1.6,
       xlim = range(sc$X_score) + c(-1, 1.5), ylim = range(sc$Y_score) + c(-0.5, 1),
       xlab = "Component 1, transcriptomic score", ylab = "Component 1, metabolomic score")
  lab_pos <- c(DIL1 = 3, OA1 = 4, DIL2 = 1, DIL3 = 1, DIL4 = 4, DIL5 = 2, OA2 = 2, OA3 = 1, OA4 = 3, OA5 = 2)
  text(sc$X_score, sc$Y_score, sc$Sample, pos = lab_pos[sc$Sample], cex = 0.7, offset = 0.45)
  legend("bottomright", c("DIL", "OA"), pt.bg = c(col_dil, col_oa), pch = 21, bty = "n", cex = 0.8)
  panel("C")
  tot <- 2^pq$log_total_intensity; rel <- tot / median(tot)
  mat <- rbind(rel, pq$pqn)
  barplot(mat, beside = TRUE, col = c("grey70", "#6A51A3"), border = NA, las = 2, ylim = c(0, 2.2),
          ylab = "Relative to median", cex.names = 0.75)
  abline(h = 1, lty = 2, col = "grey40")
  legend("topright", c("Raw total intensity", "PQN dilution factor"), fill = c("grey70", "#6A51A3"),
         border = NA, bty = "n", cex = 0.75)
  panel("D")
}
both("Figure4", 7.2, 6.4, fig4)
cat("Figures 1-4 written to figures/\n")
