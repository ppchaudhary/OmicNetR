## 05_figures.R -- Figures 1-5 and Supplementary Figure S1 (vector PDF + 300-dpi TIFF). Run after scripts 00-04 and 06.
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
      "mixOmics::spls(mode =\n\"canonical\"), scale = TRUE.\npenalty -> keepX, keepY:\nround(p x (1 - penalty)).\nReturns unit-norm weights\nu_k, v_k, sample scores and\nthe latent-variable correlation.", "#DEEBF7")
  box(unit(0.87, "npc"), yy, W, H, "scca_to_network()",
      "For component k, every pair\nof selected features gets\nw_ij = u_ik x v_jk, or the\nstructure-correlation product.\nEdges kept if |score| >= tau.\nSign = concordant (+) or\ndiscordant (-) weights.", "#DEEBF7")
  arr(0.228, 0.66, 0.262, 0.66); arr(0.478, 0.66, 0.512, 0.66); arr(0.728, 0.66, 0.762, 0.66)
  box(unit(0.37, "npc"), unit(0.2, "npc"), unit(0.44, "npc"), unit(0.28, "npc"), "Plots",
      "plot_bipartite_network(): edge list as a bipartite graph\nplot_pathway_circle(): largest absolute component-1 weights\nplot_scores(): X vs Y sample scores by group\nplot_correlation_heatmap(): pairwise r of top-loading features", "#FFF2CC")
  box(unit(0.8, "npc"), unit(0.2, "npc"), unit(0.36, "npc"), unit(0.28, "npc"), "Checks (exported since 0.2.0)",
      "scca_permutation_test(): latent r and edge thresholds\nedge_stability(): subsampling, component matching\nproject_scores(), edge_recurrence(): new cohort\n(plus pairwise r + BH-FDR in the scripts)", "#E5F5E0")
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
selg <- names(which(fitN$weights$X[, 1] != 0)); sell <- names(which(fitN$weights$Y[, 1] != 0))
allp <- expand.grid(Gene = selg, Metabolite = sell, stringsAsFactors = FALSE)
allp$r <- mapply(function(g, l) cor(Xn[, g], Yn[, l]), allp$Gene, allp$Metabolite)
allp$w <- fitN$weights$X[allp$Gene, 1] * fitN$weights$Y[allp$Metabolite, 1]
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
  suppressMessages(plot_bipartite_network(st[, c("Gene", "Metabolite", "Weight_Product", "Interaction_Type")], layer_names = c("Gene", "Fatty acid")))
  panel("B")
  par(mar = c(4.2, 4.2, 3, 1))
  cl <- ifelse(is.na(allp$cls), "grey75", stab_col[allp$cls])
  plot(allp$r, allp$w, pch = 21, bg = cl, col = "grey30", lwd = 0.4, cex = 0.9,
       xlab = "Pairwise Pearson r (gene, lipid)", ylab = "Weight product w (component 1)")
  abline(h = c(-0.05, 0.05), lty = 2, col = "grey50"); abline(h = 0, v = 0, col = "grey85")
  legend("bottomright", c(names(stab_col), "below tau = 0.05"), pt.bg = c(stab_col, "grey75"),
         pch = 21, bty = "n", cex = 0.72, title = "Edge stability")
  panel("C")
}
both("Figure2", 7.2, 6.4, fig2)

## ---------------- Figure 3: IBD (Franzosa et al. 2019) ----------------
I <- read.csv("results/06_E_IBD_edges_with_recurrence.csv", stringsAsFactors = FALSE, check.names = FALSE)
nullI <- read.csv("results/04_IBD_permutation_null.csv")$null_comp1_cor
fitI <- readRDS("results/04_IBD_fit.rds")
obsI <- abs(cor(fitI$variates$X[, 1], fitI$variates$Y[, 1]))
scI <- read.csv("results/04_IBD_comp1_scores.csv", stringsAsFactors = FALSE)
ibd <- readRDS("results/04_IBD_inputs.rds")
fv <- suppressMessages(omic_scca(ibd$Xv[, rownames(fitI$weights$X)], ibd$Yv[, rownames(fitI$weights$Y)], 2,
                                 fitI$penalties$penalty_X, fitI$penalties$penalty_Y))
mv <- match_component(fitI, fv, 1)
wv_all <- outer(mv$fit$weights$X[, mv$component], mv$fit$weights$Y[, mv$component])
I$w_validation <- wv_all[cbind(I$Genus, I$Metabolite)]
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
  suppressMessages(plot_bipartite_network(net, layer_names = c("Genus", "Metabolite")))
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
  lim <- range(c(I$Weight_Product, wv_all)) * 1.08
  plot(I$Weight_Product, I$w_validation, pch = ifelse(I$Recurs_validation_refit, 21, 4), bg = cl, col = ifelse(I$Recurs_validation_refit, "grey30", cl),
       lwd = ifelse(I$Recurs_validation_refit, 0.4, 1.2), xlim = lim, ylim = lim,
       xlab = "Weight product, discovery fit", ylab = "Weight product, validation refit")
  abline(h = c(-0.05, 0.05), v = c(-0.05, 0.05), lty = 2, col = "grey50"); abline(h = 0, v = 0, col = "grey85")
  legend("topleft", c(names(stab_col), "recurs (|w| >= 0.05, same sign)", "does not recur"), pt.bg = c(stab_col, "white", NA),
         pch = c(21, 21, 21, 21, 4), col = c(rep("grey30", 4), "grey30"), bty = "n", cex = 0.62, title = "Edge stability")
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

## ---------------- Figure 5: component-1 scores by phenotype, all datasets ----------------
SC <- read.csv("results/06_F_component1_scores.csv", stringsAsFactors = FALSE)
fig5 <- function() {
  par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.85)
  sc_plot <- function(s, grp, cols, pchs, main, xl, yl, leg_pch = NULL, leg2 = NULL) {
    plot(s$t_X, s$t_Y, type = "n", xlab = xl, ylab = yl)
    points(s$t_X, s$t_Y, pch = pchs, bg = cols[grp], col = "grey25", lwd = 0.5, cex = 1.1)
    mtext(sprintf("%s: r = %.2f", main, cor(s$t_X, s$t_Y)), side = 3, line = 0.3, adj = 0, cex = 0.78)
  }
  ## A nutrimouse: genotype by colour, diet by shape
  s <- SC[SC$dataset == "nutrimouse", ]; gt <- factor(s$group, levels = c("wt", "ppar"))
  dt <- factor(s$group2, levels = c("ref", "coc", "sun", "lin", "fish"))
  gcol <- c(wt = "#2166AC", ppar = "#D6604D"); dpch <- c(21, 22, 23, 24, 25)
  sc_plot(s, gt, gcol, dpch[as.integer(dt)], "Nutrimouse (n = 40)", "Gene score, component 1", "Fatty-acid score, component 1")
  legend("bottomright", c("wild type", "PPARa-/-"), pt.bg = gcol, pch = 21, bty = "n", cex = 0.68)
  legend("topleft", c("reference", "coconut", "sunflower", "linseed", "fish"), pch = dpch, pt.bg = "grey80", bty = "n", cex = 0.62, title = "Diet")
  panel("A")
  ## B, C IBD discovery and validation (validation: discovery weights applied to new samples)
  icol <- c(Control = "#D9D9D9", UC = "#9ECAE1", CD = "#08519C")
  for (co in c("PRISM", "Validation")) {
    s <- SC[SC$dataset == paste0("IBD_", co), ]; g <- factor(s$group, levels = names(icol))
    sc_plot(s, g, icol, c(21, 22, 24)[as.integer(g)],
            if (co == "PRISM") "IBD discovery, fitted (n = 155)" else "IBD validation, projected (n = 65)",
            "Microbial score, component 1", "Metabolomic score, component 1")
    legend("topleft", names(icol), pt.bg = icol, pch = c(21, 22, 24), bty = "n", cex = 0.68)
    panel(if (co == "PRISM") "B" else "C")
  }
  ## D MC903
  s <- SC[SC$dataset == "MC903", ]; g <- factor(s$group, levels = c("DIL", "OA"))
  sc_plot(s, g, c(DIL = col_dil, OA = col_oa), c(21, 24)[as.integer(g)], "MC903 (n = 10)",
          "Transcriptomic score, component 1", "Metabolomic score, component 1")
  lab <- s$sample %in% c("DIL1", "OA1")
  text(s$t_X[lab], s$t_Y[lab], s$sample[lab], pos = 3, cex = 0.65, offset = 0.5)
  legend("bottomright", c("DIL", "OA"), pt.bg = c(col_dil, col_oa), pch = c(21, 24), bty = "n", cex = 0.68)
  panel("D")
}
both("Figure5", 7.2, 6.6, fig5)

## ---------------- Supplementary Figure S1: threshold sensitivity and edge measures ----------------
TS <- read.csv("results/06_B_threshold_sensitivity.csv")
PT <- read.csv("results/06_C_permutation_thresholds.csv")
figS1 <- function() {
  par(mfrow = c(1, 3), mar = c(4.2, 4.4, 3, 1), mgp = c(2.5, 0.7, 0), las = 1, cex.axis = 0.85)
  dcol <- c(IBD = "#08519C", nutrimouse = "#2166AC", MC903 = col_oa); dlty <- c(IBD = 1, nutrimouse = 2, MC903 = 3)
  dcol["nutrimouse"] <- "#4D9221"
  plot(range(TS$tau), c(1, max(TS$edges)), type = "n", log = "y", xlab = expression("Threshold " * tau * " on |w|"), ylab = "Edges (log scale)")
  for (d in names(dcol)) { t <- TS[TS$dataset == d, ]; t <- t[t$edges > 0, ]
    lines(t$tau, t$edges, col = dcol[d], lty = dlty[d], lwd = 1.6); points(t$tau, t$edges, pch = 16, col = dcol[d], cex = 0.8)
  }
  abline(v = 0.05, col = "grey60", lwd = 2)
  legend("bottomleft", names(dcol), col = dcol, lty = dlty, lwd = 1.6, bty = "n", cex = 0.75)
  panel("A")
  plot(range(TS$tau), c(0, 1), type = "n", xlab = expression("Threshold " * tau * " on |w|"), ylab = "Share of edges")
  for (d in names(dcol)) { t <- TS[TS$dataset == d & TS$edges > 0, ]
    lines(t$tau, t$stable / t$edges, col = dcol[d], lty = dlty[d], lwd = 1.6); points(t$tau, t$stable / t$edges, pch = 16, col = dcol[d], cex = 0.8) }
  t <- TS[TS$dataset == "IBD" & TS$edges > 0, ]
  lines(t$tau, t$recur_validation / t$edges, col = dcol["IBD"], lwd = 1.6, lty = 4); points(t$tau, t$recur_validation / t$edges, pch = 2, col = dcol["IBD"], cex = 0.8)
  legend("topleft", c("stable, each dataset", "IBD: recurs in validation refit"), lty = c(1, 4), pch = c(16, 2), col = c("grey30", dcol["IBD"]), bty = "n", cex = 0.72)
  panel("B")
  e <- scca_to_network(fitI, 1, 0, measure = "structure")
  plot(e$Weight_Product, e$Structure_Product, pch = 21, bg = ifelse(abs(e$Weight_Product) >= 0.05, "#08519C", "grey80"), col = "grey30", lwd = 0.3, cex = 0.8,
       xlab = "Weight product w (IBD, component 1)", ylab = "Structure-correlation product")
  abline(h = 0, v = 0, col = "grey85"); abline(v = c(-0.05, 0.05), lty = 2, col = "grey50")
  ps <- PT$tau_structure_perm95[PT$dataset == "IBD"]; abline(h = c(-ps, ps), lty = 3, col = "grey40")
  mtext(sprintf("Spearman (absolute values) = %.2f", cor(abs(e$Weight_Product), abs(e$Structure_Product), method = "spearman")), side = 3, line = 0.3, adj = 0, cex = 0.7)
  panel("C")
}
both("FigureS1", 7.2, 2.9, figS1)
cat("Figures 1-5 and S1 written to figures/\n")
