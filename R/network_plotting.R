# ----------------------------------------------------------------------
# Plot a bipartite network
# ----------------------------------------------------------------------

#' @title Plot a Bipartite Network
#' @description Draws an edge list from \code{scca_to_network()} with igraph. Nodes are
#'   coloured by layer, edges by sign (green positive, red negative), edge width is
#'   proportional to the absolute edge score and node size to degree.
#' @param net_data The edge list data frame from \code{scca_to_network()}.
#' @param gene_color Colour of the first-layer (X) nodes.
#' @param metabolite_color Colour of the second-layer (Y) nodes.
#' @param layout_type \code{"fr"} (Fruchterman-Reingold, default) or \code{"bipartite"}
#'   (two rows, one per layer).
#' @param layer_names Display names of the two layers, used in the legend
#'   (for example \code{c("Genus", "Metabolite")}).
#' @return The igraph object (invisibly). Its logical vertex attribute \code{type} is
#'   \code{FALSE} for X and \code{TRUE} for Y variables, as igraph's bipartite functions
#'   expect; \code{layer} holds the display names.
#' @importFrom igraph graph_from_data_frame V E degree layout_with_fr layout_as_bipartite
#' @importFrom graphics legend plot
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   edges <- scca_to_network(fit, comp_select = 1, weight_threshold = 0.05)
#'   plot_bipartite_network(edges, layer_names = c("Gene", "Metabolite"))
#'   plot_bipartite_network(edges, layout_type = "bipartite")
#' }
#' @export
plot_bipartite_network <- function(net_data, gene_color = "#1F77B4", metabolite_color = "#FF7F0E",
                                   layout_type = c("fr", "bipartite"),
                                   layer_names = c("Gene", "Metabolite")) {
  layout_type <- match.arg(layout_type)
  stopifnot(length(layer_names) == 2)
  x_nodes <- unique(net_data$Gene); y_nodes <- unique(net_data$Metabolite)
  if (length(intersect(x_nodes, y_nodes)) > 0) {
    stop("Some variable names occur in both layers; make them unique before plotting.")
  }
  nodes <- data.frame(name = c(x_nodes, y_nodes),
                      type = c(rep(FALSE, length(x_nodes)), rep(TRUE, length(y_nodes))),
                      layer = c(rep(layer_names[1], length(x_nodes)), rep(layer_names[2], length(y_nodes))),
                      stringsAsFactors = FALSE)
  g <- igraph::graph_from_data_frame(d = net_data[, c("Gene", "Metabolite")],
                                     vertices = nodes, directed = FALSE)
  score <- if ("Structure_Product" %in% names(net_data) && identical(attr(net_data, "measure"), "structure"))
    net_data$Structure_Product else net_data$Weight_Product
  igraph::V(g)$color <- ifelse(igraph::V(g)$type, metabolite_color, gene_color)
  igraph::V(g)$size <- igraph::degree(g) * 1.5 + 4
  igraph::V(g)$label.cex <- 0.7
  igraph::V(g)$label.font <- 2
  igraph::V(g)$label.color <- "black"
  igraph::V(g)$frame.color <- "white"
  igraph::E(g)$color <- ifelse(net_data$Interaction_Type == "Positive", "#2ca02c", "#d62728")
  igraph::E(g)$width <- abs(score) / max(abs(score)) * 4 + 0.5
  l <- if (layout_type == "fr") {
    igraph::layout_with_fr(g, weights = abs(score))
  } else {
    igraph::layout_as_bipartite(g, types = igraph::V(g)$type)
  }
  graphics::plot(g, layout = l, vertex.label = igraph::V(g)$name, vertex.label.dist = 1.2,
                 main = "OmicNetR: bipartite network",
                 sub = paste(nrow(net_data), "edges"))
  graphics::legend("bottomleft", legend = layer_names, pt.bg = c(gene_color, metabolite_color),
                   pch = 21, pt.cex = 2, bty = "n", title = "Layers")
  invisible(g)
}

# ----------------------------------------------------------------------
# Canonical Loading Pathway Circle Plot
# ----------------------------------------------------------------------

#' @title Radial Plot of the Largest Weights
#' @description Radial bar plot of the largest absolute component-1 weights across both layers.
#' @param scca_model The result object from omic_scca().
#' @param top_features Number of most weighted features to map.
#' @param pathway_db Currently unused; retained for backward compatibility. No pathway
#'   database is queried and no pathway mapping is performed.
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_bar coord_polar theme_minimal scale_fill_manual labs theme element_text
#' @importFrom stats reorder
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   plot_pathway_circle(fit, top_features = 15)
#' }
#' @export
plot_pathway_circle <- function(scca_model, top_features = 40, pathway_db = "KEGG") {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  
  gene_loadings <- abs(scca_model$loadings$X[, 1])
  met_loadings <- abs(scca_model$loadings$Y[, 1])
  all_loadings <- c(gene_loadings, met_loadings)
  names(all_loadings) <- c(rownames(scca_model$loadings$X), rownames(scca_model$loadings$Y))
  
  top_list <- sort(all_loadings, decreasing = TRUE)[1:min(top_features, length(all_loadings))]
  
  df <- data.frame(
    Feature = names(top_list),
    Loading = as.numeric(top_list),
    Type = ifelse(names(top_list) %in% rownames(scca_model$loadings$X), "Gene", "Metabolite"),
    stringsAsFactors = FALSE
  )
  
  circle_p <- ggplot2::ggplot(df, ggplot2::aes(x = stats::reorder(Feature, Loading), y = Loading, fill = Type)) +
    ggplot2::geom_bar(stat = "identity", width = 0.8) +
    ggplot2::coord_polar(theta = "x") +
    ggplot2::theme_minimal() +
    ggplot2::scale_fill_manual(values = c("Gene" = "#1F77B4", "Metabolite" = "#FF7F0E")) +
    ggplot2::labs(
      title = "OmicNetR: Feature Importance",
      subtitle = paste("Top", top_features, "features (absolute weights)"),
      x = "", y = ""
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7))
  
  return(circle_p)
}

# ----------------------------------------------------------------------
# Global Gene-Metabolite Correlation Heatmap
# ----------------------------------------------------------------------

#' @title Global Gene-Metabolite Correlation Heatmap
#' @description Heatmap of pairwise Pearson correlations between the X and Y features with
#'   the largest absolute component-1 loadings.
#' @param scca_model The result object from omic_scca().
#' @param X Aligned RNA-seq matrix.
#' @param Y Aligned Metabolomics matrix.
#' @param top_n Number of top features from each omic to include.
#' @return (Invisible) A numeric matrix of correlations between the selected features in \code{X} and \code{Y}.
#' @importFrom graphics image axis layout par plot.new plot.window rect text rasterImage
#' @importFrom grDevices colorRampPalette as.raster
#' @importFrom stats cor
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   plot_correlation_heatmap(fit, d$X, d$Y, top_n = 10)
#' }
#' @export
plot_correlation_heatmap <- function(scca_model, X, Y, top_n = 20) {
  
  # 1. Identify top features
  u_top <- names(sort(abs(scca_model$loadings$X[,1]), decreasing = TRUE)[1:min(top_n, nrow(scca_model$loadings$X))])
  v_top <- names(sort(abs(scca_model$loadings$Y[,1]), decreasing = TRUE)[1:min(top_n, nrow(scca_model$loadings$Y))])
  
  cor_mat <- stats::cor(X[, u_top, drop = FALSE], Y[, v_top, drop = FALSE])
  
  # 2. Setup colors (Blue to Red)
  col_pal <- grDevices::colorRampPalette(c("#1F77B4", "white", "#D62728"))(100)
  
  # 3. Layout: Split screen for Heatmap (left) and Color Scale (right)
  graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.2))
  on.exit(graphics::layout(1), add = TRUE)
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar), add = TRUE)
  graphics::par(mar = c(8, 8, 4, 1))
  
  # 4. Draw Heatmap (zlim ensures white = 0 correlation)
  graphics::image(1:nrow(cor_mat), 1:ncol(cor_mat), cor_mat, 
                  col = col_pal, axes = FALSE, xlab = "", ylab = "",
                  main = "OmicNetR: Feature Correlation Landscape",
                  zlim = c(-1, 1))
  
  graphics::axis(1, at = 1:nrow(cor_mat), labels = u_top, las = 2, cex.axis = 0.7)
  graphics::axis(2, at = 1:ncol(cor_mat), labels = v_top, las = 2, cex.axis = 0.7)
  
  # 5. Draw Color Gradient Legend
  graphics::par(mar = c(8, 1, 4, 3))
  legend_image <- grDevices::as.raster(matrix(rev(col_pal), ncol = 1))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(-1, 1))
  graphics::rasterImage(legend_image, 0, -1, 0.4, 1)
  
  # Add labels to the scale
  graphics::axis(4, at = c(-1, 0, 1), labels = c("-1", "0", "1"), las = 1, cex.axis = 0.8)
  graphics::text(1.3, 0, labels = "Correlation (r)", srt = 270, xpd = TRUE, font = 2)
  
  return(invisible(cor_mat))
}
