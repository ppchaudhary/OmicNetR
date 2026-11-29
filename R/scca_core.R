#' @title Align Multi-Omic Datasets
#' @description Ensures that X and Y matrices have matching samples in the exact same order.
#' @param X Matrix or data frame (Samples x Features).
#' @param Y Matrix or data frame (Samples x Features).
#' @return A list containing the aligned X and Y matrices.
#' @examples
#' set.seed(1)
#' d <- generate_dummy_omics(n_samples = 20, n_genes = 50, n_metabolites = 15)
#' al <- align_omics(d$X, d$Y[sample(nrow(d$Y)), ])
#' identical(rownames(al$X), rownames(al$Y))
#' @export
align_omics <- function(X, Y) {
  common_samples <- intersect(rownames(X), rownames(Y))
  
  if (length(common_samples) == 0) {
    stop("Error: No matching sample names found between X and Y. Check your rownames.")
  }
  
  message(paste("Successfully aligned", length(common_samples), "matching samples."))
  
  # Reorder and subset
  X_aligned <- as.matrix(X[common_samples, , drop = FALSE])
  Y_aligned <- as.matrix(Y[common_samples, , drop = FALSE])
  
  return(list(X = X_aligned, Y = Y_aligned))
}

#' @title Fit a Sparse Canonical Model (Sparse PLS, Canonical Mode)
#' @description Fits sparse partial least squares in canonical mode with
#'   \code{mixOmics::spls(mode = "canonical")}. This is a sparse canonical
#'   correlation-type method: each component maximises the covariance between a
#'   sparse linear combination of the columns of \code{X} and a sparse linear
#'   combination of the columns of \code{Y} (equivalently, canonical correlation
#'   with the within-block covariance matrices replaced by the identity).
#'   Variables are centred and scaled to unit variance inside \code{spls()}
#'   (\code{scale = TRUE}). The penalties are converted to the number of variables
#'   kept per component: \code{keepX = max(round(ncol(X) * (1 - penalty_X)), 1)}
#'   and \code{keepY = max(round(ncol(Y) * (1 - penalty_Y)), 1)}; the same values
#'   are used for every component. Requires the Bioconductor package 'mixOmics'.
#' @param X Normalised matrix for the first omics layer (samples x features),
#'   e.g. log-transformed normalised RNA-seq counts.
#' @param Y Normalised matrix for the second omics layer (samples x features),
#'   e.g. log-transformed normalised metabolite intensities.
#' @param n_components Number of components.
#' @param penalty_X Proportion of X variables set to zero on each component (0 to 1; larger is sparser).
#' @param penalty_Y Proportion of Y variables set to zero on each component (0 to 1; larger is sparser).
#' @return An object of class \code{"OmicNetR_sCCA"} (a named list) with:
#' \itemize{
#'   \item \code{canonical_correlations}: numeric vector, Pearson correlation between the X and Y latent variables (sample scores) of each component.
#'   \item \code{explained_variance}: list, proportion of variance of each block explained by each component, as returned by \code{spls()}.
#'   \item \code{keep}: list with the number of X and Y variables kept per component.
#'   \item \code{loadings}: list with matrices \code{X} and \code{Y} (feature weights) for each component.
#'   \item \code{variates}: list with matrices \code{X} and \code{Y} (sample scores) for each component.
#'   \item \code{penalties}: list with \code{penalty_X} and \code{penalty_Y} used to set sparsity.
#' }
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   fit$canonical_correlations
#'   fit$keep
#' }
#' @export
omic_scca <- function(X, Y, n_components = 2, penalty_X = 0.9, penalty_Y = 0.9) {
  
  if (!requireNamespace("mixOmics", quietly = TRUE)) {
    stop("Package 'mixOmics' is required. Please install it.")
  }
  
  # Calculate number of variables to keep
  keep_x <- max(round(ncol(X) * (1 - penalty_X)), 1)
  keep_y <- max(round(ncol(Y) * (1 - penalty_Y)), 1)
  
  message(paste("Model Optimization: Keeping", keep_x, "genes and", keep_y, "metabolites."))
  
  scca_result <- mixOmics::spls(
    X, Y, 
    ncomp = n_components, 
    mode = "canonical", 
    keepX = rep(keep_x, n_components), 
    keepY = rep(keep_y, n_components)
  )
  
  latent_cor <- vapply(seq_len(n_components), function(k)
    stats::cor(scca_result$variates$X[, k], scca_result$variates$Y[, k]), numeric(1))
  names(latent_cor) <- paste0("comp", seq_len(n_components))

  result_list <- list(
    canonical_correlations = latent_cor,
    explained_variance = scca_result$prop_expl_var,
    keep = list(X = keep_x, Y = keep_y),
    loadings = list(X = scca_result$loadings$X, Y = scca_result$loadings$Y),
    variates = list(X = scca_result$variates$X, Y = scca_result$variates$Y),
    penalties = list(penalty_X = penalty_X, penalty_Y = penalty_Y)
  )
  
  class(result_list) <- "OmicNetR_sCCA"
  return(result_list)
}

#' @title Convert Component Loadings to Network Edges
#' @description Generates a bipartite edge list from the loadings of one component.
#'   For every pair of an X variable and a Y variable with non-zero loadings on the
#'   selected component, the edge weight is the product of their two loadings.
#'   Edge weights describe joint contribution to that component; they are not
#'   pairwise correlations and do not imply direct molecular interactions.
#' @param scca_model The result object from omic_scca().
#' @param comp_select Which canonical component to use.
#' @param weight_threshold Minimum absolute product of weights to include an edge.
#' @return A \code{data.frame} of edges with one row per gene-metabolite pair passing the threshold, containing:
#' \itemize{
#'   \item \code{Gene}: character, feature name from X.
#'   \item \code{Metabolite}: character, feature name from Y.
#'   \item \code{Weight_Product}: numeric, product of the selected loadings (edge weight).
#'   \item \code{Interaction_Type}: character, \code{"Positive"} or \code{"Negative"} based on the sign of \code{Weight_Product}.
#' }
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   edges <- scca_to_network(fit, comp_select = 1, weight_threshold = 0.05)
#'   head(edges)
#' }
#' @export
scca_to_network <- function(scca_model, comp_select = 1, weight_threshold = 0.05) {
  
  
  u <- scca_model$loadings$X[, comp_select] 
  v <- scca_model$loadings$Y[, comp_select] 
  
  u_nonzero <- u[u != 0]
  v_nonzero <- v[v != 0]
  
  if(length(u_nonzero) == 0 | length(v_nonzero) == 0) {
    stop("No features selected. Try decreasing the penalty_X or penalty_Y.")
  }
  
  edges <- expand.grid(
    Gene = names(u_nonzero), 
    Metabolite = names(v_nonzero), 
    stringsAsFactors = FALSE
  )
  
  edges$Weight_Product <- u_nonzero[edges$Gene] * v_nonzero[edges$Metabolite]
  
  edges_filt <- edges[abs(edges$Weight_Product) >= weight_threshold, , drop = FALSE]
  
  
  edges_filt$Interaction_Type <- ifelse(edges_filt$Weight_Product > 0, "Positive", "Negative")
  
  return(edges_filt)
}
