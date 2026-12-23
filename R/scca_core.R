#' @title Align Multi-Omic Datasets
#' @description Keeps the samples present in both matrices and puts them in the same
#'   order. Sample identifiers are taken from the row names. Duplicated or missing
#'   sample identifiers are an error, because a duplicated identifier would otherwise
#'   be matched silently to its first occurrence.
#' @param X Matrix or data frame (samples x features).
#' @param Y Matrix or data frame (samples x features).
#' @return A list containing the aligned X and Y matrices.
#' @examples
#' set.seed(1)
#' d <- generate_dummy_omics(n_samples = 20, n_genes = 50, n_metabolites = 15)
#' al <- align_omics(d$X, d$Y[sample(nrow(d$Y)), ])
#' identical(rownames(al$X), rownames(al$Y))
#' @export
align_omics <- function(X, Y) {
  for (nm in c("X", "Y")) {
    ids <- rownames(get(nm))
    if (is.null(ids) || anyNA(ids) || any(ids == "")) {
      stop(sprintf("%s has missing sample identifiers: set unique row names before alignment.", nm))
    }
    dup <- unique(ids[duplicated(ids)])
    if (length(dup) > 0) {
      stop(sprintf("Duplicated sample identifiers in %s must be resolved before alignment: %s",
                   nm, paste(utils::head(dup, 20), collapse = ", ")),
           if (length(dup) > 20) sprintf(" (and %d more)", length(dup) - 20) else "")
    }
  }
  common_samples <- intersect(rownames(X), rownames(Y))
  if (length(common_samples) == 0) {
    stop("No matching sample names found between X and Y. Check your row names.")
  }
  message(paste("Aligned", length(common_samples), "matching samples."))
  X_aligned <- as.matrix(X[common_samples, , drop = FALSE])
  Y_aligned <- as.matrix(Y[common_samples, , drop = FALSE])
  list(X = X_aligned, Y = Y_aligned)
}

#' @title Fit a Sparse Canonical Model (Sparse PLS, Canonical Mode)
#' @description Fits sparse partial least squares in canonical mode with
#'   \code{mixOmics::spls(mode = "canonical")}. Each component maximises the
#'   covariance between a sparse linear combination of the columns of \code{X} and
#'   a sparse linear combination of the columns of \code{Y} (a sparse canonical
#'   correlation-type method in which the within-block covariance matrices are
#'   replaced by the identity). Variables are centred and scaled to unit variance
#'   inside \code{spls()} (\code{scale = TRUE}). The penalties are converted to the
#'   number of variables kept per component:
#'   \code{keepX = max(round(ncol(X) * (1 - penalty_X)), 1)} and
#'   \code{keepY = max(round(ncol(Y) * (1 - penalty_Y)), 1)}; the same values are
#'   used for every component. Requires the Bioconductor package 'mixOmics'.
#'
#'   Terminology: the unit-norm vectors used to compute the sample scores are PLS
#'   \emph{weight} vectors (often written u and v). mixOmics stores them as
#'   \code{$loadings}; OmicNetR returns them as \code{weights} and, for backward
#'   compatibility, also as \code{loadings}.
#' @param X Normalised matrix for the first omics layer (samples x features).
#' @param Y Normalised matrix for the second omics layer (samples x features).
#' @param n_components Number of components.
#' @param penalty_X Proportion of X variables set to zero on each component (0 to 1; larger is sparser).
#' @param penalty_Y Proportion of Y variables set to zero on each component (0 to 1; larger is sparser).
#' @return An object of class \code{"OmicNetR_sCCA"} (a named list) with:
#' \itemize{
#'   \item \code{canonical_correlations}: Pearson correlation between the X and Y sample scores of each component.
#'   \item \code{explained_variance}: proportion of variance of each block explained by each component, from \code{spls()}.
#'   \item \code{keep}: number of X and Y variables kept per component.
#'   \item \code{weights}: matrices \code{X} and \code{Y} of unit-norm weight vectors, one column per component.
#'   \item \code{loadings}: the same matrices as \code{weights} (kept for compatibility with version 0.1.x).
#'   \item \code{variates}: matrices \code{X} and \code{Y} of sample scores (latent variables).
#'   \item \code{penalties}: \code{penalty_X} and \code{penalty_Y}.
#'   \item \code{data}: the X and Y matrices the model was fitted to.
#'   \item \code{center}, \code{scale}: column means and standard deviations of X and Y, used by \code{project_scores()}.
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
  X <- as.matrix(X); Y <- as.matrix(Y)
  keep_x <- max(round(ncol(X) * (1 - penalty_X)), 1)
  keep_y <- max(round(ncol(Y) * (1 - penalty_Y)), 1)
  message(paste("Keeping", keep_x, "X variables and", keep_y, "Y variables per component."))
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
  w <- list(X = scca_result$loadings$X, Y = scca_result$loadings$Y)
  result_list <- list(
    canonical_correlations = latent_cor,
    explained_variance = scca_result$prop_expl_var,
    keep = list(X = keep_x, Y = keep_y),
    weights = w,
    loadings = w,
    variates = list(X = scca_result$variates$X, Y = scca_result$variates$Y),
    penalties = list(penalty_X = penalty_X, penalty_Y = penalty_Y),
    data = list(X = X, Y = Y),
    center = list(X = colMeans(X), Y = colMeans(Y)),
    scale = list(X = apply(X, 2, stats::sd), Y = apply(Y, 2, stats::sd))
  )
  class(result_list) <- "OmicNetR_sCCA"
  result_list
}

## internal: structure correlations of the selected variables of component k
.structure_cor <- function(scca_model, comp_select, sel_x, sel_y) {
  if (is.null(scca_model$data)) {
    stop("measure = \"structure\" needs the fitted data: refit the model with OmicNetR >= 0.2.0.")
  }
  tX <- scca_model$variates$X[, comp_select]; tY <- scca_model$variates$Y[, comp_select]
  list(x = as.vector(stats::cor(scca_model$data$X[, sel_x, drop = FALSE], tY)),
       y = as.vector(stats::cor(scca_model$data$Y[, sel_y, drop = FALSE], tX)))
}

#' @title Convert a Component into a Bipartite Edge List
#' @description For every pair of an X variable and a Y variable with non-zero weights
#'   on the selected component, computes an edge score and keeps the pairs whose
#'   absolute score reaches the threshold. Two scores are available:
#'   \itemize{
#'   \item \code{measure = "weight"} (default): the product of the two weights,
#'     \eqn{w_{ij} = u_{ik} v_{jk}}. Because both weight vectors have unit norm, a
#'     typical product is about \eqn{1/\sqrt{k_X k_Y}}, so the meaning of a fixed
#'     threshold depends on how many variables are kept.
#'   \item \code{measure = "structure"}: the product of structure correlations,
#'     \eqn{\mathrm{cor}(x_i, t_{Yk})\,\mathrm{cor}(y_j, t_{Xk})}, where
#'     \eqn{t_{Xk}} and \eqn{t_{Yk}} are the component's sample scores. It lies
#'     between -1 and 1 whatever the numbers of variables. In non-sparse PLS each
#'     weight is proportional to the first of these correlations, so the two scores
#'     rank pairs similarly; sparsity shrinks the weights.
#'   }
#'   Edge scores describe joint contribution to one component; they are not
#'   pairwise correlations and do not imply direct molecular interactions.
#'   \code{scca_permutation_test()} gives a permutation-based threshold for either score.
#' @param scca_model The result object from \code{omic_scca()}.
#' @param comp_select Which component to use.
#' @param weight_threshold Minimum absolute edge score to include an edge.
#' @param measure \code{"weight"} or \code{"structure"} (see Description).
#' @return A \code{data.frame} with one row per pair passing the threshold:
#'   \code{Gene} (X variable), \code{Metabolite} (Y variable), \code{Weight_Product},
#'   \code{Structure_Product} (when \code{measure = "structure"}) and
#'   \code{Interaction_Type} (\code{"Positive"} or \code{"Negative"}, from the sign of the
#'   chosen score). The column names \code{Gene} and \code{Metabolite} are kept for
#'   compatibility; any two layers can be used.
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   head(scca_to_network(fit, comp_select = 1, weight_threshold = 0.05))
#'   head(scca_to_network(fit, comp_select = 1, weight_threshold = 0.3, measure = "structure"))
#' }
#' @export
scca_to_network <- function(scca_model, comp_select = 1, weight_threshold = 0.05,
                            measure = c("weight", "structure")) {
  measure <- match.arg(measure)
  W <- if (!is.null(scca_model$weights)) scca_model$weights else scca_model$loadings
  u <- W$X[, comp_select]
  v <- W$Y[, comp_select]
  u_nonzero <- u[u != 0]
  v_nonzero <- v[v != 0]
  if (length(u_nonzero) == 0 || length(v_nonzero) == 0) {
    stop("No features selected. Try decreasing the penalty_X or penalty_Y.")
  }
  edges <- expand.grid(Gene = names(u_nonzero), Metabolite = names(v_nonzero),
                       stringsAsFactors = FALSE)
  edges$Weight_Product <- unname(u_nonzero[edges$Gene] * v_nonzero[edges$Metabolite])
  score <- edges$Weight_Product
  if (measure == "structure") {
    sc <- .structure_cor(scca_model, comp_select, names(u_nonzero), names(v_nonzero))
    rx <- stats::setNames(sc$x, names(u_nonzero)); ry <- stats::setNames(sc$y, names(v_nonzero))
    edges$Structure_Product <- unname(rx[edges$Gene] * ry[edges$Metabolite])
    score <- edges$Structure_Product
  }
  keep <- abs(score) >= weight_threshold
  edges <- edges[keep, , drop = FALSE]
  edges$Interaction_Type <- ifelse(score[keep] > 0, "Positive", "Negative")
  rownames(edges) <- NULL
  attr(edges, "measure") <- measure
  edges
}
