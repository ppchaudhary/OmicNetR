## Checks for deciding whether a component and its network can be interpreted.

## internal: refit with the settings of an existing fit
.refit <- function(fit, X, Y) {
  suppressMessages(omic_scca(X, Y, n_components = ncol(fit$variates$X),
                             penalty_X = fit$penalties$penalty_X,
                             penalty_Y = fit$penalties$penalty_Y))
}

## internal: weight matrix of a fit
.w <- function(fit) if (!is.null(fit$weights)) fit$weights else fit$loadings

#' @title Match a Component Between Two Fits
#' @description Finds the component of \code{new_fit} whose X weights are most
#'   correlated (in absolute value) with component \code{comp} of \code{ref_fit},
#'   and returns a copy of \code{new_fit} in which that component's weights and
#'   scores are multiplied by the sign that aligns them with the reference. Needed
#'   because component order can swap between fits when two components carry
#'   similar covariance, and because the sign of a component is arbitrary.
#' @param ref_fit,new_fit Results of \code{omic_scca()} on the same variables.
#' @param comp Component of \code{ref_fit} to match.
#' @return A list with \code{fit} (the sign-aligned \code{new_fit}), \code{component}
#'   (the matching component of \code{new_fit}) and \code{weight_cor} (absolute
#'   correlation of the X weights with the reference).
#' @export
match_component <- function(ref_fit, new_fit, comp = 1) {
  ref_u <- .w(ref_fit)$X[, comp]
  Wn <- .w(new_fit)
  common <- intersect(rownames(Wn$X), names(ref_u))
  cc <- apply(Wn$X[common, , drop = FALSE], 2, function(u) stats::cor(u, ref_u[common]))
  cc[is.na(cc)] <- 0
  k <- which.max(abs(cc)); s <- sign(cc[k]); if (s == 0) s <- 1
  for (nm in c("weights", "loadings")) if (!is.null(new_fit[[nm]])) {
    new_fit[[nm]]$X[, k] <- s * new_fit[[nm]]$X[, k]
    new_fit[[nm]]$Y[, k] <- s * new_fit[[nm]]$Y[, k]
  }
  new_fit$variates$X[, k] <- s * new_fit$variates$X[, k]
  new_fit$variates$Y[, k] <- s * new_fit$variates$Y[, k]
  list(fit = new_fit, component = unname(k), weight_cor = unname(abs(cc[k])))
}

## internal: does each reference edge recur with the same sign?
.recur <- function(ref_edges, new_edges, measure) {
  col <- if (measure == "structure") "Structure_Product" else "Weight_Product"
  key_r <- paste(ref_edges$Gene, ref_edges$Metabolite, sep = "\r")
  key_n <- paste(new_edges$Gene, new_edges$Metabolite, sep = "\r")
  m <- match(key_r, key_n)
  !is.na(m) & sign(new_edges[[col]][m]) == sign(ref_edges[[col]])
}

#' @title Edge Recurrence in an Independent Refit
#' @description Refits the model on new samples (for example an independent cohort),
#'   matches the component to the reference with \code{match_component()}, rebuilds
#'   the network with the same threshold and measure, and reports which reference
#'   edges recur with the same sign. This measures reproducibility of the network
#'   itself, as opposed to reproducibility of the underlying pairwise correlations.
#' @param ref_fit Reference result of \code{omic_scca()}.
#' @param ref_edges Edge list of \code{ref_fit} from \code{scca_to_network()}.
#' @param newX,newY Matrices of the new samples, with the same variables as the reference.
#' @param comp Component of \code{ref_fit} used for \code{ref_edges}.
#' @param threshold,measure As used for \code{ref_edges}.
#' @return A list with \code{recurs} (logical, one per reference edge), \code{n_recur},
#'   \code{new_edges}, \code{component} and \code{weight_cor} of the matched component,
#'   and the overlap of selected X and Y variables.
#' @export
edge_recurrence <- function(ref_fit, ref_edges, newX, newY, comp = 1,
                            threshold = 0.05, measure = c("weight", "structure")) {
  measure <- match.arg(measure)
  newX <- as.matrix(newX)[, rownames(.w(ref_fit)$X), drop = FALSE]
  newY <- as.matrix(newY)[, rownames(.w(ref_fit)$Y), drop = FALSE]
  mc <- match_component(ref_fit, .refit(ref_fit, newX, newY), comp)
  ne <- scca_to_network(mc$fit, comp_select = mc$component, weight_threshold = threshold, measure = measure)
  r <- .recur(ref_edges, ne, measure)
  sx <- function(f, k) rownames(.w(f)$X)[.w(f)$X[, k] != 0]
  sy <- function(f, k) rownames(.w(f)$Y)[.w(f)$Y[, k] != 0]
  list(recurs = r, n_recur = sum(r), n_ref = length(r), new_edges = ne,
       component = mc$component, weight_cor = mc$weight_cor,
       shared_X = length(intersect(sx(ref_fit, comp), sx(mc$fit, mc$component))),
       shared_Y = length(intersect(sy(ref_fit, comp), sy(mc$fit, mc$component))))
}

#' @title Subsampling Stability of Network Edges
#' @description Refits the model on subsamples of the samples, matches the component to
#'   the reference in each (\code{match_component()}), rebuilds the network with the same
#'   threshold and measure, and records how often each reference edge reappears with the
#'   same sign.
#' @param fit Reference result of \code{omic_scca()}; its data and settings are reused.
#' @param edges Edge list of \code{fit} from \code{scca_to_network()}.
#' @param comp Component used for \code{edges}.
#' @param threshold,measure As used for \code{edges}.
#' @param B Number of random subsamples.
#' @param frac Fraction of samples in each subsample (drawn without replacement).
#' @param subsets Optional matrix whose columns are the row indices of each subsample
#'   (for example \code{combn(n, n - 2)} for all leave-two-out subsets); overrides \code{B} and \code{frac}.
#' @param seed Random seed.
#' @return \code{edges} with columns \code{Selection_Frequency} and \code{Stability}
#'   (stable at >= 0.8, intermediate at 0.5 to < 0.8, unstable below 0.5), and attributes
#'   \code{component_swaps} (share of subsamples in which another component matched).
#' @export
edge_stability <- function(fit, edges, comp = 1, threshold = 0.05,
                           measure = c("weight", "structure"),
                           B = 500, frac = 0.8, subsets = NULL, seed = 1) {
  measure <- match.arg(measure)
  X <- fit$data$X; Y <- fit$data$Y
  if (is.null(X)) stop("edge_stability() needs a fit made with OmicNetR >= 0.2.0.")
  if (is.null(subsets)) {
    set.seed(seed)
    n <- nrow(X); m <- floor(frac * n)
    subsets <- vapply(seq_len(B), function(b) sort(sample.int(n, m)), integer(m))
  }
  hits <- matrix(FALSE, nrow(edges), ncol(subsets)); swaps <- logical(ncol(subsets))
  for (b in seq_len(ncol(subsets))) {
    idx <- subsets[, b]
    mc <- match_component(fit, .refit(fit, X[idx, , drop = FALSE], Y[idx, , drop = FALSE]), comp)
    swaps[b] <- mc$component != comp
    ne <- scca_to_network(mc$fit, comp_select = mc$component, weight_threshold = threshold, measure = measure)
    hits[, b] <- .recur(edges, ne, measure)
  }
  edges$Selection_Frequency <- rowMeans(hits)
  edges$Stability <- cut(edges$Selection_Frequency, c(-Inf, 0.5, 0.8, Inf),
                         labels = c("unstable (<0.5)", "intermediate (0.5-0.8)", "stable (>=0.8)"),
                         right = FALSE)
  attr(edges, "component_swaps") <- mean(swaps)
  edges
}

#' @title Permutation Test and Permutation-Based Edge Thresholds
#' @description Permutes the rows of Y relative to X, which breaks every cross-layer
#'   pairing while keeping the structure within each layer, refits the model with the
#'   same settings, and records for component 1 (i) the absolute correlation between
#'   the X and Y sample scores and (ii) the largest absolute edge score for each
#'   measure. The p-value compares the observed score correlation with its null
#'   distribution. The edge thresholds are the chosen quantile of the null maxima: an
#'   edge above them is larger than the largest edge of most permuted networks.
#' @param fit Result of \code{omic_scca()}; its data and settings are reused.
#' @param n_perm Number of permutations.
#' @param quantile Quantile of the null maxima used as the edge threshold.
#' @param seed Random seed.
#' @return A list with \code{observed}, \code{null} (null score correlations),
#'   \code{p_value}, \code{null_max_weight}, \code{null_max_structure} and
#'   \code{threshold} (a named vector with \code{weight} and \code{structure}).
#' @export
scca_permutation_test <- function(fit, n_perm = 1000, quantile = 0.95, seed = 1) {
  X <- fit$data$X; Y <- fit$data$Y
  if (is.null(X)) stop("scca_permutation_test() needs a fit made with OmicNetR >= 0.2.0.")
  obs <- abs(unname(fit$canonical_correlations[1]))
  set.seed(seed)
  res <- vapply(seq_len(n_perm), function(p) {
    Yp <- Y[sample.int(nrow(Y)), , drop = FALSE]; rownames(Yp) <- rownames(Y)
    fp <- .refit(fit, X, Yp)
    e <- scca_to_network(fp, 1, weight_threshold = 0, measure = "structure")
    c(abs(unname(fp$canonical_correlations[1])), max(abs(e$Weight_Product)), max(abs(e$Structure_Product)))
  }, numeric(3))
  out <- list(observed = obs, null = res[1, ], p_value = (1 + sum(res[1, ] >= obs)) / (1 + n_perm),
              null_max_weight = res[2, ], null_max_structure = res[3, ],
              threshold = c(weight = unname(stats::quantile(res[2, ], quantile)),
                            structure = unname(stats::quantile(res[3, ], quantile))))
  class(out) <- "OmicNetR_permutation"
  out
}

#' @title Project New Samples onto a Fitted Component
#' @description Centres and scales new X and Y data with the means and standard
#'   deviations of the data the model was fitted to (as \code{spls()} does internally)
#'   and multiplies them by the fitted weights, giving out-of-sample scores.
#' @param fit Result of \code{omic_scca()}.
#' @param newX,newY Matrices of new samples with the same variables.
#' @param comp Component to project on.
#' @return A data frame of scores \code{t_X}, \code{t_Y}, with the correlation
#'   between them as attribute \code{"correlation"} (a \code{cor.test} result).
#' @export
project_scores <- function(fit, newX, newY, comp = 1) {
  W <- .w(fit)
  zs <- function(new, block) {
    v <- rownames(W[[block]])
    new <- as.matrix(new)[, v, drop = FALSE]
    sweep(sweep(new, 2, fit$center[[block]][v]), 2, fit$scale[[block]][v], "/")
  }
  tX <- as.vector(zs(newX, "X") %*% W$X[, comp])
  tY <- as.vector(zs(newY, "Y") %*% W$Y[, comp])
  out <- data.frame(t_X = tX, t_Y = tY, row.names = rownames(newX))
  attr(out, "correlation") <- stats::cor.test(tX, tY)
  out
}

#' @title Plot the Sample Scores of a Component
#' @description Scatter plot of the X sample score against the Y sample score of one
#'   component, optionally coloured by a grouping variable (for example disease
#'   status, genotype or treatment), to show which variation the component, and hence
#'   its network, captures.
#' @param fit Result of \code{omic_scca()}.
#' @param comp Component to plot.
#' @param group Optional factor or character vector, one value per sample.
#' @param layer_names Names of the X and Y layers, used in the axis labels.
#' @param col Optional colours, one per group level.
#' @return The scores and groups as a data frame (invisibly).
#' @examples
#' if (requireNamespace("mixOmics", quietly = TRUE)) {
#'   set.seed(1)
#'   d <- generate_dummy_omics(n_samples = 30, n_genes = 60, n_metabolites = 20, n_linked = 5)
#'   fit <- omic_scca(d$X, d$Y, n_components = 2, penalty_X = 0.8, penalty_Y = 0.5)
#'   plot_scores(fit, comp = 1, group = d$metadata$Group)
#' }
#' @export
plot_scores <- function(fit, comp = 1, group = NULL, layer_names = c("X", "Y"), col = NULL) {
  tX <- fit$variates$X[, comp]; tY <- fit$variates$Y[, comp]
  g <- if (is.null(group)) factor(rep("all", length(tX))) else factor(group)
  if (is.null(col)) col <- grDevices::hcl.colors(nlevels(g), "Dark 3")
  graphics::plot(tX, tY, pch = 21, bg = col[as.integer(g)], col = "grey30",
                 xlab = paste0(layer_names[1], " score, component ", comp),
                 ylab = paste0(layer_names[2], " score, component ", comp),
                 main = sprintf("Component %d: r = %.2f", comp, stats::cor(tX, tY)))
  if (nlevels(g) > 1) graphics::legend("topleft", levels(g), pt.bg = col, pch = 21, bty = "n")
  invisible(data.frame(t_X = tX, t_Y = tY, group = g))
}
