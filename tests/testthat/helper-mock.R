# Helper: lightweight stand-in for a `lemur::LemurFit` object.
#
# Builds an object that behaves like a SingleCellExperiment but additionally
# exposes an `$embedding` accessor returning an (n_embedding x n_cells)
# numeric matrix. The embedding is stored as a reducedDim, so it is subset
# together with the cells (as for a real LEMUR fit).
requireNamespace("SingleCellExperiment", quietly = TRUE)

methods::setClass("MockLemurFit", contains = "SingleCellExperiment")

methods::setMethod("$", "MockLemurFit", function(x, name) {
  if (identical(name, "embedding")) {
    return(t(SingleCellExperiment::reducedDim(x, "mock_embedding")))
  }
  callNextMethod()
})

#' Build a small mock LEMUR-like fit for unit tests.
#'
#' @param n_genes Number of genes (rows of the "DE" assay).
#' @param n_cells Number of cells (columns).
#' @param n_embedding Number of embedding dimensions.
#' @param seed RNG seed, for reproducibility.
#' @param cell_prefix Prefix of the cell names.
#' @return A `MockLemurFit` object with a `"DE"` assay, an `$embedding`
#'   accessor and the `"fit_umap"` / `"fit_al_umap"` reducedDims added by
#'   `lemur_wf()`.
make_mock_lemur_fit <- function(
    n_genes = 4, n_cells = 30, n_embedding = 3,
    seed = 1, cell_prefix = "cell"
) {
  set.seed(seed)
  gene_names <- paste0("gene", seq_len(n_genes))
  cell_names <- paste0(cell_prefix, seq_len(n_cells))

  de_mat <- matrix(
    stats::rnorm(n_genes * n_cells),
    nrow = n_genes, ncol = n_cells,
    dimnames = list(gene_names, cell_names)
  )
  embed_mat <- matrix(
    stats::rnorm(n_embedding * n_cells),
    nrow = n_cells, ncol = n_embedding,
    dimnames = list(cell_names, paste0("dim", seq_len(n_embedding)))
  )
  umap <- function() {
    matrix(stats::rnorm(n_cells * 2, sd = 2),
           nrow = n_cells, ncol = 2,
           dimnames = list(cell_names, c("UMAP1", "UMAP2"))
    )
  }

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(DE = de_mat),
    reducedDims = list(
      mock_embedding = embed_mat,
      fit_umap = umap(),
      fit_al_umap = umap()
    )
  )
  methods::new("MockLemurFit", sce)
}

#' Build a mock neighborhood data frame encoded as logical vectors, as
#' consumed by `conformal_lemur()` / `train_classifier()` (i.e. after
#' `.nei_as_logical()`).
#'
#' @param gene_names Character vector of gene names.
#' @param cell_names Character vector of cell names (sets neighborhood length).
#' @param frac_in Fraction of cells assigned to the neighborhood for each gene.
#' @param seed RNG seed.
#' @return A data frame with a `name` column and a list-column `neighborhood`
#'   of logical vectors, one per gene, each with both `TRUE` and `FALSE`
#'   entries so downstream binomial classifiers always see two classes.
make_mock_neighborhoods <- function(gene_names, cell_names, frac_in = 0.5, seed = 2) {
  set.seed(seed)
  n_cells <- length(cell_names)
  neighborhood <- lapply(seq_along(gene_names), function(i) {
    in_nei <- rep(FALSE, n_cells)
    n_in <- max(1, min(n_cells - 1, round(frac_in * n_cells)))
    in_nei[sample.int(n_cells, n_in)] <- TRUE
    in_nei
  })
  df <- data.frame(name = gene_names, stringsAsFactors = FALSE)
  df$neighborhood <- neighborhood
  df
}

#' Build a mock neighborhood table in the raw `lemur::find_de_neighborhoods()`
#' format: `neighborhood` holds, per gene, a *character vector of cell names*,
#' plus some scalar statistics columns.
make_mock_lemur_neighborhoods <- function(gene_names, cell_names, seed = 3) {
  set.seed(seed)
  df <- data.frame(
    name = gene_names,
    n_cells = NA_integer_,
    pval = stats::runif(length(gene_names)),
    adj_pval = stats::runif(length(gene_names)),
    stringsAsFactors = FALSE
  )
  df$neighborhood <- lapply(gene_names, function(g) {
    sample(cell_names, size = round(0.5 * length(cell_names)))
  })
  df$n_cells <- lengths(df$neighborhood)
  df
}

#' Build a small synthetic SingleCellExperiment for `data_processing()` tests.
#'
#' @param n_cells Number of cells.
#' @param seed RNG seed.
make_mock_sce_for_split <- function(n_cells = 120, seed = 42) {
  set.seed(seed)
  counts <- matrix(
    stats::rpois(10 * n_cells, lambda = 5),
    nrow = 10, ncol = n_cells,
    dimnames = list(paste0("gene", 1:10), paste0("cell", seq_len(n_cells)))
  )
  col_data <- S4Vectors::DataFrame(
    replicate_id = factor(rep(paste0("rep", 1:3), length.out = n_cells)),
    obs_condition = factor(rep(c("treated", "control"), length.out = n_cells)),
    cell_type = factor(rep(c("A", "B"), length.out = n_cells))
  )
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts),
    colData = col_data
  )
}

#' Build a mock `lemur_wf()` output: the full fit, a contrast, the
#' train / cal / test subsets and their raw LEMUR neighborhoods.
#'
#' @param n_genes Number of genes.
#' @param n_cells Number of cells.
#' @param n_test Number of test cells.
#' @param seed RNG seed.
make_mock_lemur_wf_output <- function(
    n_genes = 2, n_cells = 120, n_test = 40,
    seed = 1
) {
  full <- make_mock_lemur_fit(
    n_genes = n_genes, n_cells = n_cells,
    n_embedding = 3, seed = seed
  )
  set.seed(seed)
  n_rest <- n_cells - n_test
  n_cal <- round(n_rest / 4)
  n_train <- round(n_rest / 4)
  split <- sample(rep(
    c("annot", "train", "cal", "test"),
    c(n_rest - n_train - n_cal, n_train, n_cal, n_test)
  ))
  sets <- c(annot = "annot", train = "train", cal = "cal", test = "test")
  preds <- lapply(sets, function(s) full[, split == s])
  mock_umap <- function(x) {
    matrix(stats::rnorm(nrow(x) * 2), ncol = 2,
           dimnames = list(rownames(x), c("UMAP1", "UMAP2"))
    )
  }
  neis <- list(
    nei_annot = make_mock_lemur_neighborhoods(
      rownames(full), colnames(preds$annot), seed = seed + 1
    ),
    nei_test = make_mock_lemur_neighborhoods(
      rownames(full), colnames(preds$test), seed = seed + 2
    )
  )
  c(
    list(
      fit = .combine_lemur_preds(preds, umap_fun = mock_umap),
      lemur_fit = preds$annot,
      contrast = quote(cond(condition = "b") - cond(condition = "a"))
    ),
    stats::setNames(preds, paste0("pred_", names(preds))),
    neis
  )
}

#' Run the real conformal procedures on a mock `lemur_wf()` output
run_mock_conformal <- function(out, genes, what, alpha = 0.1, ...) {
  suppressWarnings(conformal_lemur(
    out$pred_annot, out$pred_train, out$pred_cal, out$pred_test,
    .nei_as_logical(out$nei_annot, genes, colnames(out$pred_annot)),
    what = what, alpha = alpha, ...
  ))
}

#' Build a mock `conformeR()` return value (an enriched SingleCellExperiment)
#' for the `plotter_*` and output tests.
#'
#' The mock LEMUR workflow output is passed through the real conformal
#' procedures (`conformal_lemur()`) and the real output builder
#' (`.build_conformer_sce()`), so its structure matches what `conformeR()`
#' returns.
#'
#' @param n_genes Number of genes.
#' @param n_cells Number of cells.
#' @param n_test Number of test cells.
#' @param what Conformal procedure(s) to run.
#' @param seed RNG seed.
make_mock_conformer_output <- function(
    n_genes = 2, n_cells = 120, n_test = 40,
    what = c("conf_selection", "conf_clustering"), seed = 1
) {
  out <- make_mock_lemur_wf_output(n_genes, n_cells, n_test, seed)
  genes <- rownames(out$fit)
  conf <- run_mock_conformal(out, genes, what, return_cq = TRUE)
  cells <- paste0("cell", seq_len(n_cells))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(
      logcounts = SummarizedExperiment::assay(out$fit, "DE")[
        , cells, drop = FALSE
      ]
    ),
    colData = S4Vectors::DataFrame(
      condition = rep(c("a", "b"), length.out = n_cells),
      row.names = cells
    )
  )
  .build_conformer_sce(
    sce, out, conf, genes,
    list(cp_alpha = 0.1, what = what, genes_of_interest = genes)
  )
}
