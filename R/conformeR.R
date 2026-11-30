#' LEMUR analysis for neighborhoods on predicted gene differential
#' expression with conformal methods
#'
#' Runs a LEMUR analysis, identifies differential-expression neighborhoods,
#' and applies conformal procedures to a set of genes of interest.
#' The data are split into training, calibration, and test sets based on the
#' covariates specified in the LEMUR design formula. The results are added
#' to the input \code{SingleCellExperiment}, which is returned with its
#' original data and annotations preserved.
#'
#' The conformal procedures are applied to a subset of genes of
#' interest. Genes are processed in chunks of five, which are distributed
#' over the workers of \code{BPPARAM}.
#'
#' @section Interpretation of \code{cp_alpha}:
#' \code{cp_alpha} is an error level, not a coverage level: the target
#' coverage is \eqn{1 - \alpha}{1 - cp_alpha}.
#' \describe{
#' \item{Conformal selection}{\code{cp_alpha} is the target false discovery
#' rate (FDR). Conformal p-values are computed for every test cell and the
#' Benjamini-Hochberg procedure is applied at level \code{cp_alpha}. The
#' expected proportion of selected cells that do not truly belong to the
#' LEMUR neighborhood is at most \code{cp_alpha}. With
#' \code{cp_alpha = 0.05}, at most 5 percent of the selected cells are
#' expected to be false inclusions.}
#' \item{Conformal clustering}{\code{cp_alpha} is the miscoverage level of
#' the prediction sets. For a new cell, the prediction set (inside and/or
#' outside the neighborhood) contains the true neighborhood label with
#' probability at least \eqn{1 - \alpha}{1 - cp_alpha} (marginal coverage).
#' With \code{cp_alpha = 0.05}, the prediction sets have 95 percent coverage.}
#' }
#' Smaller values of \code{cp_alpha} give more conservative results: fewer
#' selected cells and larger (more often ambiguous) prediction sets.
#'
#' @param sce A \code{SingleCellExperiment} object containing the single-cell
#' expression data. It must have unique, non-missing row and column names.
#' @param design_lemur A formula specifying the design used by LEMUR. All
#' variables must be columns of \code{colData(sce)} and
#' \code{contrast_column} must be one of them.
#' @param contrast_column A column name of \code{colData(sce)} specifying
#' the comparison used for differential-expression testing in LEMUR.
#' @param contrast_levels \code{NULL} or a character vector of length two,
#' \code{c(level_of_interest, reference_level)}. Required when
#' \code{contrast_column} has more than two levels.
#' @param n_embedding Number of dimensions in the LEMUR embedding.
#' @param use_assay Character string specifying the assay to use.
#' @param test_fraction_lemur Fraction of cells used as the LEMUR test set.
#' @param cp_train_frac Fraction of cells used for conformal training (the
#' remaining cells form the conformal test set).
#' @param cp_cal_frac Fraction of the training cells set aside for conformal
#' calibration.
#' @param cp_alpha Error level of the conformal procedures, in (0, 1): target
#' false discovery rate for conformal selection and miscoverage level for
#' conformal clustering (target coverage \eqn{1 - \alpha}{1 - cp_alpha}).
#' See the section \emph{Interpretation of \code{cp_alpha}}.
#' @param genes_of_interest Character vector containing the names of genes
#' to include in the conformal analysis. They need to correspond to the
#' row names of \code{sce}.
#' @param what Character vector specifying the conformal procedure(s) to run:
#' \code{"conf_selection"}, \code{"conf_clustering"}, or both.
#' @param BPPARAM A
#' \code{\link[BiocParallel:BiocParallelParam-class]{BiocParallelParam}}
#' object
#' specifying the parallel back-end used to process the gene chunks.
#' Defaults to
#' \code{\link[BiocParallel:SerialParam-class]{SerialParam}()}. Use, e.g.,
#' \code{MulticoreParam()} on Linux/macOS or \code{SnowParam()} on Windows.
#' @param verbose Logical indicating whether to display progress information.
#'
#' @return The input \code{SingleCellExperiment} with its original assays,
#' \code{rowData}, \code{colData} and reduced dimensions retained, enriched
#' with:
#' \describe{
#' \item{\code{colData(sce)$conformeR_split}}{Factor with levels
#' \code{"train"}, \code{"cal"} and \code{"test"} giving the set each cell
#' was assigned to. Conformal results are only defined for test cells.}
#' \item{\code{reducedDim(sce, "LEMUR")}}{The aligned LEMUR embedding
#' (cells x \code{n_embedding}).}
#' \item{\code{reducedDim(sce, "LEMUR_UMAP")}, \code{reducedDim(sce,
#' "LEMUR_aligned_UMAP")}}{UMAPs of the LEMUR embedding before and after
#' Harmony alignment.}
#' \item{\code{altExp(sce, "conformeR")}}{A \code{SingleCellExperiment}
#' with one row per gene of interest and the same columns as \code{sce}.
#' Its assays are:
#' \describe{
#' \item{\code{DE}}{Numeric, the LEMUR predicted differential expression
#' for every cell.}
#' \item{\code{lemur_neighborhood}}{Logical, \code{TRUE} if the test cell
#' belongs to the LEMUR differential-expression neighborhood of the gene.}
#' \item{\code{conf_selection}}{Logical, \code{TRUE} if the test cell is
#' selected by conformal selection, i.e. confidently belongs to the
#' neighborhood at FDR level \code{cp_alpha} (only if
#' \code{"conf_selection"} is in \code{what}).}
#' \item{\code{conf_clustering_inside}, \code{conf_clustering_outside}}{
#' Logical, \code{TRUE} if the label "inside the neighborhood"
#' (respectively "outside") belongs to the conformal prediction set of the
#' test cell (only if \code{"conf_clustering"} is in \code{what}).}
#' \item{\code{conf_set_size}}{Integer in \{0, 1, 2\}, the size of the
#' conformal clustering prediction set. Size 1 means an unambiguous
#' assignment; sizes 0 and 2 mean the assignment is ambiguous at level
#' \code{cp_alpha}.}
#' }
#' All logical and set-size assays are \code{NA} for training and
#' calibration cells. The \code{rowData} contains the LEMUR neighborhood
#' statistics of the test set (prefixed with \code{lemur_}), the number of
#' cells in the LEMUR neighborhood (\code{n_lemur_neighborhood}), the number
#' of conformally selected cells (\code{n_conf_selection}), the score
#' quantile of conformal clustering (\code{conf_quantile}) and
#' \code{cp_alpha}.}
#' \item{\code{metadata(sce)$conformeR}}{A list with the analysis
#' parameters, the contrast and the number of cells in each split.}
#' }
#' Because all results are stored in the object, they stay synchronized when
#' the object is subset.
#'
#' @seealso \code{\link{plotter_conformal_selection}},
#' \code{\link{plotter_conformal_clustering}}, \code{\link[lemur]{lemur}}
#'
#' @examples
#' data("sce_reduced")
#' sce_conformer <- conformeR(sce_reduced,
#'     design_lemur = ~ patient_id + condition,
#'     contrast_column = "condition",
#'     n_embedding = 15,
#'     genes_of_interest = c(
#'         "ENSG00000163453",
#'         "ENSG00000163734"
#'     )
#' )
#' sce_conformer
#' ## conformal results
#' SingleCellExperiment::altExp(sce_conformer, "conformeR")
#' SummarizedExperiment::rowData(
#'     SingleCellExperiment::altExp(sce_conformer, "conformeR")
#' )
#' ## number of conformally selected test cells per gene
#' rowSums(SummarizedExperiment::assay(
#'     SingleCellExperiment::altExp(sce_conformer, "conformeR"),
#'     "conf_selection"
#' ), na.rm = TRUE)
#'
#' @export

conformeR <- function(
    sce, design_lemur = ~1, contrast_column, contrast_levels = NULL,
    n_embedding = 60, use_assay = "logcounts", test_fraction_lemur = 0.2,
    cp_train_frac = 0.5, cp_cal_frac = 0.25, cp_alpha = 0.05,
    genes_of_interest, what = c("conf_selection", "conf_clustering"),
    BPPARAM = BiocParallel::SerialParam(), verbose = TRUE
) {
    .check_conformeR_args(
    sce, design_lemur, contrast_column, contrast_levels, n_embedding,
    use_assay, test_fraction_lemur, cp_train_frac, cp_cal_frac,
    cp_alpha, genes_of_interest, what, BPPARAM, verbose
    )
    genes_of_interest <- unique(genes_of_interest)
    out <- lemur_wf(
    sce, design_lemur, contrast_column, contrast_levels, n_embedding,
    use_assay, test_fraction_lemur, cp_train_frac, cp_cal_frac,
    verbose = verbose
    )
    .check_calibration_size(ncol(out$pred_cal), cp_alpha, what)
    chunks <- split(
    genes_of_interest, ceiling(seq_along(genes_of_interest) / 5))
    chunk_inputs <- lapply(chunks, \(genes) list(
    pred_train = out$pred_train[genes, ],
    pred_cal = out$pred_cal[genes, ],
    pred_test = out$pred_test[genes, ],
    nei_train = .nei_as_logical(out$nei_train, genes, colnames(out$pred_train)),
    nei_cal = .nei_as_logical(out$nei_cal, genes, colnames(out$pred_cal))
    ))
    if (verbose) {
        message(
            "Running conformal procedures on ", length(genes_of_interest),
            " gene(s)."
        )
    }
    chunk_results <- BiocParallel::bplapply(
    chunk_inputs, .run_conformal_chunk,
    what = what, alpha = cp_alpha, BPPARAM = BPPARAM)
    conf_results <- dplyr::bind_rows(chunk_results)
    params <- list(
    design_lemur = design_lemur, contrast_column = contrast_column,
    contrast = out$contrast, n_embedding = n_embedding,
    use_assay = use_assay, test_fraction_lemur = test_fraction_lemur,
    cp_train_frac = cp_train_frac, cp_cal_frac = cp_cal_frac,
    cp_alpha = cp_alpha, what = what,
    genes_of_interest = genes_of_interest)
    .build_conformer_sce(sce, out, conf_results, genes_of_interest, params)
}

#' Run the conformal procedures on one chunk of genes (parallel worker)
#' @noRd
.run_conformal_chunk <- function(x, what, alpha) {
    conformal_lemur(
        x$pred_train, x$pred_cal, x$pred_test, x$nei_train, x$nei_cal,
        what = what, alpha = alpha, return_cq = TRUE
    )
}
