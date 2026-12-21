#' LEMUR analysis for neighborhoods on predicted gene differential
#' expression with conformal methods
#'
#' Runs a LEMUR analysis, identifies differential-expression neighborhoods,
#' and applies conformal procedures to a set of genes of interest.
#' The cells are split into annotator, training, calibration and test sets,
#' stratified on the covariates of the LEMUR design formula. LEMUR is fitted
#' on the annotator set and the other sets are projected on this fit. The
#' results are added to the input \code{SingleCellExperiment}, which is
#' returned with its original data and annotations preserved.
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
#' @param test_fraction_lemur Fraction of the annotator cells (D1) used as
#' the LEMUR test set.
#' @param cp_test_frac Fraction of all cells forming the conformal test set
#' (D4).
#' @param cp_train_frac Fraction of all cells forming the training set of
#' the classifiers (D2).
#' @param cp_cal_frac Fraction of all cells forming the calibration set
#' (D3). The other cells form the annotator set (D1) on which LEMUR is
#' fitted, so \code{cp_test_frac + cp_train_frac + cp_cal_frac} must be
#' smaller than 1.
#' @param cp_alpha Error level of the conformal procedures, in (0, 1): target
#' false discovery rate for conformal selection and miscoverage level for
#' conformal clustering (target coverage \eqn{1 - \alpha}{1 - cp_alpha}).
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
#' \code{\link[BiocParallel:SerialParam-class]{SerialParam}()}.
#' @param verbose Logical indicating whether to display progress information.
#'
#' @return The input \code{SingleCellExperiment} with its original assays,
#' \code{rowData}, \code{colData} and reduced dimensions retained, enriched
#' with:
#' \describe{
#' \item{\code{colData(sce)$conformeR_split}}{Factor with levels
#' \code{"annot"}, \code{"train"}, \code{"cal"} and \code{"test"} giving
#' the set each cell was assigned to (D1 to D4). Conformal results are only
#' defined for test cells.}
#' \item{\code{reducedDim(sce, "LEMUR")}}{The aligned LEMUR embedding
#' (cells x \code{n_embedding}).}
#' \item{\code{reducedDim(sce, "LEMUR_aligned_UMAP")}}{UMAP of the LEMUR
#' embedding after Harmony alignment.}
#' \item{\code{altExp(sce, "conformeR")}}{A \code{SingleCellExperiment}
#' with one row per gene of interest and the same columns as \code{sce}.
#' Its assays are:
#' \describe{
#' \item{\code{DE}}{Numeric, the LEMUR predicted differential expression
#' for every cell.}
#' \item{\code{lemur_neighborhood}}{Logical, \code{TRUE} if the test cell
#' belongs to the LEMUR differential-expression neighborhood of the gene.}
#' \item{\code{conf_selection}}{Logical, \code{TRUE} if the test cell is
#' selected by conformal selection (only if
#' \code{"conf_selection"} is in \code{what}).}
#' \item{\code{conf_clustering_inside}, \code{conf_clustering_outside}}{
#' Logical, \code{TRUE} if the label "inside the neighborhood"
#' (respectively "outside") belongs to the conformal prediction set of the
#' test cell (only if \code{"conf_clustering"} is in \code{what}).}
#' \item{\code{conf_set_size}}{Integer in \{0, 1, 2\}, the size of the
#' conformal clustering prediction set.}
#' }
#' All logical and set-size assays are \code{NA} for annotator, training
#' and calibration cells. The \code{rowData} contains the LEMUR neighborhood
#' statistics of the test set (prefixed with \code{lemur_}), the number of
#' cells in the LEMUR neighborhood (\code{n_lemur_neighborhood}), the number
#' of conformally selected cells (\code{n_conf_selection}), the score
#' quantile of conformal clustering (\code{conf_quantile}) and
#' \code{cp_alpha}.}
#' \item{\code{metadata(sce)$conformeR}}{A list with the analysis
#' parameters, the contrast and the number of cells in each split.}
#' }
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
    cp_test_frac = 0.5, cp_train_frac = 0.15, cp_cal_frac = 0.15,
    cp_alpha = 0.05, genes_of_interest,
    what = c("conf_selection", "conf_clustering"),
    BPPARAM = BiocParallel::SerialParam(), verbose = TRUE
) {
    .check_conformeR_args(
        sce, design_lemur, contrast_column, contrast_levels, n_embedding,
        use_assay, test_fraction_lemur, cp_test_frac, cp_train_frac,
        cp_cal_frac, cp_alpha, genes_of_interest, what, BPPARAM, verbose
    )
    genes_of_interest <- unique(genes_of_interest)
    out <- lemur_wf(
        sce, design_lemur, contrast_column, contrast_levels, n_embedding,
        use_assay, test_fraction_lemur, cp_test_frac, cp_train_frac,
        cp_cal_frac, verbose = verbose
    )
    .check_calibration_size(ncol(out$pred_cal), cp_alpha, what)
    if (verbose) {
    message(
        "Running conformal procedures on ", length(genes_of_interest),
        " gene(s)."
    )
    }
    chunk_results <- BiocParallel::bplapply(
        .make_chunk_inputs(out, genes_of_interest), .run_conformal_chunk,
        what = what, alpha = cp_alpha, BPPARAM = BPPARAM
    )
    params <- list(
        design_lemur = design_lemur, contrast_column = contrast_column,
        contrast = out$contrast, n_embedding = n_embedding,
        use_assay = use_assay, test_fraction_lemur = test_fraction_lemur,
        cp_test_frac = cp_test_frac, cp_train_frac = cp_train_frac,
        cp_cal_frac = cp_cal_frac, cp_alpha = cp_alpha, what = what,
        genes_of_interest = genes_of_interest
    )
    .build_conformer_sce(
        sce, out, dplyr::bind_rows(chunk_results), genes_of_interest, params
    )
}

#' Inputs of the parallel workers: the four sets restricted to a chunk of
#' genes and the annotator neighborhoods encoded as logical vectors
#' @noRd
.make_chunk_inputs <- function(out, genes, chunk_size = 5) {
    chunks <- split(genes, ceiling(seq_along(genes) / chunk_size))
    annot_cells <- colnames(out$pred_annot)
    lapply(chunks, \(g) list(
        pred_annot = out$pred_annot[g, ],
        pred_train = out$pred_train[g, ],
        pred_cal = out$pred_cal[g, ],
        pred_test = out$pred_test[g, ],
        nei_annot = .nei_as_logical(out$nei_annot, g, annot_cells)
    ))
}

#' Run the conformal procedures on one chunk of genes (parallel worker)
#' @noRd
.run_conformal_chunk <- function(x, what, alpha) {
    conformal_lemur(
        x$pred_annot, x$pred_train, x$pred_cal, x$pred_test, x$nei_annot,
        what = what, alpha = alpha, return_cq = TRUE
    )
}
