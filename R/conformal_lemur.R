#' Apply conformal procedures to LEMUR neighborhoods
#'
#' Fits gene-specific annotators on the LEMUR neighborhoods of the annotator
#' set (D1). Neighborhood labels are sampled from the annotators on the
#' training (D2) and calibration (D3) sets. Gene-specific classifiers are
#' trained on the noisy labels of D2, and calibrated on the noisy labels of
#' D3 with conformal procedures applied to the test set (D4). Two procedures
#' are available: conformal clustering and conformal selection.
#'
#' @param pred_annot An annotator \code{SingleCellExperiment} object (LEMUR
#'   fit) with a \code{"DE"} assay and a LEMUR embedding.
#' @param pred_train A training \code{SingleCellExperiment} object (projected
#'   on the LEMUR fit).
#' @param pred_cal A calibration \code{SingleCellExperiment} object.
#' @param pred_test A test \code{SingleCellExperiment} object.
#' @param nei_annot A data frame containing the LEMUR neighborhoods for the
#'   annotator data. Output of `lemur::find_de_neighborhood`.
#' @param what Character vector specifying which conformal procedures to run.
#'   Can contain \code{"conf_clustering"}, \code{"conf_selection"}, or both.
#' @param alpha Error level in (0, 1): miscoverage level of the conformal
#'   clustering prediction sets (coverage \eqn{1 - \alpha}) and target false
#'   discovery rate of the Benjamini-Hochberg procedure used by conformal
#'   selection.
#' @param return_cq logical specifying whether score quantile
#'   for conformal clustering should be returned
#'   (for article simulations only)
#'
#' @return A data frame containing the conformal results. If
#'   \code{what = "conf_clustering"}, the output contains the conformal
#'   clustering prediction sets. If \code{what = "conf_selection"}, it
#'   contains the conformal selection results. If both procedures are
#'   requested, the results are joined by gene and cell.
#' @noRd
conformal_lemur <- function(
    pred_annot, pred_train, pred_cal, pred_test, nei_annot, what, alpha,
    return_cq = FALSE
) {
    .check_conformal_lemur_args(
    pred_annot, pred_train, pred_cal, pred_test, nei_annot, what, alpha,
    return_cq
    )
    genes <- nei_annot$name
    annotators <- .fit_classifiers(pred_annot, nei_annot, genes)
    nei_train <- .sample_noisy_labels(
        .predict_all(annotators, pred_train, genes), genes
    )
    softies <- .fit_classifiers(pred_train, nei_train, genes)
    nei_cal <- .sample_noisy_labels(
        .predict_all(annotators, pred_cal, genes), genes
    )
    .conformal_layers(
        .predict_all(softies, pred_cal, genes),
        .predict_all(softies, pred_test, genes),
        nei_cal, genes, colnames(pred_cal), colnames(pred_test),
        what, alpha, return_cq
    )
}

#' Conformal clustering and/or selection from the predicted probabilities
#' of the calibration (`pred_proba`) and test (`pred_proba_test`) cells
#' @noRd
.conformal_layers <- function(
    pred_proba, pred_proba_test, nei_cal, genes, cal_cells, test_cells,
    what, alpha, return_cq
) {
    per_gene <- \(f) do.call(rbind.data.frame, lapply(seq_along(genes), f))
    n_cal <- length(cal_cells)
    do_cc <- "conf_clustering" %in% what
    do_cs <- "conf_selection" %in% what
    res <- NULL
    if (do_cc) {
    res <- per_gene(\(i) .conf_clustering_gene(
        pred_proba[[i]]$pred, pred_proba_test[[i]]$pred, genes[i],
        test_cells, n_cal, alpha
    ))
    }
    if (do_cs) {
    score_cal <- .calibration_scores(pred_proba, nei_cal, cal_cells)
    label_set <- per_gene(\(i) .conf_selection_gene(
    score_cal$scores_cal[score_cal$gene == genes[i]],
    pred_proba_test[[i]]$pred, genes[i], test_cells, n_cal, alpha
    ))
    res <- if (is.null(res)) {
        label_set
    } else {
        dplyr::left_join(label_set, res, by = c("gene", "cell"))
    }
    }
    .summarise_sets(res, alpha, keep_cq = do_cc && (return_cq || do_cs))
}

#' Validate the arguments of conformal_lemur()
#' @noRd
.check_conformal_lemur_args <- function(
    pred_annot, pred_train, pred_cal, pred_test, nei_annot, what, alpha,
    return_cq
) {
    preds <- list(
    pred_annot = pred_annot, pred_train = pred_train,
    pred_cal = pred_cal, pred_test = pred_test
    )
    for (nm in names(preds)) .check_pred_sce(preds[[nm]], nm)
    .check_nei(nei_annot, "nei_annot", ncol(pred_annot))
    .check_what(what)
    check_arg(
        .is_number_in(alpha, 0, 1), "`alpha` must be a number in (0, 1)."
    )
    check_arg(.is_flag(return_cq), "`return_cq` must be TRUE or FALSE.")
    genes <- nei_annot$name
    check_arg(
        length(genes) > 0 && !anyDuplicated(genes) &&
        all(vapply(preds, \(p) all(genes %in% rownames(p)), logical(1))),
        "`nei_annot` must describe unique genes, all present in ",
        "`pred_annot`, `pred_train`, `pred_cal` and `pred_test`."
    )
    invisible(TRUE)
}
