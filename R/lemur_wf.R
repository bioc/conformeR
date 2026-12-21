#' LEMUR workflow on the annotator set and projection of the other sets
#' @return A list with `fit` (a SingleCellExperiment over all cells holding
#'   the predicted DE and the LEMUR embedding and UMAPs), `lemur_fit` (the
#'   LEMUR fit on D1), `contrast`, the four sets `pred_annot`, `pred_train`,
#'   `pred_cal`, `pred_test`, and the neighborhoods `nei_annot`, `nei_test`.
#' @noRd
lemur_wf <- function(sce, design_lemur, contrast_column, contrast_levels,
    n_embedding, use_assay, test_fraction_lemur, cp_test_frac,
    cp_train_frac, cp_cal_frac, verbose = TRUE) {
        covariates <- all.vars(design_lemur)
        split <- data_processing(
            sce,
            strat_by = covariates, size_test = cp_test_frac,
            size_train = cp_train_frac, size_cal = cp_cal_frac
        )
    fit_raw <- lemur::lemur(
        split$annot,
        design = design_lemur, n_embedding = n_embedding,
        test_fraction = test_fraction_lemur, use_assay = use_assay,
        verbose = verbose
    )
    fit <- lemur::align_harmony(fit_raw, verbose = verbose)
    contrast_expr <- .build_lemur_contrast(
        fit, contrast_column, contrast_levels
    )
    fit <- rlang::inject(lemur::test_de(fit, contrast = !!contrast_expr))
    new_sets <- split[c("train", "cal", "test")]
    preds <- c(
        list(annot = fit),
        lapply(new_sets, .project_on_fit, fit, contrast_expr, use_assay)
    )
    c(list(fit = .combine_lemur_preds(preds), lemur_fit = fit,
        contrast = contrast_expr),
        stats::setNames(preds, paste0("pred_", names(preds))),
        .lemur_neighborhoods(preds, covariates, verbose)
    )
}

#' Project new cells on the LEMUR fit and predict their DE
#' @noRd
.project_on_fit <- function(sce_new, fit, contrast, use_assay) {
    proj <- lemur::project_on_lemur_fit(
    fit, sce_new, use_assay = use_assay, return = "lemur_fit"
    )
    rlang::inject(lemur::test_de(proj, contrast = !!contrast))
}

#' LEMUR neighborhoods of the annotator (D1) and test (D4) sets
#' @noRd
.lemur_neighborhoods <- function(preds, covariates, verbose) {
    group_by <- glmGamPoi::vars(!!!rlang::syms(covariates))
    nei_annot <- lemur::find_de_neighborhoods(
        preds$annot,
        group_by = group_by,
        de_mat = SummarizedExperiment::assay(preds$annot, "DE"),
        test_method = "edgeR", verbose = verbose
    )
    nei_test <- lemur::find_de_neighborhoods(
        preds$test,
        group_by = group_by,
        de_mat = SummarizedExperiment::assay(preds$test, "DE"),
        test_data = preds$test,
        test_method = "edgeR", verbose = verbose
    )
    list(
        nei_annot = .standardise_nei(nei_annot),
        nei_test = .standardise_nei(nei_test)
    )
}

#' Rename `neighborhood_training_data` as the `neighborhood` column when
#' `lemur::find_de_neighborhoods()` returned no `neighborhood` column
#' @noRd
.standardise_nei <- function(nei) {
    if (!"neighborhood" %in% names(nei) &&
        "neighborhood_training_data" %in% names(nei)) {
    nei <- dplyr::rename(
        nei, neighborhood = "neighborhood_training_data"
        )
    }
    nei
}

#' UMAP of the rows (cells) of a matrix, keeping the cell names
#' @noRd
.umap_cells <- function(x) {
    u <- uwot::umap(x)
    rownames(u) <- rownames(x)
    u
}

#' Gather the predicted DE, the aligned LEMUR embedding and the UMAPs of the
#' embedding after Harmony alignment for all cells
#' @noRd
.combine_lemur_preds <- function(preds, umap_fun = .umap_cells) {
    cells <- unlist(lapply(preds, colnames), use.names = FALSE)
    de <- do.call(cbind, lapply(
        preds, \(p) as.matrix(SummarizedExperiment::assay(p, "DE"))
    ))
    colnames(de) <- cells
    emb <- t(do.call(cbind, lapply(preds, \(p) p$embedding)))
    rownames(emb) <- cells
    SingleCellExperiment::SingleCellExperiment(
        assays = list(DE = de),
        reducedDims = list(
            LEMUR = emb,
            LEMUR_aligned_UMAP = umap_fun(emb)
        )
    )
}
