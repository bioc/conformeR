#' Splitting in 4 subsets of the original dataset using `rsample::initial_split`
#' and balancing on covariates passed to `lemur`.
#'
#' @param sce SingleCellExperiment to split.
#' @param strat_by vector of column names in colData(sce) on which we stratify.
#' @param size_test proportion of all cells in the test set.
#' @param size_train proportion of all cells in the training set.
#' @param size_cal proportion of all cells in the calibration set.
#'
#' @return list with the annotator (`annot`), training (`train`),
#'   calibration (`cal`) and test (`test`) sets.
#' @noRd
data_processing <- function(
    sce, strat_by,
    size_test = 0.5, size_train = 0.15, size_cal = 0.15
) {
    check_arg(
        methods::is(sce, "SingleCellExperiment"),
        "`sce` must be a SingleCellExperiment."
    )
    check_arg(
        is.character(strat_by) && length(strat_by) > 0 &&
        all(strat_by %in% colnames(SummarizedExperiment::colData(sce))),
        "`strat_by` must name at least one column of colData(sce)."
    )
    check_arg(
        .is_number_in(size_test, 0, 1) && .is_number_in(size_train, 0, 1) &&
        .is_number_in(size_cal, 0, 1),
        "`size_test`, `size_train` and `size_cal` must be numbers in (0, 1)."
    )
    check_arg(
        size_test + size_train + size_cal < 1,
        "`size_test + size_train + size_cal` must be smaller than 1 ",
        "(the other cells form the annotator set)."
    )
    colData_df <- as.data.frame(SummarizedExperiment::colData(sce)) |>
        dplyr::mutate(
            row = dplyr::row_number(),
            strata = interaction(!!!rlang::syms(strat_by))
    )
    split0 <- .split_rows(colData_df, size_test)
    split1 <- .split_rows(split0$rest, size_train / (1 - size_test))
    split2 <- .split_rows(
        split1$rest, size_cal / (1 - size_test - size_train)
    )
    list(
        annot = sce[, split2$rest$row],
        train = sce[, split1$kept$row],
        cal = sce[, split2$kept$row],
        test = sce[, split0$kept$row]
    )
}

#' Stratified split of a data frame.
#' @noRd
.split_rows <- function(df, prop) {
    s <- rsample::initial_split(df, prop = prop, strata = strata)
    list(kept = rsample::training(s), rest = rsample::testing(s))
}

