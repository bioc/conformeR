## --- argument validation (fails before any LEMUR fit, so fast) -------------

make_valid_sce <- function() {
  sce <- make_mock_sce_for_split(n_cells = 40)
  SummarizedExperiment::assay(sce, "logcounts") <-
    log1p(SummarizedExperiment::assay(sce, "counts"))
  sce
}

call_conformeR <- function(...) {
  args <- list(
    sce = make_valid_sce(), design_lemur = ~ replicate_id + obs_condition,
    contrast_column = "obs_condition", n_embedding = 2,
    genes_of_interest = "gene1", verbose = FALSE
  )
  args[names(list(...))] <- list(...)
  do.call(conformeR, args)
}

test_that("conformeR() validates `sce`", {
  expect_error(call_conformeR(sce = matrix(1:4, 2)), "SingleCellExperiment")
  sce <- make_valid_sce()
  colnames(sce) <- NULL
  expect_error(call_conformeR(sce = sce), "column names")
  sce <- make_valid_sce()
  rownames(sce)[2] <- rownames(sce)[1]
  expect_error(call_conformeR(sce = sce), "row names")
})

test_that("conformeR() validates the design and the contrast", {
  expect_error(call_conformeR(design_lemur = "obs_condition"), "formula")
  expect_error(
    call_conformeR(design_lemur = ~ obs_condition + batch),
    "missing: batch"
  )
  expect_error(
    call_conformeR(design_lemur = ~1),
    "one of the variables of `design_lemur`"
  )
  expect_error(call_conformeR(contrast_column = c("a", "b")), "single character")
  expect_error(
    call_conformeR(contrast_column = "not_a_column"),
    "not a column of colData"
  )
  expect_error(
    call_conformeR(contrast_levels = c("treated", "unknown")),
    "`contrast_levels`"
  )
  expect_error(
    call_conformeR(contrast_levels = c("treated", "treated")),
    "`contrast_levels`"
  )
})

test_that("conformeR() validates numeric arguments", {
  expect_error(call_conformeR(n_embedding = 0), "`n_embedding`")
  expect_error(call_conformeR(n_embedding = 2.5), "`n_embedding`")
  expect_error(call_conformeR(n_embedding = 1000), "`n_embedding`")
  expect_error(
    call_conformeR(test_fraction_lemur = 1), "`test_fraction_lemur`"
  )
  expect_error(call_conformeR(cp_test_frac = 1), "`cp_test_frac`")
  expect_error(call_conformeR(cp_test_frac = NA), "`cp_test_frac`")
  expect_error(
    call_conformeR(cp_test_frac = 0.5, cp_train_frac = 0.4),
    "smaller than 1"
  )
  expect_error(call_conformeR(cp_train_frac = 0), "`cp_train_frac`")
  expect_error(call_conformeR(cp_cal_frac = 1), "`cp_cal_frac`")
  expect_error(call_conformeR(cp_alpha = 0), "`cp_alpha`")
  expect_error(call_conformeR(cp_alpha = 1.5), "`cp_alpha`")
  expect_error(call_conformeR(cp_alpha = "0.05"), "`cp_alpha`")
})

test_that("conformeR() validates the remaining arguments", {
  expect_error(call_conformeR(use_assay = "not_an_assay"), "`use_assay`")
  expect_error(call_conformeR(genes_of_interest = "not_a_gene"), "`genes_of_interest`")
  expect_error(call_conformeR(genes_of_interest = character(0)), "`genes_of_interest`")
  expect_error(call_conformeR(what = "clustering"), "`what`")
  expect_error(call_conformeR(BPPARAM = 2), "`BPPARAM`")
  expect_error(call_conformeR(verbose = "yes"), "`verbose`")
})

test_that("conformeR() runs end-to-end and returns an enriched SingleCellExperiment", {
  skip_if_not_installed("lemur")
  data("sce_reduced")
  gene <- rownames(sce_reduced)[2]
  set.seed(1)
  out <- withCallingHandlers(
    conformeR(
      sce_reduced,
      design_lemur = ~ patient_id + condition,
      contrast_column = "condition",
      n_embedding = 15,
      genes_of_interest = gene,
      BPPARAM = BiocParallel::SerialParam(),
      verbose = FALSE
    ),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )

  ## original data are retained
  expect_s4_class(out, "SingleCellExperiment")
  expect_identical(dim(out), dim(sce_reduced))
  expect_identical(dimnames(out), dimnames(sce_reduced))
  expect_true(all(SummarizedExperiment::assayNames(sce_reduced) %in%
                    SummarizedExperiment::assayNames(out)))
  expect_true(all(colnames(SummarizedExperiment::colData(sce_reduced)) %in%
                    colnames(SummarizedExperiment::colData(out))))

  ## added annotations
  expect_s3_class(out$conformeR_split, "factor")
  expect_identical(
    levels(out$conformeR_split), c("annot", "train", "cal", "test")
  )
  expect_false(anyNA(out$conformeR_split))
  expect_true(all(c("LEMUR", "LEMUR_aligned_UMAP") %in%
                    SingleCellExperiment::reducedDimNames(out)))
  expect_false(
    "LEMUR_UMAP" %in% SingleCellExperiment::reducedDimNames(out)
  )
  expect_equal(ncol(SingleCellExperiment::reducedDim(out, "LEMUR")), 15)

  ## conformal results
  ae <- SingleCellExperiment::altExp(out, "conformeR")
  expect_identical(rownames(ae), gene)
  expect_identical(colnames(ae), colnames(out))
  expect_true(all(c(
    "DE", "lemur_neighborhood", "conf_selection",
    "conf_clustering_inside", "conf_clustering_outside", "conf_set_size"
  ) %in% SummarizedExperiment::assayNames(ae)))
  test <- out$conformeR_split == "test"
  sel <- SummarizedExperiment::assay(ae, "conf_selection")
  expect_true(all(is.na(sel[, !test])))
  expect_false(anyNA(sel[, test]))
  expect_true(all(c("n_conf_selection", "conf_quantile", "cp_alpha") %in%
                    colnames(SummarizedExperiment::rowData(ae))))

  meta <- S4Vectors::metadata(out)$conformeR
  expect_equal(meta$cp_alpha, 0.05)
  expect_identical(meta$genes_of_interest, gene)
  expect_equal(meta$cp_test_frac, 0.5)
  expect_equal(meta$cp_train_frac, 0.15)
  expect_equal(meta$cp_cal_frac, 0.15)
  expect_equal(sum(meta$n_cells), ncol(sce_reduced))
})
