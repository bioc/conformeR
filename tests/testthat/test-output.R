test_that(".sets_to_logical encodes sets, with NA outside the defined cells", {
  cells <- paste0("cell", seq_len(5))
  sets <- list(gene1 = c("cell1", "cell4"), gene2 = character(0))
  m <- .sets_to_logical(sets, c("gene1", "gene2"), cells, cells[seq_len(3)])

  expect_identical(dimnames(m), list(c("gene1", "gene2"), cells))
  expect_identical(unname(m["gene1", ]), c(TRUE, FALSE, FALSE, NA, NA))
  expect_identical(unname(m["gene2", ]), c(FALSE, FALSE, FALSE, NA, NA))
})

test_that(".build_conformer_sce keeps the input data and adds results", {
  out <- make_mock_conformer_output(n_genes = 2, n_cells = 120, n_test = 40)

  expect_s4_class(out, "SingleCellExperiment")
  expect_identical(dim(out), c(2L, 120L))
  expect_true("logcounts" %in% SummarizedExperiment::assayNames(out))
  expect_true("condition" %in% colnames(SummarizedExperiment::colData(out)))

  expect_identical(
    levels(out$conformeR_split), c("annot", "train", "cal", "test")
  )
  expect_false(anyNA(out$conformeR_split))
  expect_equal(sum(out$conformeR_split == "test"), 40)
  expect_equal(sum(out$conformeR_split == "annot"), 40)
  expect_true(all(c("LEMUR", "LEMUR_aligned_UMAP") %in%
                    SingleCellExperiment::reducedDimNames(out)))
  expect_false(
    "LEMUR_UMAP" %in% SingleCellExperiment::reducedDimNames(out)
  )
  expect_identical(
    rownames(SingleCellExperiment::reducedDim(out, "LEMUR")),
    colnames(out)
  )
  ## DE and embedding come from the set (annot / projected) of each cell
  wf <- make_mock_lemur_wf_output(n_genes = 2, n_cells = 120, n_test = 40)
  cal_cells <- colnames(wf$pred_cal)
  expect_equal(
    unname(SingleCellExperiment::reducedDim(out, "LEMUR")[cal_cells, ]),
    unname(t(wf$pred_cal$embedding))
  )

  ae <- SingleCellExperiment::altExp(out, "conformeR")
  expect_identical(colnames(ae), colnames(out))
  expect_identical(rownames(ae), c("gene1", "gene2"))
  expect_identical(
    SummarizedExperiment::assayNames(ae),
    c(
      "DE", "lemur_neighborhood", "conf_selection",
      "conf_clustering_inside", "conf_clustering_outside",
      "conf_set_size"
    )
  )

  meta <- S4Vectors::metadata(out)$conformeR
  expect_equal(meta$cp_alpha, 0.1)
  expect_equal(sum(meta$n_cells), 120)
})

test_that("conformal results are NA outside the test set", {
  out <- make_mock_conformer_output(n_genes = 2)
  ae <- SingleCellExperiment::altExp(out, "conformeR")
  test <- out$conformeR_split == "test"

  for (a in c(
    "lemur_neighborhood", "conf_selection",
    "conf_clustering_inside", "conf_clustering_outside", "conf_set_size"
  )) {
    m <- SummarizedExperiment::assay(ae, a)
    expect_true(all(is.na(m[, !test])), info = a)
    expect_false(anyNA(m[, test]), info = a)
  }
  size <- SummarizedExperiment::assay(ae, "conf_set_size")[, test]
  inside <- SummarizedExperiment::assay(ae, "conf_clustering_inside")[, test]
  outside <- SummarizedExperiment::assay(
    ae, "conf_clustering_outside"
  )[, test]
  expect_type(size, "integer")
  expect_true(all(size %in% c(0L, 1L, 2L)))
  expect_identical(size, inside + outside)
  expect_false(anyNA(SummarizedExperiment::assay(ae, "DE")))
})

test_that("rowData summarises the per-gene results", {
  out <- make_mock_conformer_output(n_genes = 2)
  ae <- SingleCellExperiment::altExp(out, "conformeR")
  rd <- SummarizedExperiment::rowData(ae)

  expect_true(all(c(
    "lemur_n_cells", "lemur_pval", "lemur_adj_pval",
    "n_lemur_neighborhood", "n_conf_selection", "conf_quantile", "cp_alpha"
  ) %in% colnames(rd)))
  expect_false("lemur_neighborhood" %in% colnames(rd))
  expect_equal(
    rd$n_conf_selection,
    unname(rowSums(
      SummarizedExperiment::assay(ae, "conf_selection"), na.rm = TRUE
    ))
  )
  expect_equal(
    rd$n_lemur_neighborhood,
    unname(rowSums(
      SummarizedExperiment::assay(ae, "lemur_neighborhood"), na.rm = TRUE
    ))
  )
})

test_that("only the requested procedures are stored", {
  sel <- make_mock_conformer_output(n_genes = 1, what = "conf_selection")
  ae <- SingleCellExperiment::altExp(sel, "conformeR")
  expect_true("conf_selection" %in% SummarizedExperiment::assayNames(ae))
  expect_false("conf_set_size" %in% SummarizedExperiment::assayNames(ae))
  rd_names <- colnames(SummarizedExperiment::rowData(ae))
  expect_false("conf_quantile" %in% rd_names)

  cc <- make_mock_conformer_output(n_genes = 1, what = "conf_clustering")
  ae <- SingleCellExperiment::altExp(cc, "conformeR")
  expect_false("conf_selection" %in% SummarizedExperiment::assayNames(ae))
  expect_true("conf_set_size" %in% SummarizedExperiment::assayNames(ae))
  rd_names <- colnames(SummarizedExperiment::rowData(ae))
  expect_true("conf_quantile" %in% rd_names)
})

test_that("results stay synchronized when the output is subset", {
  out <- make_mock_conformer_output(n_genes = 2)
  keep <- which(out$conformeR_split == "test")[seq_len(10)]
  sub <- out[, keep]
  ae <- SingleCellExperiment::altExp(sub, "conformeR")

  expect_identical(colnames(ae), colnames(out)[keep])
  expect_identical(
    SummarizedExperiment::assay(ae, "conf_selection"),
    SummarizedExperiment::assay(
      SingleCellExperiment::altExp(out, "conformeR"), "conf_selection"
    )[, keep]
  )
  expect_identical(
    SingleCellExperiment::reducedDim(sub, "LEMUR"),
    SingleCellExperiment::reducedDim(out, "LEMUR")[keep, ]
  )
})

test_that("an existing conformeR altExp is overwritten with a warning", {
  out <- make_mock_conformer_output(n_genes = 1, seed = 3)
  wf <- make_mock_lemur_wf_output(n_genes = 1, seed = 3)
  conf <- run_mock_conformal(wf, "gene1", what = "conf_selection")
  expect_warning(
    .build_conformer_sce(out, wf, conf, "gene1", list(cp_alpha = 0.1)),
    "Overwriting"
  )
})
