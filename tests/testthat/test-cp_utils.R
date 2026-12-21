test_that("train_classifier returns a fitted Ridge regression", {
  mock_fit <- make_mock_lemur_fit(n_genes = 4, n_cells = 30, n_embedding = 3)
  nei <- make_mock_neighborhoods(rownames(mock_fit), colnames(mock_fit))
  result <- train_classifier(mock_fit, nei, "gene1")
  expect_type(result, "list")
  expect_named(result, c("fit","const"))
  expect_s3_class(result$fit, "cv.glmnet")
})

test_that("train_classifier errors for a gene absent from the neighborhood table", {
  mock_fit <- make_mock_lemur_fit()
  nei <- make_mock_neighborhoods(rownames(mock_fit), colnames(mock_fit))
  expect_error(train_classifier(mock_fit, nei, "not_a_gene"), "exactly once")
})

test_that("train_classifier returns a constant model for a single class", {
  mock_fit <- make_mock_lemur_fit()
  nei <- make_mock_neighborhoods(rownames(mock_fit), colnames(mock_fit))

  nei$neighborhood[[1]][] <- TRUE
  clf <- train_classifier(mock_fit, nei, "gene1")
  expect_null(clf$fit)
  expect_equal(clf$const, 1)
  pred <- predict_classifier(list(gene1 = clf), mock_fit, "gene1")
  expect_true(all(pred$pred == 1))

  nei$neighborhood[[1]][] <- FALSE
  clf <- train_classifier(mock_fit, nei, "gene1")
  expect_null(clf$fit)
  expect_equal(clf$const, 0)
  pred <- predict_classifier(list(gene1 = clf), mock_fit, "gene1")
  expect_true(all(pred$pred == 0))
})

test_that("train_classifier returns a constant model below min_class", {
  mock_fit <- make_mock_lemur_fit(n_cells = 30)
  nei <- make_mock_neighborhoods(rownames(mock_fit), colnames(mock_fit))
  nei$neighborhood[[1]][] <- FALSE
  nei$neighborhood[[1]][c(1, 2)] <- TRUE

  clf <- train_classifier(mock_fit, nei, "gene1", min_class = 3)
  expect_null(clf$fit)
  expect_equal(clf$const, 2 / 30)
})

test_that("predict_classifier returns probabilities in [0, 1] with the expected shape", {
  train_fit <- make_mock_lemur_fit(n_genes = 3, n_cells = 40, n_embedding = 3, seed = 10)
  nei_train <- make_mock_neighborhoods(rownames(train_fit), colnames(train_fit), seed = 11)
  classifiers <- stats::setNames(
    lapply(rownames(train_fit), function(g) train_classifier(train_fit, nei_train, g)),
    rownames(train_fit)
  )

  test_fit <- make_mock_lemur_fit(n_genes = 3, n_cells = 15, n_embedding = 3, seed = 20)
  rownames(test_fit) <- rownames(train_fit)

  out <- predict_classifier(classifiers, test_fit, "gene1")

  expect_s3_class(out, "data.frame")
  expect_named(out, c("pred", "cell_id", "gene"))
  expect_equal(nrow(out), ncol(test_fit))
  expect_true(all(out$pred >= 0 & out$pred <= 1))
  expect_true(all(out$gene == "gene1"))
  expect_identical(out$cell_id, colnames(test_fit))
})

test_that("predict_classifier errors for a gene with no trained classifier", {
  train_fit <- make_mock_lemur_fit(n_genes = 2, n_cells = 20, seed = 30)
  nei_train <- make_mock_neighborhoods(rownames(train_fit), colnames(train_fit), seed = 31)
  classifiers <- list(gene1 = train_classifier(train_fit, nei_train, "gene1"))

  expect_error(predict_classifier(classifiers, train_fit, "gene2"))
})

test_that(".build_lemur_contrast auto-detects a two-level contrast column", {
  col_data <- S4Vectors::DataFrame(
    condition = factor(c("treated", "control", "treated", "control"))
  )
  fake_fit <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1:8, nrow = 2)),
    colData = col_data
  )

  contrast <- conformeR:::.build_lemur_contrast(fake_fit, "condition")
  txt <- paste(deparse(contrast), collapse = " ")

  expect_true(is.language(contrast))
  expect_match(txt, "treated")
  expect_match(txt, "control")
})

test_that(".build_lemur_contrast errors when the column does not exist", {
  fake_fit <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1:8, nrow = 2))
  )
  expect_error(
    conformeR:::.build_lemur_contrast(fake_fit, "not_a_column"),
    "not a column"
  )
})

test_that(".build_lemur_contrast errors with >2 levels and no explicit levels given", {
  col_data <- S4Vectors::DataFrame(condition = factor(c("a", "b", "c", "a")))
  fake_fit <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1:8, nrow = 2)),
    colData = col_data
  )
  expect_error(
    conformeR:::.build_lemur_contrast(fake_fit, "condition"),
    "levels"
  )
})

test_that(".build_lemur_contrast respects explicitly supplied levels", {
  col_data <- S4Vectors::DataFrame(condition = factor(c("a", "b", "c", "a")))
  fake_fit <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1:8, nrow = 2)),
    colData = col_data
  )
  contrast <- conformeR:::.build_lemur_contrast(fake_fit, "condition", levels = c("b", "c"))
  txt <- paste(deparse(contrast), collapse = " ")

  expect_match(txt, "\"b\"")
  expect_match(txt, "\"c\"")
})

test_that(".nei_as_logical encodes neighborhoods over the given cells", {
  cells <- paste0("cell", 1:5)
  nei <- data.frame(name = c("gene1", "gene2", "gene3"))
  nei$neighborhood <- list(c("cell1", "cell3"), character(0), "cell5")

  out <- conformeR:::.nei_as_logical(nei, c("gene1", "gene2"), cells)

  expect_identical(out$name, c("gene1", "gene2"))
  expect_identical(out$neighborhood[[1]], c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(out$neighborhood[[2]], rep(FALSE, 5))
})

test_that(".conf_clustering_gene returns one row per test cell", {
  set.seed(1)
  cells <- paste0("cell", 1:10)
  out <- conformeR:::.conf_clustering_gene(
    p_cal = stats::runif(50), p_test = stats::runif(10), gene = "gene1",
    cells = cells, n_cal = 50, alpha = 0.1
  )
  expect_named(out, c("gene", "cell", "inside_cc", "outside_cc", "conf_quantile"))
  expect_identical(out$cell, cells)
  expect_true(is.finite(out$conf_quantile[1]))
})

test_that(".conf_clustering_gene gives full prediction sets when calibration is too small", {
  out <- conformeR:::.conf_clustering_gene(
    p_cal = c(0.2, 0.8, 0.4), p_test = c(0.1, 0.5, 0.9), gene = "gene1",
    cells = paste0("cell", 1:3), n_cal = 3, alpha = 0.05
  )
  expect_true(all(is.infinite(out$conf_quantile)))
  expect_true(all(out$inside_cc & out$outside_cc))
})

test_that(".conf_selection_gene selects nothing when calibration scores dominate", {
  set.seed(2)
  out <- conformeR:::.conf_selection_gene(
    cal_scores = rep(-2, 30), p_test = c(0.1, 0.5, 0.9), gene = "gene1",
    cells = paste0("cell", 1:3), n_cal = 30, alpha = 0.1
  )
  expect_named(out, c("gene", "cell", "inside_cs"))
  expect_false(any(out$inside_cs))
})
