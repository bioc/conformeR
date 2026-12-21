strata_proportions <- function(sce, strat_by) {
  strata <- interaction(
    as.data.frame(SummarizedExperiment::colData(sce))[strat_by]
  )
  prop.table(table(strata))
}

split_names <- c("annot", "train", "cal", "test")

test_that("data_processing partitions all cells into four disjoint sets", {
  sce <- make_mock_sce_for_split()
  split <- data_processing(
    sce,
    strat_by = c("obs_condition", "cell_type"),
    size_test = 0.5, size_train = 0.15, size_cal = 0.15
  )

  expect_named(split, split_names)
  for (s in split_names) expect_s4_class(split[[s]], "SingleCellExperiment")

  all_ids <- unlist(lapply(split, colnames), use.names = FALSE)
  expect_equal(length(all_ids), ncol(sce))
  expect_equal(length(all_ids), length(unique(all_ids)))
  expect_setequal(all_ids, colnames(sce))
})

test_that("data_processing errors for a non-SingleCellExperiment object", {
  expect_error(
    data_processing(data.frame(x = seq_len(5)), strat_by = "x"),
    "SingleCellExperiment"
  )
})

test_that("data_processing validates `strat_by` and the split sizes", {
  sce <- make_mock_sce_for_split()
  expect_error(data_processing(sce, strat_by = "not_a_column"), "`strat_by`")
  expect_error(data_processing(sce, strat_by = character(0)), "`strat_by`")
  expect_error(
    data_processing(sce, strat_by = "cell_type", size_test = 1),
    "`size_test`"
  )
  expect_error(
    data_processing(sce, strat_by = "cell_type", size_train = 1),
    "`size_train`"
  )
  expect_error(
    data_processing(sce, strat_by = "cell_type", size_cal = 0),
    "`size_cal`"
  )
  expect_error(
    data_processing(
      sce,
      strat_by = "cell_type",
      size_test = 0.5, size_train = 0.25, size_cal = 0.25
    ),
    "smaller than 1"
  )
})

test_that("data_processing sizes are fractions of all cells", {
  sce <- make_mock_sce_for_split(n_cells = 800)
  split <- data_processing(
    sce,
    strat_by = "obs_condition",
    size_test = 0.4, size_train = 0.2, size_cal = 0.1
  )
  p <- vapply(split, ncol, numeric(1)) / ncol(sce)
  expected <- c(annot = 0.3, train = 0.2, cal = 0.1, test = 0.4)
  expect_true(all(abs(p[split_names] - expected[split_names]) < 0.02))

  p_default <- vapply(
    data_processing(sce, strat_by = "obs_condition"), ncol, numeric(1)
  ) / ncol(sce)
  expected <- c(annot = 0.2, train = 0.15, cal = 0.15, test = 0.5)
  expect_true(all(abs(p_default - expected[names(p_default)]) < 0.02))
})

test_that("data_processing works with a single stratification column", {
  sce <- make_mock_sce_for_split(n_cells = 90)
  split <- data_processing(sce, strat_by = "cell_type")
  expect_equal(sum(vapply(split, ncol, numeric(1))), ncol(sce))
})

test_that("data_processing is reproducible for a given seed", {
  sce <- make_mock_sce_for_split(n_cells = 200)
  set.seed(5)
  split1 <- data_processing(sce, strat_by = "obs_condition")
  set.seed(5)
  split2 <- data_processing(sce, strat_by = "obs_condition")
  expect_identical(lapply(split1, colnames), lapply(split2, colnames))
})

test_that("data_processing keeps multi-column strata balanced", {
  sce <- make_mock_sce_for_split(n_cells = 1200)
  strat_cols <- c("obs_condition", "cell_type")
  split <- data_processing(sce, strat_by = strat_cols)

  overall <- strata_proportions(sce, strat_cols)
  tol <- 0.05
  for (s in split_names) {
    p <- strata_proportions(split[[s]], strat_cols)
    expect_setequal(names(p), names(overall))
    for (lvl in names(overall)) {
      expect_true(
        abs(p[[lvl]] - overall[[lvl]]) < tol,
        info = sprintf(
          "%s stratum '%s': %.3f vs overall %.3f",
          s, lvl, p[[lvl]], overall[[lvl]]
        )
      )
    }
  }
})

test_that("data_processing keeps a single stratification column balanced", {
  sce <- make_mock_sce_for_split(n_cells = 600)
  split <- data_processing(sce, strat_by = "obs_condition")

  overall <- strata_proportions(sce, "obs_condition")
  tol <- 0.05
  for (part in split) {
    p <- strata_proportions(part, "obs_condition")
    expect_setequal(names(p), names(overall))
    for (lvl in names(overall)) {
      expect_true(abs(p[[lvl]] - overall[[lvl]]) < tol)
    }
  }
})
