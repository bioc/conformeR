build_conformal_inputs <- function(n_genes = 2, seed_offset = 0) {
    train_fit <- make_mock_lemur_fit(n_genes = n_genes, n_cells = 60, n_embedding = 3, seed = 100 + seed_offset)
    cal_fit <- make_mock_lemur_fit(n_genes = n_genes, n_cells = 40, n_embedding = 3, seed = 101 + seed_offset)
    test_fit <- make_mock_lemur_fit(n_genes = n_genes, n_cells = 20, n_embedding = 3, seed = 102 + seed_offset)

    gene_names <- rownames(train_fit)
    rownames(cal_fit) <- gene_names
    rownames(test_fit) <- gene_names

    nei_train <- make_mock_neighborhoods(gene_names, colnames(train_fit), seed = 200 + seed_offset)
    nei_cal <- make_mock_neighborhoods(gene_names, colnames(cal_fit), seed = 201 + seed_offset)

    list(
        pred_train = train_fit, pred_cal = cal_fit, pred_test = test_fit,
        nei_train = nei_train, nei_cal = nei_cal, gene_names = gene_names
    )
}

run_conformal <- function(d, ...) {
    args <- list(
        pred_train = d$pred_train, pred_cal = d$pred_cal,
        pred_test = d$pred_test, nei_train = d$nei_train,
        nei_cal = d$nei_cal, what = c("conf_clustering", "conf_selection"),
        alpha = 0.1
    )
    args[names(list(...))] <- list(...)
    do.call(conformal_lemur, args)
}

test_that("conformal_lemur returns joined clustering + selection results", {
    d <- build_conformal_inputs(n_genes = 2)

    out <- run_conformal(d)

    expect_s3_class(out, "data.frame")
    expect_true(all(c("gene", "inside_cc", "outside_cc", "inside_cs", "cp_alpha") %in% names(out)))
    expect_equal(nrow(out), length(d$gene_names))
    expect_setequal(unique(out$gene), d$gene_names)
    expect_type(out$inside_cc, "list")
    expect_type(out$inside_cs, "list")
    expect_type(out$outside_cc, "list")
    expect_true(all(out$cp_alpha == 0.1))
    ## selected / predicted cells are test cells
    expect_true(all(unlist(out$inside_cs) %in% colnames(d$pred_test)))
    expect_true(all(unlist(out$inside_cc) %in% colnames(d$pred_test)))
})

test_that("conformal_lemur('conf_clustering') returns only the clustering columns", {
    d <- build_conformal_inputs(n_genes = 2, seed_offset = 10)

    out <- run_conformal(d, what = "conf_clustering")

    expect_true(all(c("inside_cc", "outside_cc", "gene", "cp_alpha") %in% names(out)))
    expect_false("inside_cs" %in% names(out))
    expect_false("conf_quantile" %in% names(out))
    expect_equal(nrow(out), length(d$gene_names))
})

test_that("conformal_lemur returns the clustering quantile when return_cq = TRUE", {
    d <- build_conformal_inputs(n_genes = 2, seed_offset = 15)

    out <- run_conformal(d, what = "conf_clustering", return_cq = TRUE)

    expect_true("conf_quantile" %in% names(out))
    expect_type(out$conf_quantile, "double")
})

test_that("conformal_lemur('conf_selection') returns only the selection columns", {
    skip_if_not_installed("tidyr")

    d <- build_conformal_inputs(n_genes = 2, seed_offset = 20)

    out <- run_conformal(d, what = "conf_selection")

    expect_true(all(c("inside_cs", "gene", "cp_alpha") %in% names(out)))
    expect_false(any(c("inside_cc", "outside_cc") %in% names(out)))
})

test_that("conformal_lemur validates the prediction objects", {
    d <- build_conformal_inputs(n_genes = 2, seed_offset = 30)

    expect_error(
        run_conformal(d, pred_train = as.matrix(SummarizedExperiment::assay(d$pred_train, "DE"))),
        "`pred_train` must be a SingleCellExperiment"
    )
    expect_error(
        run_conformal(d, pred_cal = data.frame(x = 1)),
        "`pred_cal` must be a SingleCellExperiment"
    )
    no_de <- d$pred_test
    SummarizedExperiment::assayNames(no_de) <- "logcounts"
    expect_error(run_conformal(d, pred_test = no_de), "\"DE\" assay")

    no_embedding <- SingleCellExperiment::SingleCellExperiment(
        assays = list(DE = SummarizedExperiment::assay(d$pred_train, "DE"))
    )
    expect_error(
        run_conformal(d, pred_train = no_embedding),
        "LEMUR embedding"
    )
})

test_that("conformal_lemur validates the neighborhoods", {
    d <- build_conformal_inputs(n_genes = 2, seed_offset = 40)

    expect_error(
        run_conformal(d, nei_train = d$nei_train["name"]),
        "`nei_train` must be a data frame"
    )
    short <- d$nei_cal
    short$neighborhood <- lapply(short$neighborhood, utils::head, 5)
    expect_error(run_conformal(d, nei_cal = short), "one entry per cell")

    as_names <- d$nei_train
    as_names$neighborhood <- lapply(as_names$neighborhood, function(x) {
        colnames(d$pred_train)[x]
    })
    expect_error(run_conformal(d, nei_train = as_names), "logical vectors")

    other_gene <- d$nei_cal
    other_gene$name[1] <- "not_a_gene"
    expect_error(run_conformal(d, nei_cal = other_gene), "same unique genes")
})

test_that("conformal_lemur validates `what`, `alpha` and `return_cq`", {
    d <- build_conformal_inputs(n_genes = 2, seed_offset = 50)

    expect_error(run_conformal(d, what = "clustering"), "`what`")
    expect_error(run_conformal(d, what = character(0)), "`what`")
    expect_error(run_conformal(d, alpha = 0), "`alpha`")
    expect_error(run_conformal(d, alpha = 1.2), "`alpha`")
    expect_error(run_conformal(d, alpha = c(0.1, 0.2)), "`alpha`")
    expect_error(run_conformal(d, return_cq = NA), "`return_cq`")
})
