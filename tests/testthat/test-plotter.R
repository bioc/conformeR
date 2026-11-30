test_that("plotter_conformal_selection returns a combined ggplot for multiple genes", {
    out <- make_mock_conformer_output(n_genes = 2, seed = 1)
    p <- plotter_conformal_selection(out, genes_to_plot = c("gene1", "gene2"))

    expect_s3_class(p, "ggplot")
})

test_that("plotter_conformal_selection works for a single gene", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 2)
    p <- plotter_conformal_selection(out, genes_to_plot = "gene1")

    expect_s3_class(p, "ggplot")
})

test_that("plotter_conformal_selection handles a gene with no conformal-selected cells", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 3)
    ae <- SingleCellExperiment::altExp(out, "conformeR")
    sel <- SummarizedExperiment::assay(ae, "conf_selection")
    sel[!is.na(sel)] <- FALSE
    SummarizedExperiment::assay(ae, "conf_selection") <- sel
    SingleCellExperiment::altExp(out, "conformeR") <- ae

    p <- plotter_conformal_selection(out, genes_to_plot = "gene1")

    expect_s3_class(p, "ggplot")
})

test_that("plotter_conformal_clustering returns a combined ggplot for multiple genes", {
    out <- make_mock_conformer_output(n_genes = 2, seed = 4)
    p <- plotter_conformal_clustering(out, genes_to_plot = c("gene1", "gene2"))

    expect_s3_class(p, "ggplot")
})

test_that("plotter_conformal_clustering works for a single gene", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 5)
    p <- plotter_conformal_clustering(out, genes_to_plot = "gene1")

    expect_s3_class(p, "ggplot")
})

test_that("plotters work on a subset of the conformeR output", {
    out <- make_mock_conformer_output(n_genes = 2, n_cells = 160, n_test = 60, seed = 6)
    sub <- out[, seq_len(120)]
    expect_s3_class(plotter_conformal_selection(sub, "gene1"), "ggplot")
    expect_s3_class(plotter_conformal_clustering(sub, "gene1"), "ggplot")
})

test_that("plotters reject inputs that are not conformeR outputs", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 7)
    old_format <- list(fit_lemur = out, nei_lemur = NULL, conf_results = NULL)
    expect_error(
        plotter_conformal_selection(old_format, "gene1"),
        "output of `conformeR::conformeR\\(\\)`"
    )
    plain <- SingleCellExperiment::removeAltExps(out)
    expect_error(
        plotter_conformal_clustering(plain, "gene1"),
        "output of `conformeR::conformeR\\(\\)`"
    )
})

test_that("plotters reject genes that were not analysed", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 8)
    expect_error(plotter_conformal_selection(out, "gene2"), "`genes_to_plot`")
    expect_error(plotter_conformal_clustering(out, 1), "`genes_to_plot`")
})

test_that("plotters require the corresponding conformal procedure", {
    sel_only <- make_mock_conformer_output(n_genes = 1, what = "conf_selection", seed = 9)
    expect_error(
        plotter_conformal_clustering(sel_only, "gene1"),
        "conf_clustering_inside"
    )
    cc_only <- make_mock_conformer_output(n_genes = 1, what = "conf_clustering", seed = 10)
    expect_error(plotter_conformal_selection(cc_only, "gene1"), "conf_selection")
})

test_that("plotters require test cells", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 11)
    no_test <- out[, out$conformeR_split != "test"]
    expect_error(plotter_conformal_selection(no_test, "gene1"), "no test cells")
})

test_that("plotter_conformal_selection draws contours only above min_cells_contour", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 12)
    ae <- SingleCellExperiment::altExp(out, "conformeR")
    sel <- SummarizedExperiment::assay(ae, "conf_selection")
    sel[, which(out$conformeR_split == "test")[1:10]] <- TRUE
    SummarizedExperiment::assay(ae, "conf_selection") <- sel
    SingleCellExperiment::altExp(out, "conformeR") <- ae

    expect_s3_class(
        plotter_conformal_selection(out, "gene1", min_cells_contour = 3),
        "ggplot"
    )
    expect_s3_class(
        plotter_conformal_selection(out, "gene1", min_cells_contour = Inf),
        "ggplot"
    )
})

test_that("plotter_conformal_selection validates min_cells_contour", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 13)
    expect_error(
        plotter_conformal_selection(out, "gene1", min_cells_contour = 1),
        "`min_cells_contour`"
    )
    expect_error(
        plotter_conformal_selection(out, "gene1", min_cells_contour = "30"),
        "`min_cells_contour`"
    )
})

test_that("plotter_conformal_clustering handles small and large groups", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 14)
    expect_s3_class(
        plotter_conformal_clustering(out, "gene1", min_cells_contour = 3),
        "ggplot"
    )
    expect_s3_class(
        plotter_conformal_clustering(out, "gene1", min_cells_contour = Inf),
        "ggplot"
    )
})

test_that("plotter_conformal_clustering works without ambiguous cells", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 15)
    ae <- SingleCellExperiment::altExp(out, "conformeR")
    test <- out$conformeR_split == "test"
    nei <- SummarizedExperiment::assay(ae, "lemur_neighborhood")
    inside <- SummarizedExperiment::assay(ae, "conf_clustering_inside")
    outside <- SummarizedExperiment::assay(ae, "conf_clustering_outside")
    inside[, test] <- nei[, test]
    outside[, test] <- !nei[, test]
    SummarizedExperiment::assay(ae, "conf_clustering_inside") <- inside
    SummarizedExperiment::assay(ae, "conf_clustering_outside") <- outside
    SingleCellExperiment::altExp(out, "conformeR") <- ae

    expect_s3_class(plotter_conformal_clustering(out, "gene1"), "ggplot")
})

test_that("plotter_conformal_clustering validates min_cells_contour", {
    out <- make_mock_conformer_output(n_genes = 1, seed = 16)
    expect_error(
        plotter_conformal_clustering(out, "gene1", min_cells_contour = 0),
        "`min_cells_contour`"
    )
})
