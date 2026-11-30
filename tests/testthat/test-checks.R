test_that("check_arg stops with the message unless the condition is TRUE", {
    expect_invisible(check_arg(TRUE, "boom"))
    expect_error(check_arg(FALSE, "boom"), "boom")
    expect_error(check_arg(NA, "boom"), "boom")
    expect_error(check_arg(c(TRUE, TRUE), "boom"), "boom")
})

test_that(".is_number_in checks scalar numbers and bounds", {
    expect_true(.is_number_in(0.5, 0, 1))
    expect_false(.is_number_in(0, 0, 1))
    expect_true(.is_number_in(0, 0, 1, closed = c(TRUE, FALSE)))
    expect_false(.is_number_in(1, 0, 1))
    expect_false(.is_number_in(NA_real_, 0, 1))
    expect_false(.is_number_in(c(0.2, 0.3), 0, 1))
    expect_false(.is_number_in("0.5", 0, 1))
})

test_that(".check_what accepts only the two conformal procedures", {
    expect_invisible(.check_what("conf_selection"))
    expect_invisible(.check_what(c("conf_clustering", "conf_selection")))
    expect_error(.check_what("selection"), "`what`")
    expect_error(.check_what(NULL), "`what`")
})

test_that(".check_calibration_size warns only for conformal clustering", {
    expect_warning(
        .check_calibration_size(10, 0.05, "conf_clustering"),
        "too small"
    )
    expect_silent(.check_calibration_size(10, 0.05, "conf_selection"))
    expect_silent(.check_calibration_size(100, 0.05, "conf_clustering"))
})

test_that(".check_conformer_output accepts a conformeR output", {
    out <- make_mock_conformer_output(n_genes = 2)
    expect_invisible(.check_conformer_output(out, "gene1", "conf_selection"))
})
