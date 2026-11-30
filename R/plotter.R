#' Plot conformal selection results on the LEMUR embedding
#'
#' Visualizes gene-level differential expression and conformal selection
#' results on the aligned LEMUR UMAP embedding. For each gene, the cells of
#' the LEMUR neighborhood are colored by their predicted differential
#' expression, and every conformally selected cell is circled in green. When
#' a gene has at least \code{min_cells_contour} selected cells, density
#' contours of the selected cells are added to show where they concentrate.
#' The number of selected cells is given in each panel title.
#'
#' Density contours are normalized to their maximum, so they look the same
#' whether they summarise six cells or six hundred. They are therefore only
#' drawn for genes with enough selected cells; below that threshold the
#' individual cells are shown instead.
#'
#' @param conformer_output A \code{SingleCellExperiment} returned by
#' \code{\link{conformeR}} with \code{"conf_selection"} in \code{what}.
#' Only the test cells (\code{conformeR_split == "test"}) are plotted.
#' @param genes_to_plot Character vector specifying the genes to plot. They
#' must be among the \code{genes_of_interest} passed to \code{conformeR()}.
#' @param min_cells_contour Minimum number of selected cells for a gene
#' before density contours are drawn (default 30). Use \code{Inf} to never
#' draw contours.
#'
#' @return A single combined \code{ggplot}/\code{cowplot} object showing
#' differential expression and conformal selection results for all
#' requested genes on the aligned LEMUR UMAP embedding, with one shared
#' "Conformal selection" legend below the grid of gene panels.
#'
#' @examples
#' data("sce_reduced")
#' sce_conformer <- conformeR(sce_reduced,
#'     design_lemur = ~ patient_id + condition,
#'     contrast_column = "condition",
#'     n_embedding = 15,
#'     genes_of_interest = c(
#'         "ENSG00000163453",
#'         "ENSG00000163734"
#'     )
#' )
#' plotter_conformal_selection(sce_conformer,
#'     genes_to_plot = c(
#'         "ENSG00000163453",
#'         "ENSG00000163734"
#'     )
#' )
#'
#' @export

plotter_conformal_selection <- function(
    conformer_output, genes_to_plot, min_cells_contour = 30
) {
    .check_conformer_output(conformer_output, genes_to_plot, "conf_selection")
    check_arg( .is_number_in(min_cells_contour, 3, Inf, closed = c(TRUE, TRUE)),
    "`min_cells_contour` must be a number >= 3 (or Inf).")
    prep <- .prepare_conformal_data(conformer_output, genes_to_plot,
        c(inside_cs = "conf_selection"))
    n_sel <- tapply(prep$data$inside_cs, prep$data$gene, sum)
    levels(prep$data$gene) <- sprintf(
        "%s\n%d selected cell%s", levels(prep$data$gene), n_sel,
        ifelse(n_sel == 1, "", "s"))
    green <- "forestgreen"
    alpha <- \(de, m) scales::rescale(abs(de), to = c(0.05, 1))
    selection_layers <- function(d) {
        cd <- dplyr::filter(d, inside_cs)
        if (nrow(cd) == 0) return(NULL)
        points <- ggplot2::geom_point(
            data = cd, shape = 21, fill = NA, color = green,
            size = 1.6, stroke = 0.6)
        if (nrow(cd) < min_cells_contour ||
            length(unique(cd$umap[, 1])) < 2 ||
            length(unique(cd$umap[, 2])) < 2) {
            return(list(points))
        }
        list(
            ggplot2::geom_density_2d(data = cd, color = green, linewidth = 0.4,
                contour_var = "ndensity", bins = 5, alpha = 0.7),
            points
        )
    }
    plots <- .gene_panels(
    prep$data, prep$umap_fit, TRUE, alpha, selection_layers
    )
    legend <- .selection_legend(green, any(n_sel >= min_cells_contour))
    cowplot::plot_grid(
        .panel_row(plots, nrow = ceiling(length(genes_to_plot) / 4)),
        legend, ncol = 1, rel_heights = c(1, 0.05))
}

#' Plot conformal clustering results on the LEMUR embedding
#'
#' Visualizes gene-level differential expression and conformal clustering
#' results on the aligned LEMUR UMAP embedding. Each gene gets two panels,
#' stacked in an "Inside" and an "Outside" row. In each row, the cells of the
#' LEMUR neighborhood (respectively outside it) are colored by their
#' predicted differential expression. The conformal prediction sets are
#' overlaid in two groups:
#' \describe{
#' \item{Confident cells (black)}{Prediction set of size 1 matching the row,
#' i.e. confidently inside (or outside) the neighborhood.}
#' \item{Ambiguous cells (grey)}{Prediction set of size 0 or 2: the
#' assignment is uncertain at level \code{cp_alpha}. They are the same in
#' both rows.}
#' }
#' A group is drawn as density contours when it has at least
#' \code{min_cells_contour} cells, and as circled cells otherwise. Contours
#' are scaled by the number of cells, so their size and number of levels can
#' be compared between the two groups of a panel. The number of cells in
#' each group is given in each panel title.
#'
#' @param conformer_output A \code{SingleCellExperiment} returned by
#' \code{\link{conformeR}} with \code{"conf_clustering"} in \code{what}.
#' Only the test cells (\code{conformeR_split == "test"}) are plotted.
#' @param genes_to_plot Character vector specifying the genes to plot. They
#' must be among the \code{genes_of_interest} passed to \code{conformeR()}.
#' @param min_cells_contour Minimum number of cells in a group (confident or
#' ambiguous) before it is drawn as density contours rather than individual
#' cells (default 30). Use \code{Inf} to never draw contours.
#'
#' @return A single combined \code{ggplot}/\code{cowplot} object: the
#' "Inside" panel row stacked above the "Outside" panel row, each row
#' labeled accordingly, with one shared "Prediction set" legend (black =
#' confident, set size 1; grey = ambiguous, set size 0 or 2) below the
#' combined grid.
#'
#' @examples
#' data("sce_reduced")
#' sce_conformer <- conformeR(sce_reduced,
#'     design_lemur = ~ patient_id + condition,
#'     contrast_column = "condition",
#'     n_embedding = 15,
#'     genes_of_interest = c(
#'         "ENSG00000163453",
#'         "ENSG00000163734"
#'     )
#' )
#' plotter_conformal_clustering(sce_conformer,
#'     genes_to_plot = c(
#'         "ENSG00000163453",
#'         "ENSG00000163734"
#'     )
#' )
#'
#' @export
plotter_conformal_clustering <- function(
    conformer_output, genes_to_plot, min_cells_contour = 30
) {
    .check_conformer_output(
        conformer_output, genes_to_plot,
        c("conf_clustering_inside", "conf_clustering_outside")
    )
    check_arg(
        .is_number_in(min_cells_contour, 3, Inf, closed = c(TRUE, TRUE)),
        "`min_cells_contour` must be a number >= 3 (or Inf)."
    )
    prep <- .prepare_conformal_data(
        conformer_output, genes_to_plot,
        c(
            inside_cc = "conf_clustering_inside",
            outside_cc = "conf_clustering_outside"
        )
    )
    data <- dplyr::mutate(
        prep$data,
        set_size = inside_cc + outside_cc,
        set_group = factor(
            ifelse(set_size == 1, "confident", "ambiguous"),
            levels = c("confident", "ambiguous")
        )
    )
    colors <- c(confident = "black", ambiguous = "grey55")
    alpha <- \(de, m) pmin(abs(de) / (0.3 * m), 1)
    row <- \(inside) .clustering_row(
        data, prep$umap_fit, inside, alpha, colors, min_cells_contour
    )
    labels <- cowplot::plot_grid(
        .row_label("Inside"), .row_label("Outside"),
        ncol = 1
    )
    rows <- cowplot::plot_grid(row(TRUE), row(FALSE), ncol = 1)
    cowplot::plot_grid(
        cowplot::plot_grid(labels, rows, ncol = 2, rel_widths = c(0.04, 1)),
        .set_size_legend(colors),
        ncol = 1, rel_heights = c(1, 0.06)
    )
}

#' One panel row ("Inside" or "Outside") of plotter_conformal_clustering()
#' @noRd
.clustering_row <- function(
    data, umap_fit, inside, alpha, colors, min_cells_contour
) {
    keep <- data$set_group == "ambiguous" | data$inside_cc == inside
    groups <- data[keep, , drop = FALSE]
    counts <- table(groups$gene, groups$set_group)
    row_data <- data
    levels(row_data$gene) <- sprintf(
    "%s\n%d confident, %d ambiguous",
    levels(row_data$gene), counts[, "confident"],
    counts[, "ambiguous"]
    )
    layers <- \(d) .set_size_layers(
        dplyr::filter(
            d, set_group == "ambiguous" | inside_cc == .env$inside
        ),
        colors, min_cells_contour
    )
    .panel_row(.gene_panels(row_data, umap_fit, inside, alpha, layers))
}
