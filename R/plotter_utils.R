#' Add custom axes and coordinate system for the UMAPs.
#' Source:
#' https://github.com/const-ae/lemur-Paper/blob/master/notebooks/util.R
#' @noRd
.small_axis <- function(
    label = NULL,
    fontsize = 7,
    arrow_length = 10,
    label_offset = 1,
    fix_coord = TRUE,
    remove_axes = TRUE,
    units = "mm", ...
) {
    coord <- if (fix_coord) {
        ggplot2::coord_fixed(clip = "off", ...)
    } else {
        NULL
    }
    axis_theme <- if (remove_axes) {
        ggplot2::theme(
            axis.line = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_blank(),
            axis.text = ggplot2::element_blank(),
            axis.title = ggplot2::element_blank()
        )
    } else {
        NULL
    }
    lines <- ggplot2::annotation_custom(grid::polylineGrob(
        x = ggplot2::unit(c(0, 0, arrow_length), units),
        y = ggplot2::unit(c(arrow_length, 0, 0), units),
        gp = grid::gpar(fill = "black"),
        arrow = grid::arrow(
            ends = "both",
            type = "closed",
            angle = 20,
            length =
                ggplot2::unit(arrow_length / 7, units)
        )
    ))
    text <- if (!is.null(label)) {
        ggplot2::annotation_custom(grid::textGrob(
            label = label, gp = grid::gpar(fontsize = fontsize),
            x = ggplot2::unit(label_offset, units),
            y = ggplot2::unit(label_offset, units), hjust = 0, vjust = 0
        ))
    } else {
        NULL
    }
    list(coord, axis_theme, lines, text)
}

#' Truncate a numeric value to a specified number of significant digits
#' Inspired from:
#' https://github.com/const-ae/lemur-Paper/blob/master/notebooks/util.R
#' @noRd

.signif_to_zero <- function(x, digits = 6) {
    n_signif_digits <- digits - ceiling(log10(abs(x)))
    sign(x) * floor(abs(x) * 10^n_signif_digits) / 10^n_signif_digits
}

#' Create a diverging colour scale for differential expression
#' Inspired from:
#' https://github.com/const-ae/lemur-Paper/blob/master/notebooks/util.R
#' @noRd
.scale_color_de_gradient <- function(
    abs_max,
    mid_width = 0.1, ...,
    oob = scales::squish,
    limits = c(-1, 1) * abs_max,
    breaks = c(-1, 0, 1) * .signif_to_zero(abs_max, 1)
) {
    colors <- c(scales::muted("blue"), "white", "white", scales::muted("red"))
    values <- c(0, 0.5 - mid_width / 2, 0.5 + mid_width / 2, 1)
    ggplot2::scale_color_gradientn(
        oob = oob,
        limits = limits,
        breaks = breaks,
        colors = colors,
        values = values, ...
    )
}

#' Shared theme for conformal plots
#' @noRd
.conformal_plot_theme <- function() {
    ggplot2::theme(
        strip.text.x = ggplot2::element_text(size = 12),
        strip.text.y = ggplot2::element_blank(),
        axis.text = ggplot2::element_text(size = 12),
        legend.text = ggplot2::element_text(size = 12),
        legend.key.width = ggplot2::unit(1, "cm"),
        legend.key.height = ggplot2::unit(3, "mm"),
        panel.spacing.x = ggplot2::unit(15, "mm"),
        panel.spacing.y = ggplot2::unit(8, "mm"),
        legend.position = "bottom",
        panel.background = ggplot2::element_rect(
            fill = "white", colour = NA
        ),
        plot.background = ggplot2::element_rect(
            fill = "white", colour = NA
        ),
        strip.background = ggplot2::element_rect(
            fill = "white", colour = NA
        ),
        panel.grid = ggplot2::element_blank()
    )
}

#' Add shared UMAP axes
#' @noRd
.add_lemur_axes <- function(p, umap_fit) {
    p +
        ggplot2::scale_x_continuous(
            limits = range(umap_fit[, 1]) * 1.1
        ) +
        ggplot2::scale_y_continuous(
            limits = range(umap_fit[, 2]) * 1.1
        ) +
        .small_axis(
            fontsize = 18,
            xlim = range(umap_fit[, 1]),
            ylim = range(umap_fit[, 2]),
            arrow_length = 6
        )
}

#' Long-format data (one row per test cell and gene) for the plots, built
#' from the SingleCellExperiment returned by conformeR()
#' @param conformer_output output of `conformeR()`
#' @param genes genes to plot
#' @param conf_assays named character vector, names = column names used by
#'   the plotting code, values = assay names of the "conformeR" altExp
#' @noRd
.prepare_conformal_data <- function(conformer_output, genes, conf_assays) {
    test <- which(conformer_output$conformeR_split == "test")
    ae <- SingleCellExperiment::altExp(conformer_output, "conformeR")
    ae <- ae[genes, test]
    cells <- colnames(conformer_output)[test]
    umap_fit <- as.data.frame(SingleCellExperiment::reducedDim(
        conformer_output, "LEMUR_aligned_UMAP"
    )[test, , drop = FALSE])
    rownames(umap_fit) <- NULL
    ## genes x cells assay -> vector ordered gene by gene
    as_long <- \(a) as.vector(t(SummarizedExperiment::assay(ae, a)))
    idx <- rep(seq_along(cells), times = length(genes))
    umap_long <- umap_fit[idx, , drop = FALSE]
    rownames(umap_long) <- NULL
    data <- tibble::tibble(
        cell = cells[idx],
        gene = factor(rep(genes, each = length(cells)), levels = genes),
        de = as_long("DE"),
        neighborhood = as_long("lemur_neighborhood"),
        umap = umap_long
    )
    for (col in names(conf_assays)) data[[col]] <- as_long(conf_assays[[col]])
    list(data = data, umap_fit = umap_fit)
}

#' One panel per gene; `extra(d)` for additional contours
#' @noRd
.gene_panels <- function(data, umap_fit, in_nei, alpha_fun, extra) {
    dplyr::group_by(data, gene) |>
        dplyr::group_map(\(d, key) {
            abs_max <- max(abs(stats::quantile(d$de, c(0.95, 0.05))))
            d$gene <- key[[1]][1]
            p <- ggplot2::ggplot(d, ggplot2::aes(
                x = umap[, 1],
                y = umap[, 2]
            )) +
                ggplot2::geom_point(
                    data = dplyr::filter(d, neighborhood == .env$in_nei),
                    ggplot2::aes(color = de, alpha = alpha_fun(de, abs_max)),
                    size = 0.5
                ) +
                ggplot2::scale_alpha_identity() +
                .scale_color_de_gradient(abs_max, mid_width = 0.2, name = "") +
                ggnewscale::new_scale_color() +
                ggplot2::facet_grid(cols = ggplot2::vars(gene)) +
                extra(d)
            .add_lemur_axes(p, umap_fit) + .conformal_plot_theme()
        })
}

#' Panels get-together
#' @noRd
.panel_row <- function(plots, nrow = 1) {
    cowplot::plot_grid(
        plotlist = plots, nrow = nrow,
        rel_widths = rep(1.4, length(plots))
    )
}

#' Conformal clustering layers: each group (confident / ambiguous) is drawn
#' as count-scaled density contours if it has at least `min_cells` cells, as
#' circled cells otherwise
#' @noRd
.set_size_layers <- function(d, colors, min_cells) {
    n_coord <- \(g) min(
        length(unique(d$umap[d$set_group == g, 1])),
        length(unique(d$umap[d$set_group == g, 2]))
    )
    n <- table(d$set_group)
    as_contour <- names(n)[n >= min_cells &
        vapply(names(n), n_coord, integer(1)) >= 2]
    dens <- d[d$set_group %in% as_contour, , drop = FALSE]
    pts <- d[!d$set_group %in% as_contour, , drop = FALSE]
    layers <- list()
    if (nrow(dens) > 0) {
        layers <- c(layers, list(ggplot2::geom_density_2d(
            data = dens,
            ggplot2::aes(color = set_group, group = set_group),
            contour_var = "count", bins = 6, linewidth = 0.4,
            show.legend = FALSE
        )))
    }
    if (nrow(pts) > 0) {
        layers <- c(layers, list(ggplot2::geom_point(
            data = pts, ggplot2::aes(color = set_group),
            shape = 21, fill = NA, size = 1.6, stroke = 0.6,
            show.legend = FALSE
        )))
    }
    c(layers, list(ggplot2::scale_color_manual(
        values = colors, guide = "none", drop = FALSE
    )))
}

#' Common legend for conformal clustering: confident / ambiguous cells,
#' shown as circles (small groups) or contours (large groups)
#' @noRd
.set_size_legend <- function(colors) {
    labs <- c(
        confident = "Confident (set size 1)",
        ambiguous = "Ambiguous (set size 0 or 2)"
    )
    df <- data.frame(
        x = rep(c(0, 1), times = 2),
        y = rep(c(1, 2), each = 2),
        grp = factor(rep(names(colors), each = 2), levels = names(colors))
    )
    p <- ggplot2::ggplot(df, ggplot2::aes(
        x = x, y = y, color = grp,
        group = grp
    )) +
        ggplot2::geom_point(shape = 21, fill = NA, size = 2, stroke = 0.7) +
        ggplot2::geom_line(linewidth = 0.5) +
        ggplot2::scale_color_manual(
            values = colors, labels = labs[names(colors)],
            name = "Prediction set"
        ) +
        ggplot2::theme(
            legend.position = "bottom",
            legend.title = ggplot2::element_text(
                size = 12, margin = ggplot2::margin(r = 12)
            ),
            legend.text = ggplot2::element_text(
                size = 12, margin = ggplot2::margin(l = 4, r = 20)
            ),
            legend.key = ggplot2::element_rect(fill = "white", colour = NA),
            legend.key.width = ggplot2::unit(8, "mm"),
            legend.background = ggplot2::element_rect(
                fill = "white", colour = NA
            )
        )
    cowplot::get_legend(p)
}

#' Y-axis labels ("Inside" / "Outside") (conformal clustering)
#' @noRd
.row_label <- function(text) {
    cowplot::ggdraw() +
        cowplot::draw_label(text, angle = 90, size = 14, fontface = "bold")
}

#' Common legend for conformal selection: circled cells and, if drawn,
#' density contours
#' @noRd
.selection_legend <- function(color, with_contours) {
    keys <- c("Conformally selected cell", "Density of selected cells")
    if (!with_contours) keys <- keys[1]
    df <- data.frame(
        x = rep(c(0, 1), times = length(keys)),
        y = rep(seq_along(keys), each = 2),
        grp = factor(rep(keys, each = 2), levels = keys)
    )
    cols <- stats::setNames(rep(color, length(keys)), keys)
    p <- ggplot2::ggplot(df, ggplot2::aes(
        x = x, y = y, color = grp,
        group = grp
    )) +
        ggplot2::geom_point(shape = 21, fill = NA, size = 2, stroke = 0.7) +
        ggplot2::geom_line(linewidth = 0.5) +
        ggplot2::scale_color_manual(values = cols, name = NULL) +
        ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(
            shape = c(21, NA)[seq_along(keys)],
            linetype = c(0, 1)[seq_along(keys)]
        ))) +
        ggplot2::theme(
            legend.position = "bottom",
            legend.text = ggplot2::element_text(
                size = 12, margin = ggplot2::margin(l = 4, r = 20)
            ),
            legend.key = ggplot2::element_rect(fill = "white", colour = NA),
            legend.key.width = ggplot2::unit(8, "mm"),
            legend.background = ggplot2::element_rect(
                fill = "white", colour = NA
            ),
            legend.box.margin = ggplot2::margin(t = -10, r = 0, b = 0, l = 0)
        )
    cowplot::get_legend(p)
}
