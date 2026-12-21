#' Classifier features: predicted DE and LEMUR embedding
#' @noRd
.classifier_features <- function(pred_sce, gene_name) {
    expr_de <- SummarizedExperiment::assay(pred_sce, "DE")[gene_name, ]
    emb <- t(pred_sce$embedding)
    colnames(emb) <- paste0("dim", seq_len(ncol(emb)))
    X <- cbind(expr_de = as.numeric(expr_de), emb)
    rownames(X) <- colnames(pred_sce)
    X
}

#' Folds stratified by class, so every fold contains both labels.
#' @noRd
.stratified_folds <- function(y, nfolds) {
    foldid <- integer(length(y))
    for (cl in unique(y)) {
        i <- which(y == cl)
        foldid[i] <- sample(rep_len(seq_len(nfolds), length(i)))
        }
    foldid
}

#' Train a gene-specific classifier of neighborhood membership
#' Ridge-penalized logistic regression
#' @noRd
train_classifier <- function(pred_train, nei_train, gene_name, nfolds = 5,
    min_class = 3) {
    idx <- which(nei_train$name == gene_name)
    check_arg(
    length(idx) == 1L,
    sprintf(
        "Gene '%s' must appear exactly once in the training neighborhoods.",
        gene_name
    )
    )
    y <- as.numeric(nei_train$neighborhood[[idx]])
    n_minor <- min(sum(y == 1), sum(y == 0))
    const_model <- list(fit = NULL, const = mean(y))
    if (n_minor < min_class) return(const_model)

    X <- .classifier_features(pred_train, gene_name)
    k <- min(nfolds, n_minor)
    fit <- tryCatch(
        glmnet::cv.glmnet(
            X, y,
            family = "binomial", alpha = 0,
            standardize = TRUE,
            foldid = .stratified_folds(y, k)
        ),
        error = function(e) NULL
    )
    if (is.null(fit)) return(const_model)
    list(fit = fit, const = NA_real_)
}

#' Predict neighborhood membership probability for new cells
#' Uses the model fitted by `train_classifier`
#' @noRd
predict_classifier <- function(trained_classifier, pred_sce, gene_name) {
    clf <- trained_classifier[[gene_name]]
    check_arg(
        !is.null(clf),
        sprintf("No classifier was trained for gene '%s'.", gene_name)
    )
    pred <- if (is.null(clf$fit)) {
    rep(clf$const, ncol(pred_sce))
        } else {
    X_new <- .classifier_features(pred_sce, gene_name)
    as.numeric(stats::predict(clf$fit, newx = X_new, s = clf$fit$lambda.min,
    type = "response"))
    }
    data.frame(pred = unname(pred),cell_id = colnames(pred_sce),
    gene = gene_name
    )
}

#' Train one classifier per gene
#' @noRd
.fit_classifiers <- function(pred_sce, nei, genes) {
    stats::setNames(
        lapply(genes, \(g) train_classifier(pred_sce, nei, g)), genes)
}

#' Predicted probabilities of all genes' classifiers (one data frame per gene)
#' @noRd
.predict_all <- function(models, pred_sce, genes) {
    lapply(genes, \(g) predict_classifier(models, pred_sce, g))
}

#' Sample noisy neighborhood labels from predicted probabilities
#'
#' For each gene, the label of every cell is drawn from a Bernoulli
#' distribution with the predicted membership probability.
#' @noRd
.sample_noisy_labels <- function(pred_proba, genes) {
    tibble::tibble(
        name = genes,
        neighborhood = lapply(
            pred_proba, \(d) stats::rbinom(nrow(d), 1, d$pred) == 1
        )
    )
}

#' Restrict LEMUR neighborhoods to some genes and encode each neighborhood
#' as a logical vector over `cells`
#' @noRd
.nei_as_logical <- function(nei, genes, cells) {
    nei |>
        dplyr::filter(name %in% genes) |>
        dplyr::mutate(
            neighborhood = purrr::map(neighborhood, \(x) cells %in% x)
    )
}

#' Contrast parser for conformeR
#' @noRd
.build_lemur_contrast <- function(fit, column, levels = NULL) {
    col_data <- SummarizedExperiment::colData(fit)
        if (!column %in% colnames(col_data)) {
            stop(sprintf("'%s' is not a column of colData(sce).", column))
    }
        if (is.null(levels)) {
            vals <- col_data[[column]]
            lv <- if (is.factor(vals)) {
                levels(vals)
            } else {
                sort(unique(as.character(vals)))
    }
    lv <- lv[!is.na(lv)]
    if (length(lv) != 2) {
        stop(sprintf(
            "Column '%s' has %d levels (%s) - specify contrast_levels =
            c(level_of_interest, reference_level) explicitly.",
            column, length(lv), paste(lv, collapse = ", ")
        ))
    }
    levels <- lv
    }
    make_cond_call <- function(lvl) {
        args <- stats::setNames(list(lvl), column)
        rlang::call2("cond", !!!args)
    }
    rlang::expr(!!make_cond_call(levels[1]) - !!make_cond_call(levels[2]))
}


#' Conformal clustering prediction sets for one gene
#' @noRd
.conf_clustering_gene <- function(p_cal, p_test, gene, cells, n_cal, alpha) {
    s_cal <- 1 - pmax(p_cal, 1 - p_cal)
    k <- ceiling((n_cal + 1) * (1 - alpha))
    q <- if (k > n_cal) Inf else sort(s_cal)[k]
    data.frame(
        gene = gene, cell = cells,
        inside_cc = 1 - p_test <= q, outside_cc = p_test <= q,
        conf_quantile = q
    )
}

#' Calibration scores (1000 * neighborhood - pred) for all genes
#' @noRd
.calibration_scores <- function(pred_proba, nei_cal, cal_cells) {
    gt_cal <- nei_cal |>
        tidyr::unnest(neighborhood) |>
        dplyr::mutate(cell_id = rep(cal_cells, nrow(nei_cal))) |>
        dplyr::rename("gene" = "name")
    do.call(rbind.data.frame, pred_proba) |>
        dplyr::left_join(gt_cal, by = c("cell_id", "gene")) |>
        dplyr::mutate(scores_cal = 1000 * neighborhood - pred)
}

#' Randomised conformal p-values + BH selection for one gene
#' @noRd
.conf_selection_gene <- function(cal_scores, p_test, gene, cells, n_cal,
    alpha) {
    s_test <- -p_test
    below <- vapply(s_test, \(s) sum(cal_scores < s), numeric(1))
    ties <- vapply(s_test, \(s) sum(cal_scores == s), numeric(1))
    p <- (below + stats::runif(length(s_test)) * (1 + ties)) / (n_cal + 1)
    data.frame(
        gene = gene, cell = cells,
        inside_cs = stats::p.adjust(p, method = "BH") < alpha
    )
}

#' Collapse cell-level results into per-gene cell lists
#' @noRd
.summarise_sets <- function(res, alpha, keep_cq) {
    cols <- intersect(c("inside_cs", "inside_cc", "outside_cc"), names(res))
    res <- dplyr::group_by(res, gene)
    out <- if (keep_cq) {
        dplyr::summarise(res,
            dplyr::across(dplyr::all_of(cols), ~ list(cell[.x])),
            conf_quantile = mean(conf_quantile)
    )
    } else {
        dplyr::summarise(
            res,
            dplyr::across(dplyr::all_of(cols), ~ list(cell[.x]))
    )
    }
    dplyr::mutate(out, cp_alpha = alpha)
}
