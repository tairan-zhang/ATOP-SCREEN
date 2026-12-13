# Adaptive Top-N gene scoring is kept independent from input and permutation IO.

atop_top_n <- local({
    numerator <- 2
    denominator <- 3

    score <- function(effects) {
        retained <- ceiling(numerator * length(effects) / denominator)
        ordered <- sort(effects, na.last = NA)
        c(
            positive = mean(rev(utils::tail(ordered, retained)), na.rm = TRUE),
            negative = mean(utils::head(ordered, retained), na.rm = TRUE),
            retained = retained
        )
    }

    list(
        score = score,
        fraction = numerator / denominator,
        rule = sprintf("ceiling(%d * retained_guides / %d)", numerator, denominator),
        ratio = list(numerator = numerator, denominator = denominator)
    )
}, envir = new.env(parent = baseenv()))

atop_score_genes <- function(ranked_guides, guide_counts, gene_col, min_sgrna_threshold) {
    grouped <- dplyr::group_by(ranked_guides, .data[[gene_col]])
    guide_rows <- dplyr::group_rows(grouped)
    eligible <- lengths(guide_rows) >= max(1L, min_sgrna_threshold)
    summary <- dplyr::group_keys(grouped)[eligible, , drop = FALSE]
    scores <- vapply(
        guide_rows[eligible],
        function(rows) atop_top_n$score(ranked_guides$diff_score[rows]),
        c(positive = 0, negative = 0, retained = 0)
    )
    summary$GenePositiveScore <- scores["positive", ]
    summary$n_sgrnas_used_pos <- scores["retained", ]
    summary$GeneNegativeScore <- scores["negative", ]
    summary$n_sgrnas_used_neg <- scores["retained", ]
    summary <- dplyr::left_join(summary, guide_counts, by = gene_col)
    dplyr::mutate(
        dplyr::arrange(summary, .data$GeneNegativeScore),
        GenePositiveRank = rank(-.data$GenePositiveScore, ties.method = "first", na.last = "keep"),
        GeneNegativeRank = rank(.data$GeneNegativeScore, ties.method = "first", na.last = "keep")
    )
}

atop_apply_bh_correction <- function(summary) {
    for (direction in c("positive", "negative")) {
        source <- paste0("P_", direction)
        target <- paste0(source, "_adj_bh")
        summary[[target]] <- rep(NA_real_, nrow(summary))
        valid <- !is.na(summary[[source]])
        if (any(valid)) summary[[target]][valid] <- stats::p.adjust(summary[[source]][valid], method = "BH")
    }
    summary
}
