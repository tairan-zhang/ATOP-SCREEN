# Keep leading zeroes. Use longer suffixes when two IDs end in the same digits.
paired_sgrna_labels <- function(ids) {
    ids <- as.character(ids)
    digits <- sub("^.*[^0-9]([0-9]+)$", "\\1", ids)
    numeric_id <- grepl("^[0-9]+$", digits)
    for (width in seq.int(2L, max(2L, nchar(digits[numeric_id])))) {
        labels <- ids
        labels[numeric_id] <- substring(digits[numeric_id], pmax(1L, nchar(digits[numeric_id]) - width + 1L))
        if (!anyDuplicated(labels)) return(labels)
    }
    ids
}

#' Compare normalized read counts for a gene's sgRNAs across two conditions.
generate_sgrna_paired_plot <- function(normalized_counts_df,
                                      target_gene_id,
                                      sgrna_id_col,
                                      gene_col,
                                      condition_1_col,
                                      condition_2_col,
                                      condition_1_label = NULL,
                                      condition_2_label = NULL,
                                      color_condition_1 = "#4878A8",
                                      color_condition_2 = "#CB8759",
                                      connecting_line_color = "#929BA5",
                                      connecting_line_size = 0.5,
                                      connecting_line_alpha = 0.7,
                                      point_size = 2.5,
                                      point_alpha = 0.8,
                                      plot_title = NULL,
                                      y_axis_label = "Normalized read count",
                                      base_font_size = 8,
                                      font_family = "Helvetica",
                                      count_scale = c("linear", "log10p1"),
                                      show_numbers = FALSE,
                                      dash_direction = c("none", "increase", "decrease")) {
    dash_direction <- match.arg(dash_direction)
    count_scale <- match.arg(count_scale)
    atop_require_columns(normalized_counts_df, c(sgrna_id_col, gene_col, condition_1_col, condition_2_col), "Normalized count data")
    rows <- dplyr::filter(normalized_counts_df, .data[[gene_col]] == target_gene_id)
    if (nrow(rows) == 0L) stop("Target gene was not found in normalized counts: ", target_gene_id, call. = FALSE)
    rows <- dplyr::transmute(
        rows, sgrna = .data[[sgrna_id_col]],
        condition_1 = as.numeric(.data[[condition_1_col]]), condition_2 = as.numeric(.data[[condition_2_col]])
    )
    # Resolve suffix collisions before removing incomplete pairs, so IDs stay
    # consistent when another pair from the same table is displayed.
    if (isTRUE(show_numbers)) rows$number <- paired_sgrna_labels(rows$sgrna)
    rows <- stats::na.omit(rows)
    if (nrow(rows) == 0L) stop("The selected gene has no complete paired sgRNA measurements.", call. = FALSE)
    # Compare the displayed pair before transforming the axis. Equal values stay solid.
    rows$line_type <- ifelse(switch(dash_direction,
        increase = rows$condition_2 > rows$condition_1,
        decrease = rows$condition_2 < rows$condition_1,
        none = rep(FALSE, nrow(rows))
    ), "dashed", "solid")
    labels <- c(condition_1_label %||% condition_1_col, condition_2_label %||% condition_2_col)
    long_data <- tidyr::pivot_longer(rows, c("condition_1", "condition_2"), names_to = "group", values_to = "value")
    long_data$group <- factor(long_data$group, levels = c("condition_1", "condition_2"), labels = labels)
    padding <- ggplot2::expansion(mult = c(0.03, 0.10))
    count_axis <- ggplot2::scale_y_continuous(expand = padding)
    if (count_scale == "log10p1") {
        peak <- max(long_data$value)
        ticks <- if (peak < 10) c(0, 1, 2, 5, 10) else {
            powers <- seq.int(1, floor(log10(peak)))
            c(0, if (peak < 100) 1, 10^powers)
        }
        log_counts <- scales::new_transform(
            "log10p1", transform = function(x) log1p(x) / log(10),
            inverse = function(z) expm1(z * log(10)), domain = c(0, Inf)
        )
        count_axis <- ggplot2::scale_y_continuous(
            transform = log_counts, limits = c(0, NA), breaks = ticks,
            labels = scales::label_number(scale_cut = scales::cut_short_scale()), expand = padding
        )
        y_axis_label <- paste0(y_axis_label, "\nlog10(count + 1) scale")
    }
    plot <- ggplot2::ggplot(long_data, ggplot2::aes(x = .data$group, y = .data$value, colour = .data$group)) +
        ggplot2::geom_line(ggplot2::aes(group = .data$sgrna, linetype = .data$line_type),
            colour = connecting_line_color, linewidth = connecting_line_size, alpha = connecting_line_alpha) +
        ggplot2::scale_linetype_identity() +
        ggplot2::geom_point(size = point_size, alpha = point_alpha) +
        ggplot2::scale_colour_manual(name = NULL, values = stats::setNames(c(color_condition_1, color_condition_2), labels)) +
        count_axis +
        ggplot2::labs(y = y_axis_label, x = NULL, title = plot_title %||% paste("sgRNA paired plot for", target_gene_id)) +
        ggpubr::theme_pubr(base_size = base_font_size, base_family = font_family) +
        atop_plot_text_theme(base_font_size, font_family) +
        ggplot2::theme(legend.position = "top", legend.key.width = grid::unit(3, "mm"), plot.margin = ggplot2::margin(3, 4, 3, 4))
    if (!isTRUE(show_numbers)) return(plot)

    plot + ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = c(0.42, 0.85))) +
        ggrepel::geom_text_repel(
            data = rows, inherit.aes = FALSE, show.legend = FALSE,
            mapping = ggplot2::aes(x = 2, y = .data$condition_2, label = .data$number),
            family = font_family, size = atop_font_size_mm(base_font_size), colour = "#26333D",
            direction = "y", nudge_x = 0.32, hjust = 0, seed = 1, max.overlaps = Inf,
            min.segment.length = 0, segment.color = connecting_line_color, segment.size = 0.25,
            box.padding = 0.12, point.padding = 0.15, point.size = point_size
        )
}
