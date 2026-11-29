# GseaVis calls are isolated from ATOP validation and styling.

generate_gsea_running_raw_atop <- function(gsea_object,
                                            pathway_ids,
                                            pathway_labels,
                                            pathway_colours,
                                            highlighted_genes = NULL,
                                            highlight_colours = c("#00609D", "#C02635"),
                                            term_width = 20,
                                            legend_position = c(0.85, 0.8),
                                            subplot_type = 3) {
    if (!requireNamespace("GseaVis", quietly = TRUE)) {
        stop("Package 'GseaVis' is required for GSEA enrichment curves.", call. = FALSE)
    }

    # GseaVis groups hits by Description and indexes result rows by ID.
    ids <- as.character(gsea_object@result$ID)
    gsea_object@result$Description <- ids
    rownames(gsea_object@result) <- ids

    if (length(pathway_ids) == 1L) {
        return(GseaVis::gseaNb(
            object = gsea_object,
            geneSetID = pathway_ids[[1]],
            curveCol = pathway_colours[[1]],
            subPlot = subplot_type,
            addPval = FALSE,
            addGene = highlighted_genes,
            rankCol = c("#00609D", "white", "#C02635"),
            newHtCol = c("#00609D", "white", "#C02635"),
            htCol = highlight_colours
        ))
    }

    plot_object <- GseaVis::gseaNb(
        object = gsea_object,
        termWidth = term_width,
        legend.position = legend_position,
        geneSetID = pathway_ids,
        curveCol = pathway_colours,
        subPlot = subplot_type,
        addPval = FALSE,
        addGene = highlighted_genes,
        rankCol = c("#00609D", "white", "#C02635"),
            newHtCol = c("#00609D", "white", "#C02635"),
            htCol = highlight_colours,
        rmPrefix = FALSE
    )

    labels <- unname(pathway_labels[pathway_ids])
    if (!is.null(term_width) && is.finite(term_width) && term_width > 0) {
        labels <- stringr::str_wrap(labels, width = term_width)
    }
    pathway_scale <- ggplot2::scale_color_manual(
        values = stats::setNames(pathway_colours, pathway_ids),
        breaks = pathway_ids,
        labels = labels,
        name = "Pathway"
    )
    if (inherits(plot_object, "patchwork")) {
        plot_object[[1]] <- suppressMessages(plot_object[[1]] + pathway_scale)
    } else {
        plot_object <- suppressMessages(plot_object + pathway_scale)
    }
    plot_object
}
