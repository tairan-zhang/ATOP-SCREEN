normalize_visualization_color <- function(value, fallback) {
    candidate <- as.character((value %||% fallback)[[1L]])
    valid <- tryCatch(
        {
            grDevices::col2rgb(candidate)
            TRUE
        },
        error = function(error) FALSE
    )
    if (valid) candidate else fallback
}

resolve_visualization_parameters <- function(value = NULL) {
    value <- value %||% list()
    settings <- request_defaults$visualization
    plot_type <- as.character((value[["plotType"]] %||% settings$parameters$plotType)[[1L]])
    direction <- as.character((value[["direction"]] %||% settings$parameters$direction)[[1L]])
    if (!identical(direction, "negative")) direction <- settings$parameters$direction

    sections <- Filter(function(plots) plot_type %in% names(plots), settings$plotSections)
    if (length(sections) != 1L) stop("Unsupported visualization type: ", plot_type)
    dimensions <- sections[[1L]][[plot_type]]
    palette <- unlist(settings$palette)
    color_roles <- c(settings$colors, settings$rankingColors[[direction]])
    colors <- setNames(as.list(palette[unlist(color_roles, use.names = FALSE)]), names(color_roles))
    defaults <- c(settings$parameters, dimensions, colors)
    params <- defaults
    for (key in intersect(names(params), names(value))) {
        if (!is.null(value[[key]])) params[[key]] <- value[[key]]
    }
    # Older direct requests predate the statistic selector and rendered nominal P.
    if (identical(plot_type, "gene_volcano")) {
        params$volcanoStatistic <- match.arg(value[["volcanoStatistic"]] %||% "nominal", c("nominal", "bh"))
    }
    scalar <- function(key) (params[[key]] %||% defaults[[key]])[[1L]]

    params$plotType <- plot_type
    params$section <- names(sections)[[1L]]
    params$direction <- direction
    for (key in names(settings$numericBounds)) {
        bounds <- settings$numericBounds[[key]]
        number <- if (isTRUE(bounds$integer)) as.integer(scalar(key)) else as.numeric(scalar(key))
        if (!is.null(bounds$max)) number <- min(bounds$max, number)
        params[[key]] <- max(bounds$min, number)
    }
    # The volcano plot uses a logarithmic cutoff, including for a requested zero.
    params$pValueCutoff <- max(.Machine$double.xmin, params$pValueCutoff)
    params$width <- params$widthCm / 2.54
    params$height <- params$heightCm / 2.54
    params$pathwayWrapWidth <- max(8L, as.integer(scalar("pathwayWrapWidth")))
    params$gseaTermWidth <- max(8L, as.integer(scalar("gseaTermWidth")))
    params$subplotType <- max(1L, min(3L, as.integer(scalar("subplotType"))))
    params$showSgrnaNumbers <- isTRUE(params$showSgrnaNumbers)
    params$pairedDashDirection <- match.arg(scalar("pairedDashDirection"), c("none", "increase", "decrease"))
    params$showNes <- isTRUE(params$showNes)
    params$showPvalue <- isTRUE(params$showPvalue)
    params$pvalueType <- if (identical(as.character(scalar("pvalueType")), "pvalue")) "pvalue" else defaults$pvalueType
    params$showRankExplanation <- isTRUE(params$showRankExplanation)
    params$rankPositiveLabel <- as.character(scalar("rankPositiveLabel"))
    params$rankNegativeLabel <- as.character(scalar("rankNegativeLabel"))
    params$targetGene <- if (is.null(params$targetGene)) NULL else as.character(params$targetGene[[1]])
    params$pathwayIds <- as.character(unlist(params$pathwayIds, use.names = FALSE))
    params$pathwayColors <- as.character(params$pathwayColors)
    params$labelGenes <- as.character(unlist(params$labelGenes, use.names = FALSE))
    params$knownGenes <- as.character(unlist(params$knownGenes, use.names = FALSE))
    params$highlightedGenes <- as.character(unlist(params$highlightedGenes, use.names = FALSE))
    for (key in names(colors)) {
        params[[key]] <- normalize_visualization_color(params[[key]], colors[[key]])
    }
    params$condition1Column <- if (is.null(params$condition1Column)) NULL else as.character(params$condition1Column[[1]])
    params$condition2Column <- if (is.null(params$condition2Column)) NULL else as.character(params$condition2Column[[1]])
    params
}

save_plot_assets <- function(plot_obj, output_dir, stem, width, height, png_dpi) {
    if (is.null(output_dir) || !nzchar(as.character(output_dir))) stop("Visualization output directory is missing")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    output_dir <- normalizePath(output_dir, mustWork = TRUE)
    formats <- names(figure_formats)
    paths <- as.list(stats::setNames(file.path(output_dir, paste0(stem, ".", formats)), formats))

    render_with_device <- function(open_device) {
        previous_device <- grDevices::dev.cur()
        tryCatch(
            {
                open_device()
                print(plot_obj)
            },
            finally = {
                if (grDevices::dev.cur() != previous_device) grDevices::dev.off()
            }
        )
    }

    render_svg_in_clean_process <- function() {
        renderer <- file.path(analysis_root, "inst", "worker", "renderers", "svg_renderer.R")
        if (!file.exists(renderer)) stop("SVG renderer is missing: ", renderer, call. = FALSE)
        plot_snapshot <- tempfile(pattern = "atop-svg-", tmpdir = output_dir, fileext = ".rds")
        on.exit(unlink(plot_snapshot, force = TRUE), add = TRUE)
        saveRDS(plot_obj, plot_snapshot, compress = FALSE)
        output <- system2(
            file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"),
            args = c(
                "--vanilla",
                shQuote(renderer),
                shQuote(plot_snapshot),
                shQuote(paths$svg),
                as.character(width),
                as.character(height)
            ),
            stdout = TRUE,
            stderr = TRUE
        )
        status <- attr(output, "status") %||% 0L
        if (!identical(as.integer(status), 0L) || !file.exists(paths$svg)) {
            stop("Failed to render SVG: ", paste(output, collapse = "\n"), call. = FALSE)
        }
    }

    render_svg_in_clean_process()

    render_with_device(function() {
        if (requireNamespace("ragg", quietly = TRUE)) {
            ragg::agg_png(paths$png, width = width, height = height, units = "in", res = png_dpi)
        } else {
            grDevices::png(paths$png, width = round(width * png_dpi), height = round(height * png_dpi), res = png_dpi)
        }
    })

    render_with_device(function() {
        if (identical(Sys.info()[["sysname"]], "Darwin") && capabilities("aqua")) {
            grDevices::quartz(type = "pdf", file = paths$pdf, width = width, height = height, family = "Helvetica")
        } else {
            grDevices::pdf(paths$pdf, width = width, height = height, onefile = FALSE, family = "Helvetica")
        }
    })

    lapply(paths, normalizePath, mustWork = TRUE)
}

visualization_title <- function(params) {
    params$title %||% switch(
        params$plotType,
        gene_volcano = "Volcano",
        gene_ranking = paste("Top", params$direction, "gene scores"),
        gsea_lollipop = paste(if (params$direction == "negative") "Negative" else "Positive", "GSEA pathways"),
        gsea_running = paste(if (params$direction == "negative") "Negative" else "Positive", "GSEA running plot"),
        sgrna_paired = paste("sgRNA counts:", params$targetGene %||% "selected gene")
    )
}

create_gene_plot <- function(plot_type, params, title, screen) {
    gene_data <- screen$gene_summary_data
    gene_column <- screen$params$gene_col %||% "Gene"
    atop_require_columns(gene_data, gene_column, "Gene summary")
    gene_data$Gene <- gene_data[[gene_column]]
    switch(
        plot_type,
        gene_volcano = generate_volcano_plot(
            data = gene_data,
            statistic = params$volcanoStatistic,
            p_value_cutoff = params$pValueCutoff,
            score_cutoff = params$scoreCutoff,
            label_genes = params$labelGenes,
            col_up = params$colUp,
            col_down = params$colDown,
            col_ns = params$colNs,
            plot_title = title,
            font_family = "Helvetica",
            base_font_size = params$fontSizePt
        ),
        gene_ranking = generate_ranking_plot(
            data = gene_data,
            type = params$direction,
            top_n = params$topN,
            gradient_low = params$gradientLow,
            gradient_high = params$gradientHigh,
            known_genes = params$knownGenes,
            plot_title = title,
            font_family = "Helvetica",
            base_font_size = params$fontSizePt
        )
    )
}

create_gsea_plot <- function(plot_type, params, title, pathways) {
    if (is.null(pathways)) stop("Run GSEA before creating a pathway visualization")
    negative <- identical(params$direction, "negative")
    result_table <- if (negative) pathways$gsea_results_negative_df else pathways$gsea_results_positive_df
    if (plot_type == "gsea_lollipop") {
        return(generate_gsea_lollipop_plot(
            gsea_data_input_df = result_table,
            analysis_type_label = if (negative) "Negative" else "Positive",
            num_pathways_to_plot = params$topN,
            plot_title_main = title,
            pathway_wrap_width = params$pathwayWrapWidth,
            positive_color = params$positiveColor,
            negative_color = params$negativeColor,
            font_family = "Helvetica",
            base_font_size = params$fontSizePt
        ))
    }
    if (!requireNamespace("GseaVis", quietly = TRUE)) stop("Package 'GseaVis' is required for running plots")
    gsea_object <- if (negative) pathways$gsea_object_negative else pathways$gsea_object_positive
    if (is.null(gsea_object)) stop("No GSEA object is available for the selected direction")
    pathway_ids <- params$pathwayIds
    if (length(pathway_ids) == 0L && !is.null(result_table) && nrow(result_table) > 0L) {
        pathway_ids <- head(as.character(result_table$ID), 1L)
    }
    generate_gsea_enrichment_plot_atop(
        gsea_object = gsea_object,
        plot_title = params$title,
        pathway_ids = pathway_ids,
        pathway_colours = params$pathwayColors,
        highlighted_genes = params$highlightedGenes,
        term_width = params$gseaTermWidth,
        legend_position = c(params$legendX, params$legendY),
        subplot_type = params$subplotType,
        base_font_size = params$fontSizePt,
        font_family = "Helvetica",
        direction = params$direction,
        show_nes = params$showNes,
        show_pvalue = params$showPvalue,
        pvalue_type = params$pvalueType,
        show_rank_explanation = params$showRankExplanation,
        rank_positive_label = params$rankPositiveLabel,
        rank_negative_label = params$rankNegativeLabel,
        pathway_palette = unlist(request_defaults$visualization$palette)
    )
}

paired_count_columns <- function(screen) {
    normalized <- screen$normalized_counts
    if (is.null(normalized)) return(NULL)
    params <- screen$params
    ids <- c(params$gRNA_col, params$gene_col, params$sequence_col)
    available <- setdiff(names(normalized), ids)
    first_group <- intersect(unlist(params$condition1_replicate_cols, use.names = FALSE), available)
    second_group <- intersect(unlist(params$condition2_replicate_cols, use.names = FALSE), available)
    columns <- unique(c(first_group, second_group, available))
    first <- head(columns, 1L)
    second <- head(setdiff(c(second_group, columns), first), 1L)
    list(
        columns = I(columns),
        defaultFirst = if (length(first)) first[[1L]] else NULL,
        defaultSecond = if (length(second)) second[[1L]] else NULL
    )
}

resolve_sgrna_plot_parameters <- function(params, screen) {
    counts <- paired_count_columns(screen)
    if (is.null(counts)) stop("Normalized counts are not available for paired plotting")
    if (is.null(params$targetGene) || !nzchar(params$targetGene)) stop("Select a target gene for the sgRNA paired plot")
    select_condition_column <- function(explicit_column, default_column, label) {
        selected_column <- explicit_column %||% default_column
        if (is.null(selected_column) || !nzchar(selected_column)) {
            stop("Select a ", label, " count column for the sgRNA paired plot", call. = FALSE)
        }
        if (!selected_column %in% counts$columns) {
            stop("The selected ", label, " count column is not available: ", selected_column, call. = FALSE)
        }
        selected_column
    }
    params$condition1Column <- select_condition_column(params$condition1Column, counts$defaultFirst, "first group")
    params$condition2Column <- select_condition_column(params$condition2Column, counts$defaultSecond, "second group")
    if (identical(params$condition1Column, params$condition2Column)) {
        stop("Select two different count columns for the sgRNA paired plot", call. = FALSE)
    }
    params
}

create_sgrna_plot <- function(params, title, screen) {
    analysis_params <- screen$params
    generate_sgrna_paired_plot(
        normalized_counts_df = screen$normalized_counts,
        target_gene_id = params$targetGene,
        sgrna_id_col = as.character(analysis_params$gRNA_col),
        gene_col = as.character(analysis_params$gene_col),
        condition_1_col = params$condition1Column,
        condition_2_col = params$condition2Column,
        color_condition_1 = params$condition1Color,
        color_condition_2 = params$condition2Color,
        connecting_line_color = params$connectingLineColor,
        count_scale = params$pairedCountScale,
        show_numbers = params$showSgrnaNumbers,
        dash_direction = params$pairedDashDirection,
        plot_title = title,
        font_family = "Helvetica",
        base_font_size = params$fontSizePt
    )
}

run_visualization <- function(request) {
    source_modules()
    params <- resolve_visualization_parameters(request$parameters)
    needs_gsea <- identical(params$section, "pathway")
    recover_project_state(request, needs_gsea = needs_gsea)
    screen <- state$workspace$screen$result
    pathways <- state$workspace$pathway$result
    if (is.null(screen)) stop("Complete data processing before creating a visualization")
    if (params$section == "sgrna") params <- resolve_sgrna_plot_parameters(params, screen)
    title <- visualization_title(params)
    plot_obj <- switch(
        params$section,
        gene = create_gene_plot(params$plotType, params, title, screen),
        pathway = create_gsea_plot(params$plotType, params, title, pathways),
        sgrna = create_sgrna_plot(params, title, screen),
        stop("Unsupported visualization section: ", params$section)
    )
    if (params$plotType == "sgrna_paired" && params$widthCm < 5) {
        plot_obj <- plot_obj + ggplot2::theme(legend.position = "none")
    }
    stem <- paste0(
        "atop-", gsub("[^A-Za-z0-9_-]", "-", params$plotType), "-",
        gsub("[^A-Za-z0-9_-]", "-", request$id %||% "plot")
    )
    settings <- params[setdiff(names(params), c("section", "width", "height"))]
    curves <- attr(plot_obj, "atop_pathway_curves", exact = TRUE)
    settings[names(curves)] <- curves
    settings$significanceColumn <- attr(plot_obj, "atop_significance_column", exact = TRUE)
    settings <- with_runtime_provenance(settings)
    assets <- save_plot_assets(plot_obj, request$artifactDir, stem, params$width, params$height, params$pngDpi)
    result <- list(status = "completed", plotType = params$plotType, title = title, parameters = settings, assets = assets)
    result$screenCheckpointId <- screen[["checkpointId"]]
    if (needs_gsea) result$gseaCheckpointId <- pathways[["checkpointId"]]
    result
}
