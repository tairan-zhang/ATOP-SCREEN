health_result <- function(request) {
    source_modules()
    packages <- list(
        jsonlite = TRUE,
        dplyr = requireNamespace("dplyr", quietly = TRUE),
        readxl = requireNamespace("readxl", quietly = TRUE),
        Rcpp = requireNamespace("Rcpp", quietly = TRUE),
        clusterProfiler = requireNamespace("clusterProfiler", quietly = TRUE),
        ggplot2 = requireNamespace("ggplot2", quietly = TRUE),
        ggpubr = requireNamespace("ggpubr", quietly = TRUE),
        ggrepel = requireNamespace("ggrepel", quietly = TRUE),
        patchwork = requireNamespace("patchwork", quietly = TRUE),
        svglite = requireNamespace("svglite", quietly = TRUE)
    )
    list(
        status = "ready",
        analysisRoot = analysis_root,
        runtimeRoot = runtime_root,
        rVersion = R.version.string,
        loadedModules = state$loaded,
        functions = list(
            process = exists("perform_crispr_screen_analysis", mode = "function"),
            gsea = exists("perform_gsea_analysis_clusterprofiler", mode = "function"),
            plots = exists("generate_volcano_plot", mode = "function")
        ),
        packages = packages
    )
}

run_with_input_snapshot <- function(request, field, handler) {
    source <- request[[field]]
    if (!is.character(source) || length(source) != 1L || !nzchar(source) || !file.exists(source)) {
        stop(if (field == "gmtPath") "Select a valid GMT file before running GSEA" else "A data file path is required")
    }
    source <- normalizePath(enc2utf8(source), mustWork = TRUE)
    artifact_dir <- request[["artifactDir"]]
    persistent <- !is.null(artifact_dir) && nzchar(artifact_dir)
    root <- if (persistent) artifact_dir else tempdir()
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    staging <- tempfile("input-", tmpdir = root)
    if (!dir.create(staging)) stop("Could not prepare the analysis input")
    keep <- FALSE
    on.exit(if (!keep) unlink(staging, recursive = TRUE), add = TRUE)

    target <- file.path(staging, basename(source))
    if (!file.copy(source, target, copy.mode = FALSE)) stop("Could not capture the analysis input")
    request[[field]] <- normalizePath(target, mustWork = TRUE)
    request[["inputSha256"]] <- digest::digest(file = target, algo = "sha256", serialize = FALSE)
    expected <- request[["expectedInputSha256"]]
    if (!is.null(expected) && !identical(expected, request[["inputSha256"]])) {
        label <- if (field == "gmtPath") "GMT file" else "count matrix"
        stop("The saved ", label, " has changed. Select the file again to use its current contents.", call. = FALSE)
    }
    result <- handler(request)
    if (persistent) {
        result$inputSnapshot <- request[[field]]
        keep <- TRUE
    }
    result
}

screen_preview_rows <- 30L

screen_input_preview <- function(path, data) {
    preview <- compact_table(data, rows = screen_preview_rows)
    list(
        columns = names(data),
        preview = preview,
        previewRows = nrow(preview),
        fileSize = as.numeric(file.info(path)$size)
    )
}

inspect_file <- function(request) {
    read_preview <- function(input) {
        data <- read_screen_file(input$path, preview_rows = screen_preview_rows)
        c(list(
            path = normalizePath(request$path, mustWork = TRUE),
            fileName = basename(request$path)
        ), screen_input_preview(input$path, data))
    }
    if (is.null(request[["expectedInputSha256"]])) return(read_preview(request))
    run_with_input_snapshot(request[c("path", "expectedInputSha256")], "path", read_preview)
}

merge_defaults <- function(values, defaults) {
    values <- values %||% list()
    for (key in names(defaults)) if (is.null(values[[key]])) values[[key]] <- defaults[[key]]
    values
}

preview_ncs <- function(request) {
    source_modules("analysis")
    params <- merge_defaults(request$parameters, request_defaults$screen)
    params$run_mageck <- NULL
    cutoff <- atop_scalar(params$ncs_threshold, "NCS cutoff", 0, maximum = 1)
    params$ncs_threshold <- 0
    params$N_perm <- 0L
    params$progress_callback <- worker_progress(request[["id"]])
    params$raw_data_df <- read_screen_file(request$path, identifier_columns = c(params$gRNA_col, params$gene_col, params$sequence_col))
    baseline <- do.call(perform_crispr_screen_analysis, params)
    baseline$params$ncs_threshold <- cutoff
    remaining <- atop_filter_ncs(baseline$processed_sg_data, baseline$params)$ranked
    by_gene <- table(remaining[[baseline$params$gene_col]])
    list(unfilteredGuides = nrow(baseline$processed_sg_data), retainedGuides = nrow(remaining),
         unfilteredGenes = nrow(baseline$gene_summary_data),
         scoreableGenes = sum(by_gene >= max(1L, baseline$params$min_sgrna_threshold)))
}

process_data <- function(request) {
    source_modules("analysis")
    params <- merge_defaults(request$parameters, request_defaults$screen)
    with_mageck <- isTRUE(params$run_mageck)
    params$run_mageck <- NULL
    params$progress_callback <- NULL
    raw <- read_screen_file(request$path, identifier_columns = c(params$gRNA_col, params$gene_col, params$sequence_col))
    input_preview <- screen_input_preview(request$path, raw)
    progress <- worker_progress(request[["id"]])
    result <- do.call(
        perform_crispr_screen_analysis,
        c(list(raw_data_df = raw, progress_callback = progress), params)
    )
    mageck <- if (with_mageck) {
        tryCatch(run_mageck_rra(raw, result$params, request$artifactDir), error = function(error) {
            if (!isTRUE(request[["allowMageckFailure"]])) stop(error)
            progress("MAGeCK RRA failed. Saving the ATOP results.")
            list(settings = list(status = "failed", error = conditionMessage(error)))
        })
    }
    result$params$run_mageck <- with_mageck
    result$params$mageck <- mageck$settings
    result$params$input_sha256 <- request$inputSha256
    result$params <- with_runtime_provenance(result$params)
    result$checkpointId <- new_checkpoint_id()
    artifacts <- list(
        normalizedCountsRds = save_rds_artifact(result$normalized_counts, request$artifactDir, "normalized_counts.rds"),
        analysisStateRds = save_rds_artifact(result, request$artifactDir, "analysis_state.rds")
    )
    artifacts <- c(artifacts, mageck$files)
    if (!is.null(request$artifactDir)) {
        target <- file.path(request$artifactDir, "analysis-settings.json")
        jsonlite::write_json(result$params, target, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
        artifacts$settings <- target
    }
    response <- list(
        status = "completed",
        checkpointId = result$checkpointId,
        inputPreview = input_preview,
        summary = list(
            processedSgrnaRows = nrow(result$processed_sg_data),
            geneRows = nrow(result$gene_summary_data),
            filteredRows = if (is.null(result$filtered_genes_sgrna_data)) 0L else nrow(result$filtered_genes_sgrna_data),
            parameters = result$params
        ),
        tables = list(
            sgrna = compact_table(result$processed_sg_data),
            ncsExcluded = compact_table(result$ncs_excluded),
            mageckGenes = compact_table(mageck$genes),
            mageckGuides = compact_table(mageck$guides),
            ncsQc = compact_table(result$sg_ncs_filter_qc),
            genes = compact_table(result$gene_summary_data),
            filtered = compact_table(result$filtered_genes_sgrna_data)
        ),
        artifacts = artifacts[!vapply(artifacts, is.null, logical(1))]
    )
    response$pairedCountColumns <- paired_count_columns(result)
    set_screen_state(result, artifacts$analysisStateRds)
    response
}

run_gsea <- function(request) {
    source_modules("gsea")
    recover_project_state(request)
    screen <- state$workspace$screen$result
    if (is.null(screen)) stop("Complete data processing before running GSEA")
    params <- merge_defaults(request$parameters, request_defaults$gsea)
    params$progress_callback <- NULL
    result <- do.call(
        perform_gsea_analysis_clusterprofiler,
        c(
            list(
                gene_summary_df = screen$gene_summary_data,
                gmt_file_path = request$gmtPath,
                gene_id_column = screen$params$gene_col,
                progress_callback = worker_progress(request[["id"]])
            ),
            params
        )
    )
    result$parameters$gmt_sha256 <- request$inputSha256
    result$parameters <- with_runtime_provenance(result$parameters)
    result$checkpointId <- new_checkpoint_id()
    result$screenCheckpointId <- screen[["checkpointId"]]
    artifacts <- list(
        gseaPositiveRds = save_rds_artifact(result$gsea_object_positive, request$artifactDir, "gsea_positive.rds"),
        gseaNegativeRds = save_rds_artifact(result$gsea_object_negative, request$artifactDir, "gsea_negative.rds"),
        gseaStateRds = save_rds_artifact(result, request$artifactDir, "gsea_state.rds")
    )
    response <- list(
        status = "completed",
        checkpointId = result$checkpointId,
        parameters = result$parameters,
        positive = compact_table(result$gsea_results_positive_df),
        negative = compact_table(result$gsea_results_negative_df),
        pathwayHighlights = pathway_highlights(result),
        artifacts = artifacts[!vapply(artifacts, is.null, logical(1))]
    )
    response$screenCheckpointId <- result[["screenCheckpointId"]]
    set_pathway_state(result, artifacts$gseaStateRds)
    response
}
