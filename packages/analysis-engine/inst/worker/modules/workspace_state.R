new_checkpoint_id <- function() {
    paste(basename(tempdir()), basename(tempfile("checkpoint-")), sep = "-")
}

matches_checkpoint <- function(result, expected_id) {
    is.null(expected_id) || identical(result[["checkpointId"]], expected_id)
}

set_pathway_state <- function(result = NULL, checkpoint = NULL) {
    state$workspace$pathway <- if (!is.null(result)) list(result = result, checkpoint = checkpoint)
}

set_screen_state <- function(result = NULL, checkpoint = NULL) {
    state$workspace <- if (is.null(result)) list() else list(screen = list(result = result, checkpoint = checkpoint))
}

with_workspace_transaction <- function(expression) {
    previous <- state$workspace
    committed <- FALSE
    on.exit(if (!committed) state$workspace <- previous)
    response <- force(expression)
    committed <- TRUE
    response
}

restore_project_state <- function(request) {
    set_screen_state()
    params <- request$parameters %||% list()
    restore <- function() {
        load_project_state(params, allow_empty = "analysisStateRds" %in% names(params))
    }
    status <- if (isTRUE(params[["reportCheckpointErrors"]])) {
        tryCatch(restore(), error = function(error) {
            status <- restore_status()
            checkpoint <- if (status$analysis) "gseaStateRds" else "analysisStateRds"
            status$checkpointErrors <- structure(list(conditionMessage(error)), names = checkpoint)
            status
        })
    } else restore()
    if (isTRUE(params[["reportPairedCountColumns"]]) && status$analysis) {
        status$pairedCountColumns <- paired_count_columns(state$workspace$screen$result)
    }
    if (isTRUE(params[["reportPathwayHighlights"]]) && status$gsea) {
        source_modules("gsea")
        status$pathwayHighlights <- pathway_highlights(state$workspace$pathway$result)
    }
    status
}

pathway_highlights <- function(result) {
    list(
        positive = gsea_pathway_highlights_atop(result$gsea_object_positive),
        negative = gsea_pathway_highlights_atop(result$gsea_object_negative)
    )
}

restore_status <- function() {
    list(status = "restored", analysis = !is.null(state$workspace$screen), gsea = !is.null(state$workspace$pathway))
}

recover_project_state <- function(request, needs_gsea = FALSE) {
    checkpoint <- request[["checkpoint"]]
    if (is.null(checkpoint)) return(invisible(NULL))
    invisible(load_project_state(checkpoint, include_gsea = needs_gsea, allow_empty = TRUE))
}

read_workspace_checkpoint <- function(path, label, is_compatible, expected_id, revision) {
    result <- tryCatch(
        readRDS(normalizePath(path, mustWork = TRUE)),
        error = function(error) stop("The saved ", label, " could not be read: ", conditionMessage(error), call. = FALSE)
    )
    if (!is_compatible(result)) stop("The saved ", label, " is incompatible.", call. = FALSE)
    if (!matches_checkpoint(result, expected_id)) {
        stop("The saved ", label, " belongs to a different ", revision, " revision.", call. = FALSE)
    }
    result
}

is_screen_checkpoint <- function(result) {
    if (!is.list(result) || !is.list(result[["params"]]) ||
        !is.data.frame(result[["gene_summary_data"]])) return(FALSE)

    normalized <- result[["normalized_counts"]]
    params <- result[["params"]]
    skip_normalization <- params[["skip_normalization"]]
    precomputed <- if (is.null(skip_normalization)) identical(params[["comparison_mode"]], "precomputed") else isTRUE(skip_normalization)
    is.data.frame(normalized) || (precomputed && is.null(normalized))
}

is_pathway_checkpoint <- function(result) {
    is.list(result) && is.data.frame(result[["gsea_results_positive_df"]]) &&
        is.data.frame(result[["gsea_results_negative_df"]])
}

load_project_state <- function(checkpoint, include_gsea = TRUE, allow_empty = FALSE) {
    analysis_path <- checkpoint[["analysisStateRds"]]
    gsea_path <- checkpoint[["gseaStateRds"]]
    analysis_id <- checkpoint[["analysisStateId"]]
    gsea_id <- checkpoint[["gseaStateId"]]
    if (is.null(analysis_path)) {
        set_screen_state()
        if (!allow_empty || !is.null(gsea_path)) stop("The saved ATOP analysis state is unavailable")
        return(restore_status())
    }
    screen <- state$workspace$screen
    if (is.null(screen) || !identical(screen$checkpoint, analysis_path) ||
        !matches_checkpoint(screen$result, analysis_id)) {
        set_screen_state()
        if (!file.exists(analysis_path)) stop("The saved ATOP analysis state is unavailable")
        screen <- read_workspace_checkpoint(analysis_path, "ATOP analysis state", is_screen_checkpoint, analysis_id, "Screen")
        set_screen_state(screen, analysis_path)
    }
    pathway <- state$workspace$pathway
    if (include_gsea && (!identical(pathway$checkpoint, gsea_path) ||
                        !matches_checkpoint(pathway$result, gsea_id))) {
        set_pathway_state()
        if (!is.null(gsea_path) && file.exists(gsea_path)) {
            pathways <- read_workspace_checkpoint(gsea_path, "GSEA state", is_pathway_checkpoint, gsea_id, "GSEA")
            source_id <- pathways[["screenCheckpointId"]]
            if (!matches_checkpoint(state$workspace$screen$result, source_id)) {
                stop("The saved GSEA state was computed from a different Screen revision.", call. = FALSE)
            }
            set_pathway_state(pathways, gsea_path)
        }
    }
    restore_status()
}
