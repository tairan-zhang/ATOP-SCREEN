suppressPackageStartupMessages(library(jsonlite))

request_defaults <- jsonlite::fromJSON(file.path(worker_root, "request-defaults.json"), simplifyVector = FALSE)
figure_formats <- jsonlite::fromJSON(file.path(worker_root, "figure-formats.json"), simplifyVector = FALSE)
screen_matrix_formats <- jsonlite::fromJSON(file.path(worker_root, "screen-matrix-formats.json"), simplifyVector = FALSE)

domain <- parent.env(environment())
sys.source(file.path(analysis_root, "R", "runtime", "defaults.R"), envir = domain)

state <- new.env(parent = emptyenv())
state$loaded <- character()
state$workspace <- list()

with_runtime_provenance <- function(parameters) {
    parameters$r_version <- as.character(getRversion())
    parameters$software_version <- read.dcf(file.path(analysis_root, "DESCRIPTION"), fields = "Version")[[1L]]
    candidates <- c(
        if (nzchar(runtime_root)) file.path(runtime_root, "renv.lock"),
        file.path(analysis_root, "..", "..", "renv.lock")
    )
    lock_path <- candidates[file.exists(candidates)][1L]
    parameters$renv_lock_sha256 <- if (!is.na(lock_path)) {
        digest::digest(file = lock_path, algo = "sha256", serialize = FALSE)
    }
    parameters
}

emit <- function(payload) {
    cat(jsonlite::toJSON(payload, digits = NA, auto_unbox = TRUE, null = "null", na = "null"), "\n", sep = "")
    flush.console()
}

emit_error <- function(id, error) {
    emit(list(id = id, ok = FALSE, error = conditionMessage(error), class = class(error)[[1]] %||% "error"))
}

load_common_packages <- function() {
    packages <- c(
        "dplyr", "tidyr", "stringr", "data.table", "readxl", "Rcpp",
        "ggplot2", "ggpubr", "ggrepel", "patchwork", "RColorBrewer",
        "svglite", "ragg"
    )
    for (package in packages) {
        if (requireNamespace(package, quietly = TRUE)) {
            suppressPackageStartupMessages(library(package, character.only = TRUE))
        }
    }
}

module_groups <- list(
    analysis = c(
        progress = "R/runtime/progress_tracker.R",
        r_permutation = "R/permutation/r_parallel.R",
        cpp_interface = "R/permutation/cpp/interface.R",
        engine_selector = "R/permutation/engine_selector.R",
        atop_validation = "R/atop/validation.R",
        atop_preprocessing = "R/atop/preprocessing.R",
        atop_scoring = "R/atop/scoring.R",
        atop_statistics = "R/atop/statistics.R",
        atop_orchestrator = "R/atop/orchestrator.R"
    ),
    gsea = c(
        gsea_clusterprofiler = "R/gsea/clusterprofiler.R",
        gsea_running_helpers = "R/plotting/gsea/running_helpers.R"
    ),
    plotting = c(
        plotting_typography = "R/plotting/common/typography.R",
        gene_common = "R/plotting/gene/common.R",
        gene_volcano = "R/plotting/gene/volcano.R",
        gene_ranking = "R/plotting/gene/ranking.R",
        gsea_lollipop = "R/plotting/gsea/lollipop.R",
        gsea_running_gseavis = "R/plotting/gsea/running_gseavis.R",
        gsea_running_style = "R/plotting/gsea/running_style.R",
        gsea_running = "R/plotting/gsea/running.R",
        sgrna_paired = "R/plotting/sgrna/paired.R"
    )
)

source_modules <- function(groups = names(module_groups)) {
    unknown <- setdiff(groups, names(module_groups))
    if (length(unknown)) stop("Unknown analysis module group: ", paste(unknown, collapse = ", "))
    requested <- do.call(c, unname(module_groups[unique(groups)]))
    unloaded <- requested[!names(requested) %in% state$loaded]
    if (!length(unloaded)) return(invisible(TRUE))
    if (!length(state$loaded)) load_common_packages()
    for (name in names(unloaded)) {
        file <- file.path(analysis_root, unloaded[[name]])
        if (!file.exists(file)) stop("Analysis module not found: ", file)
        sys.source(file, envir = domain)
        state$loaded <- c(state$loaded, name)
    }
    invisible(TRUE)
}

read_screen_file <- function(path, preview_rows = NULL, identifier_columns = NULL) {
    if (!is.character(path) || length(path) != 1L || !nzchar(path)) stop("A data file path is required")
    path <- enc2utf8(path)
    path <- normalizePath(path, mustWork = TRUE)
    extension <- tolower(tools::file_ext(path))
    parser <- screen_matrix_formats[[extension]]
    if (is.null(parser)) stop("Unsupported file type: .", extension)
    n_max <- if (is.null(preview_rows)) NULL else as.integer(preview_rows)
    read_delimited <- function(reader) {
        args <- list(file = path, stringsAsFactors = FALSE, check.names = FALSE)
        if (length(identifier_columns)) args$colClasses <- setNames(rep("character", length(identifier_columns)), identifier_columns)
        if (!is.null(n_max)) args$nrows <- n_max
        do.call(reader, args)
    }
    switch(parser,
        csv = read_delimited(utils::read.csv),
        tsv = read_delimited(utils::read.delim),
        xlsx = {
            if (!requireNamespace("readxl", quietly = TRUE)) stop("The readxl R package is required for XLSX files")
            args <- list(path = path, .name_repair = "minimal")
            if (length(identifier_columns)) {
                headers <- names(readxl::read_excel(path, .name_repair = "minimal", n_max = 0L))
                args$col_types <- ifelse(headers %in% identifier_columns, "text", "guess")
            }
            if (!is.null(n_max)) args$n_max <- n_max
            do.call(readxl::read_excel, args)
        },
        stop("Unknown Screen matrix parser: ", parser)
    )
}

compact_table <- function(value, rows = NULL) {
    if (is.null(value)) return(NULL)
    frame <- as.data.frame(value, stringsAsFactors = FALSE)
    if (!is.null(rows) && nrow(frame) > rows) frame <- frame[seq_len(rows), , drop = FALSE]
    frame
}

save_rds_artifact <- function(value, directory, file_name) {
    if (is.null(value) || is.null(directory) || !nzchar(as.character(directory))) return(NULL)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    target <- file.path(directory, file_name)
    saveRDS(value, target)
    if (!file.exists(target)) stop("Failed to persist analysis artifact: ", file_name)
    normalizePath(target, mustWork = TRUE)
}

worker_progress <- function(id) {
    force(id)
    function(message) {
        event <- list(event = "progress", id = id, message = message)
        cat(jsonlite::toJSON(event, auto_unbox = TRUE, null = "null"), "\n", sep = "", file = stderr())
        flush(stderr())
    }
}
