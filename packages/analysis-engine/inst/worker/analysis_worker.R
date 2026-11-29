#!/usr/bin/env Rscript

# Thin process entrypoint. Statistical functions remain under R/, while the
# Electron protocol, analysis commands, and visualization commands live in
# focused worker modules.

local({
    script_arguments <- enc2utf8(commandArgs(trailingOnly = FALSE))
    script_flag <- grep("^--file=", script_arguments, value = TRUE)
    script_path <- if (length(script_flag) > 0L) {
        sub("^--file=", "", script_flag[[1]])
    } else {
        file.path(getwd(), "inst", "worker", "analysis_worker.R")
    }

    # Domain functions retain their process-level environment for Rcpp and
    # serialized plots. JSON handlers and session state live in the child scope.
    worker <- new.env(parent = globalenv())
    worker$worker_root <- dirname(normalizePath(script_path, mustWork = TRUE))
    engine_root <- file.path(worker$worker_root, "..", "..")
    worker$analysis_root <- normalizePath(
        enc2utf8(Sys.getenv("ATOP_ANALYSIS_ROOT", unset = engine_root)), mustWork = FALSE
    )
    Sys.setenv(ATOP_ANALYSIS_ROOT = worker$analysis_root)
    worker$runtime_root <- enc2utf8(Sys.getenv("ATOP_RUNTIME_ROOT", unset = ""))

    for (module in c("runtime.R", "workspace_state.R", "mageck.R", "analysis_commands.R", "visualization_commands.R", "dispatcher.R")) {
        sys.source(file.path(worker$worker_root, "modules", module), envir = worker)
    }
    worker$run_worker_loop()
})
