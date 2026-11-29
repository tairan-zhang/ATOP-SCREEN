worker_commands <- jsonlite::fromJSON(file.path(worker_root, "commands.json"), simplifyVector = FALSE)
command_handlers <- lapply(lapply(worker_commands, `[[`, "handler"), get, envir = environment(), mode = "function", inherits = FALSE)

handle_request <- function(request) {
    command <- request[["command"]] %||% "health"
    if (!is.character(command) || length(command) != 1L) stop("Invalid analysis command")
    handler <- command_handlers[[command]]
    if (is.null(handler)) stop("Unknown analysis command: ", command)
    spec <- worker_commands[[command]]
    respond <- function() {
        input <- spec$input
        result <- with_worker_diagnostics({
            if (!is.null(input) && isTRUE(input[[1L]]$snapshot)) {
                run_with_input_snapshot(request, names(input)[[1L]], handler)
            } else {
                handler(request)
            }
        })
        emit(list(id = request[["id"]], ok = TRUE, result = result))
    }
    if (isTRUE(spec$rollbackWorkspaceOnError)) with_workspace_transaction(respond()) else respond()
}

with_worker_diagnostics <- function(expression) {
    diagnostics <- character()
    stream <- textConnection("diagnostics", open = "w", local = TRUE)
    on.exit({
        close(stream)
        writeLines(diagnostics[nzchar(trimws(diagnostics))], stderr())
    }, add = TRUE)
    utils::capture.output(result <- force(expression), file = stream)
    result
}

run_worker_loop <- function(connection = file("stdin", open = "r", encoding = "UTF-8")) {
    on.exit(close(connection), add = TRUE)
    emit(list(event = "ready", status = "ready"))
    repeat {
        line <- readLines(connection, n = 1L, warn = FALSE)
        if (length(line) == 0L) break
        if (!nzchar(trimws(line[[1]]))) next
        id <- NULL
        tryCatch({
            request <- jsonlite::fromJSON(line[[1]], simplifyVector = FALSE)
            if (!is.list(request) || is.null(names(request))) stop("Analysis request must be a JSON object")
            id <- request[["id"]]
            handle_request(request)
        }, error = function(error) emit_error(id, error))
    }
    invisible(TRUE)
}
