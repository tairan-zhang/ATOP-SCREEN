#!/usr/bin/env Rscript
# Restore the exact source archives selected in renv.lock into a dedicated library.
args <- commandArgs(trailingOnly = TRUE)
library_arg <- grep("^--library=", args, value = TRUE)
if (length(library_arg) != 1L) stop("Supply --library=/absolute/path/to/a/dedicated/R/library")
dest <- sub("^--library=", "", library_arg)
if (!grepl("^(/|[A-Za-z]:[/\\\\])", dest)) stop("Use an absolute library path.")
source("scripts/runtime-package-set.R", local = TRUE)
options(repos = NULL)
sources <- normalizePath("packaging/sources", mustWork = TRUE)
sums <- utils::read.table(file.path(sources, "SHA256SUMS"), col.names = c("sha", "file"),
                          colClasses = "character", comment.char = "", stringsAsFactors = FALSE)
paths <- file.path(sources, sums$file)
verify_archives <- function(rows) {
    actual <- tolower(tools::sha256sum(paths[rows]))
    expected <- sums$sha[rows]
    bad <- rows[is.na(actual) | is.na(expected) | actual != expected]
    if (length(bad)) stop("Missing or modified source archive: ", paste(sums$file[bad], collapse = ", "))
}
archive_name <- function(record) paste0(record$Package, "_", record$Version, ".tar.gz")
archive <- function(record) {
    name <- archive_name(record)
    hit <- which(basename(paths) == name)
    if (length(hit) != 1L) stop("Missing or ambiguous pinned archive: ", name)
    paths[[hit]]
}
install_source <- function(path, library, record = NULL, git_root = NULL, announce = TRUE) {
    name <- basename(path)
    if (!is.null(git_root)) {
        staging <- tempfile("atop-r-source-")
        dir.create(staging)
        on.exit(unlink(staging, recursive = TRUE), add = TRUE)
        path <- runtime_stage_git_source(record, path, git_root, staging)
    }
    log <- tempfile(pattern = "atop-r-install-", fileext = ".log")
    on.exit(unlink(log), add = TRUE)
    status <- system2(file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R"),
                      c("CMD", "INSTALL", "--no-multiarch", "-l", shQuote(library), shQuote(path)),
                      stdout = log, stderr = log)
    if (status != 0L) {
        cat(readLines(log, warn = FALSE), sep = "\n")
        stop("Installation failed for ", name, call. = FALSE)
    }
    if (announce) message("Installed ", name)
    TRUE
}
installed <- function(pkg, library) {
    path <- file.path(library, pkg, "DESCRIPTION")
    if (file.exists(path)) read.dcf(path, fields = c("Version", "RemoteSha", "Priority"))[1L, ] else NULL
}
read_restore_lock <- function(bootstrap) {
    # Keep the parser's library in R's temporary directory until its exit hooks finish.
    library <- tempfile("atop-renv-bootstrap-")
    dir.create(library)
    install_source(bootstrap, library, announce = FALSE)
    parser <- loadNamespace("renv", lib.loc = library)
    if (!identical(normalizePath(getNamespaceInfo(parser, "path")), normalizePath(file.path(library, "renv")))) {
        stop("Could not load the verified renv bootstrap. Run the restore in a fresh R session.", call. = FALSE)
    }
    getExportedValue(parser, "lockfile_read")("renv.lock")
}

bootstrap_row <- which(grepl("^renv_[^/]+[.]tar[.]gz$", basename(paths)))
if (length(bootstrap_row) != 1L) stop("Expected one renv bootstrap archive in SHA256SUMS.")
verify_archives(bootstrap_row)
lock <- read_restore_lock(paths[[bootstrap_row]])
locked_r <- lock$R$Version
if (!is.character(locked_r) || length(locked_r) != 1L || is.na(locked_r) || !nzchar(locked_r)) {
    stop("renv.lock does not specify an R version.")
}
if (!identical(as.character(getRversion()), locked_r)) stop("The lockfile requires R ", locked_r, ".")
records <- lock$Packages
if (!identical(records$renv$Package, "renv") ||
    !identical(archive_name(records$renv), basename(paths[[bootstrap_row]]))) {
    stop("The verified renv bootstrap archive differs from renv.lock.")
}

# Check the archives and dependency references before touching the destination library.
archives <- vapply(records, archive, character(1))
verify_archives(setdiff(seq_along(paths), bootstrap_row))
git_roots <- Map(runtime_git_archive_root, records, archives)
unknown <- setdiff(unique(unlist(lapply(records, "[[", "Requirements"))), names(records))
if (length(unknown)) stop("Incomplete lockfile: ", paste(unknown, collapse = ", "))
jobs <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("ATOP_BUILD_JOBS", "2"))
if (is.na(jobs) || jobs < 1L) stop("ATOP_BUILD_JOBS must be a positive integer.")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
dest <- normalizePath(dest, mustWork = TRUE)
.libPaths(c(dest, .Library), include.site = FALSE)
Sys.setenv(R_LIBS = dest, R_LIBS_USER = dest, R_LIBS_SITE = "")
matches <- function(record) {
    actual <- installed(record$Package, dest)
    if (is.null(actual)) {
        system <- installed(record$Package, .Library)
        if (identical(unname(system["Priority"]), "recommended")) actual <- system
    }
    runtime_locked_package_matches(record, actual)
}
pending <- names(Filter(Negate(matches), records))
while (length(pending)) {
    ready <- pending[vapply(pending, function(pkg) !any(records[[pkg]]$Requirements %in% pending), logical(1))]
    if (!length(ready)) stop("Circular dependencies in renv.lock: ", paste(pending, collapse = ", "))
    results <- parallel::mclapply(ready, function(pkg) {
        install_source(archives[[pkg]], dest, records[[pkg]], git_roots[[pkg]])
    }, mc.cores = min(jobs, length(ready)), mc.preschedule = FALSE)
    if (!all(vapply(results, identical, logical(1), TRUE)))
        stop("Could not restore ", paste(ready[!vapply(results, identical, logical(1), TRUE)], collapse = ", "))
    pending <- setdiff(pending, ready)
}
if (!all(vapply(records, matches, logical(1)))) stop("Restored package versions or commits differ from renv.lock.")
cat("Verified", length(records), "locked R packages.\n")
