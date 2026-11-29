#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the unpacked app's Contents/Resources/atop directory.")
bundle <- normalizePath(args[[1]], mustWork = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]])
source(file.path(dirname(script), "runtime-package-set.R"), local = TRUE)

lock <- jsonlite::read_json(file.path(bundle, "renv.lock"))
manifest <- jsonlite::read_json(file.path(bundle, "runtime-manifest.json"))
if (!identical(as.character(getRversion()), lock$R$Version) ||
    !identical(manifest$rVersion, lock$R$Version)) {
    stop("Bundled R and runtime manifest must match renv.lock (R ", lock$R$Version, ").")
}
if (!identical(manifest$bioconductorVersion, lock$Bioconductor$Version)) {
    stop("Bioconductor version in the runtime manifest differs from renv.lock.")
}

library_root <- normalizePath(file.path(bundle, "runtime", "R.framework", "Resources", "library"), mustWork = TRUE)
if (!identical(normalizePath(.Library, mustWork = TRUE), library_root)) {
    stop("Runtime verification must use the R framework inside the bundle.")
}
installed <- utils::installed.packages(lib.loc = library_root, fields = "RemoteSha", noCache = TRUE)
required <- runtime_required_packages(file.path(bundle, "analysis", "DESCRIPTION"), installed)
locked <- vapply(lock$Packages, function(record) record$Version, character(1))
packaged <- installed[, "Version"]
disallowed <- setdiff(names(packaged)[!installed[, "Priority"] %in% c("base", "recommended")], names(locked))
if (length(disallowed)) {
    stop("Bundled packages are absent from renv.lock: ", paste(disallowed, collapse = ", "))
}
versions <- intersect(names(packaged), names(locked))
unlocked <- Filter(function(package) {
    !runtime_locked_package_matches(lock$Packages[[package]], installed[package, ])
}, versions)
wrong_versions <- unlocked[packaged[unlocked] != locked[unlocked]]
if (length(wrong_versions)) {
    details <- sprintf("%s (%s installed, %s locked)", wrong_versions, packaged[wrong_versions], locked[wrong_versions])
    stop("Bundled R packages differ from renv.lock: ", paste(details, collapse = ", "))
}
if (length(unlocked)) {
    stop("Bundled R packages differ from locked Git commits: ", paste(unlocked, collapse = ", "))
}
cat(sprintf("Verified R %s and %d bundled packages (%d required by the analysis engine).\n",
            as.character(getRversion()), length(packaged), length(required)))
