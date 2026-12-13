# Package integrity check. No user data or analysis job is opened.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
win <- .Platform$OS.type == "windows"
if (win) {
  lib <- file.path(root, "runtime/R/library")
  dll <- "atop_permutation_engine.dll"
} else {
  lib <- file.path(root, "runtime/R.framework/Resources/library")
  dll <- "atop_permutation_engine.so"
}
norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
stopifnot(identical(norm(.Library),norm(lib)))
.libPaths(lib, include.site = FALSE)
lock <- jsonlite::read_json(file.path(root, "renv.lock"))
manifest <- jsonlite::read_json(file.path(root, "runtime-manifest.json"))
stopifnot(identical(as.character(getRversion()),lock$R$Version),
          identical(manifest$rVersion, lock$R$Version),
          identical(manifest$bioconductorVersion, lock$Bioconductor$Version))
if (win) stopifnot(manifest$platform == "windows-x64", .Machine$sizeof.pointer == 8L)
ip <- installed.packages(lib.loc = lib, fields = "RemoteSha", noCache = TRUE)
engine <- file.path(root, "analysis")
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
source(file.path(dirname(norm(script)), "../scripts/runtime-package-set.R"))
needed <- runtime_required_packages(file.path(engine, "DESCRIPTION"), ip)
stopifnot(all(needed %in% rownames(ip)))
for (pkg in rownames(ip)) {
    entry <- lock$Packages[[pkg]]
    if (is.null(entry)) {
        if (!ip[pkg,"Priority"] %in% c("base","recommended")) stop("Unpinned package: ",pkg)
    } else if (!runtime_locked_package_matches(entry,ip[pkg,])) stop("Lock mismatch: ",pkg)
}
for (pkg in c("jsonlite","Rcpp","readxl","ggplot2","clusterProfiler","GseaVis","svglite","ragg")) {
    loadNamespace(pkg, lib.loc=lib)
    stopifnot(identical(norm(find.package(pkg)),norm(file.path(lib,pkg))))
}
Sys.setenv(ATOP_ANALYSIS_ROOT=engine)
source(file.path(engine,"R/permutation/cpp/interface.R"))
stopifnot(load_precompiled_cpp_engine(file.path(engine,"lib",dll)),cpp_engine_ready())
cat("PASS: R",as.character(getRversion()),nrow(ip),"installed,",length(needed),"required, precompiled engine loaded\n")
