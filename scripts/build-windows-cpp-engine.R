stopifnot(.Platform$OS.type == "windows", .Machine$sizeof.pointer == 8L,
          as.character(getRversion()) == "4.6.1")
source("scripts/build-macos-cpp-engine.R") # shared contract tests, no Darwin build
target <- argument_value("output")
stopifnot(!is.null(target), endsWith(target, "atop_permutation_engine.dll"))
dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
engine <- normalizePath("packages/analysis-engine", mustWork = TRUE)
compiler <- new.env(parent = baseenv())
sys.source(file.path(engine, "R/permutation/cpp/interface.R"), compiler)
if ("--verify" %in% arguments) {
    verify_cpp_engine(target, compiler, engine)
    cat("Passed ATOP C++ contract, NCS and permutation regressions\n")
} else {
    build <- compiler$compile_cpp_source(file.path(engine, "src/cpp_permutation_engine.cpp"),
        compiler, tempfile("atop-cpp-"), rebuild = TRUE, show_output = TRUE)
    dll <- list.files(build$buildDirectory, pattern = "[.]dll$", full.names = TRUE)
    stopifnot(length(dll) == 1L)
    temp <- tempfile("verify-", tmpdir = dirname(target))
    stopifnot(dir.create(temp))
    staged <- file.path(temp, basename(target))
    stopifnot(file.copy(dll, staged))
    status <- system2(file.path(R.home(), "bin", "Rscript.exe"), c("--vanilla",
        "scripts/build-windows-cpp-engine.R", "--verify", shQuote(paste0("--output=", staged))))
    stopifnot(status == 0L, file.rename(staged, target))
    unlink(temp, recursive = TRUE)
}
