#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)

argument_value <- function(name, default = NULL) {
    prefix <- paste0("--", name, "=")
    match <- arguments[startsWith(arguments, prefix)]
    if (length(match) == 0L) return(default)
    sub(prefix, "", match[[1L]], fixed = TRUE)
}

resolve_cpp_output <- function(output_path) {
    for (step in seq_len(40L)) {
        output_path <- normalizePath(output_path, mustWork = FALSE)
        target <- Sys.readlink(output_path)
        if (is.na(target) || !nzchar(target)) return(output_path)
        output_path <- if (startsWith(target, "/")) target else file.path(dirname(output_path), target)
    }
    stop("Unable to resolve the C++ engine output path: ", output_path)
}

publish_cpp_engine <- function(compiled_file, output_path, verify) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    destination <- resolve_cpp_output(output_path)
    stage <- tempfile(".atop-native-", tmpdir = dirname(destination))
    if (!dir.create(stage, mode = "0700")) {
        stop("Failed to stage the C++ engine for: ", output_path)
    }
    on.exit(unlink(stage, recursive = TRUE, force = TRUE), add = TRUE)

    staged_library <- file.path(stage, basename(destination))
    if (!file.copy(compiled_file, staged_library, copy.mode = TRUE)) {
        stop("Failed to copy the C++ engine for: ", output_path)
    }
    verify(staged_library)
    if (!file.rename(staged_library, destination)) {
        stop("Failed to publish the C++ engine to: ", output_path)
    }
}

verify_cpp_permutations <- function(permute) {
    effects <- c(4, 2, 1, -4, -3, -2, -1, -2, 0, 2, 0.5)
    labels <- rep(c("up", "down", "mixed", "small"), c(3L, 4L, 3L, 1L))
    genes <- c("mixed", "small", "up", "down", "absent")
    permutations <- 51L
    seed <- 73L
    valid_counts <- c(permutations, 0, permutations, permutations, 0)
    # Reference counts for the native label stream with this input and seed.
    expected_counts <- list(
        positive_extreme_counts = c(22, 0, 4, 51, 0),
        negative_extreme_counts = c(37, 0, 50, 0, 0),
        valid_permutation_counts = valid_counts
    )
    count_fields <- names(expected_counts)
    eligible <- valid_counts > 0

    run <- function(n = permutations, threads = 1L, offset = 0L, scores = effects) {
        permute(scores, labels, genes, n_permutations = n, min_sgrna_threshold = 2L,
            seed = seed, show_progress = FALSE, n_threads = threads, permutation_offset = offset)
    }
    p_values <- function(extreme) {
        result <- rep(NaN, length(genes))
        result[eligible] <- (extreme[eligible] + 1) / (permutations + 1)
        result
    }
    check_result <- function(result, counts) {
        if (!identical(result[count_fields], counts) ||
            !identical(result$gene_names, genes) ||
            !identical(result$n_valid_genes, sum(eligible)) ||
            !identical(result$n_permutations, permutations) ||
            !identical(result$seed, seed)) {
            stop("The C++ engine does not match the reference directional permutation counts.")
        }
        if (!identical(result$P_positive, p_values(counts$positive_extreme_counts)) ||
            !identical(result$P_negative, p_values(counts$negative_extreme_counts))) {
            stop("The C++ engine does not match the pseudocount-adjusted permutation p-values.")
        }
    }

    tied_counts <- list(
        positive_extreme_counts = valid_counts,
        negative_extreme_counts = valid_counts,
        valid_permutation_counts = valid_counts
    )
    check_result(run(scores = rep(0, length(effects))), tied_counts)
    check_result(run(), expected_counts)
    check_result(run(threads = 2L), expected_counts)

    split <- 17L
    first <- run(n = split)
    second <- run(n = permutations - split, threads = 2L, offset = split)
    if (!identical(Map(`+`, first[count_fields], second[count_fields]), expected_counts)) {
        stop("C++ permutation batches do not reproduce the reference counts.")
    }
}

verify_cpp_engine <- function(staged_library, compiler, analysis_root) {
    library_path <- normalizePath(staged_library, mustWork = TRUE)
    bindings <- new.env(parent = emptyenv())
    compiler$load_precompiled_cpp_engine(library_path, bindings)
    on.exit(dyn.unload(library_path), add = TRUE)

    scoring <- new.env(parent = baseenv())
    sys.source(file.path(analysis_root, "R", "atop", "scoring.R"), envir = scoring)
    guide_counts <- c(seq_len(20L), 98:103)
    effects <- lapply(guide_counts, seq_len)
    genes <- paste0("G", seq_along(guide_counts))
    expected_scores <- vapply(effects, scoring$atop_top_n$score, c(positive = 0, negative = 0, retained = 0))
    all_labels <- c("single", "pair", "absent")
    at_zero <- bindings$perform_cpp_permutation_test(c(4, 2, 6), c("single", "pair", "pair"),
        all_labels, 31L, 0L, 42L, FALSE, 1L)
    at_one <- bindings$perform_cpp_permutation_test(c(4, 2, 6), c("single", "pair", "pair"),
        all_labels, 31L, 1L, 42L, FALSE, 1L)
    stopifnot(identical(at_zero$valid_permutation_counts, c(31L, 31L, 0L)) ||
              isTRUE(all.equal(as.numeric(at_zero$valid_permutation_counts), c(31, 31, 0))))
    stopifnot(identical(at_zero$P_positive, at_one$P_positive),
              identical(at_zero$P_negative, at_one$P_negative))
    observed <- bindings$calculate_observed_scores_cpp(
        unlist(effects), rep(genes, guide_counts), genes, min_sgrna_threshold = 1L
    )
    if (!identical(observed$observed_pos_scores, expected_scores["positive", ]) ||
        !identical(observed$observed_neg_scores, expected_scores["negative", ])) {
        stop("The C++ engine does not match the Adaptive Top-N scoring rule.")
    }

    sys.source(file.path(analysis_root, "R", "atop", "preprocessing.R"), envir = scoring)
    settings <- list(ncs_delta0 = 0.125, ncs_delta1 = 0.5, ncs_delta2 = 0.25)
    boundary <- settings$ncs_delta0
    lfc <- rbind(
        c(-boundary, 0, boundary, NA),
        c(0, boundary, boundary, 0.5),
        c(-1, -boundary, -0.5, -Inf),
        c(0.5, -0.5, 0.25, -0.25),
        c(0.25, 0.5, 1, 2),
        rep(-boundary, 4L),
        c(0.5, NA, NaN, Inf),
        c(NA, NaN, Inf, -Inf)
    )
    expected_ncs <- scoring$atop_ncs(lfc, settings)
    native <- bindings$calculate_ncs_cpp(lfc, settings$ncs_delta0, settings$ncs_delta1, settings$ncs_delta2)
    if (!identical(native, expected_ncs)) {
        stop("The C++ engine does not match the R N-group Concordance Score.")
    }
    verify_cpp_permutations(bindings$perform_cpp_permutation_test)
}

build_cpp_engine <- function() {
    script_arguments <- commandArgs(trailingOnly = FALSE)
    script_path <- sub(
        "^--file=",
        "",
        script_arguments[grepl("^--file=", script_arguments)][1L]
    )
    if (is.na(script_path) || !nzchar(script_path)) stop("Run this file with Rscript")

    project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
    analysis_root <- file.path(project_root, "packages", "analysis-engine")
    source_path <- file.path(analysis_root, "src", "cpp_permutation_engine.cpp")
    output_path <- argument_value(
        "output",
        file.path(project_root, "packaging", "runtime", "macos-arm64", "analysis", "lib", "atop_permutation_engine.so")
    )
    if (!grepl("^/", output_path)) output_path <- file.path(project_root, output_path)

    if (!file.exists(source_path)) stop("C++ engine source not found: ", source_path)
    if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Rcpp is required to build the C++ engine")

    build_root <- tempfile("atop-cpp-engine-")
    dir.create(build_root, recursive = TRUE)
    on.exit(unlink(build_root, recursive = TRUE, force = TRUE), add = TRUE)

    compiler <- new.env(parent = baseenv())
    sys.source(file.path(analysis_root, "R", "permutation", "cpp", "interface.R"), envir = compiler)
    extra_makevars <- character()
    if (identical(Sys.info()[["sysname"]], "Darwin")) {
        runtime <- jsonlite::fromJSON(file.path(project_root, "packaging", "runtime-manifest.json"))
        Sys.setenv(MACOSX_DEPLOYMENT_TARGET = runtime$minimumMacOSVersion)
        extra_makevars <- readLines(file.path(project_root, "packaging", "runtime", "macos-arm64", "Makevars"))
    }
    compiled <- compiler$compile_cpp_source(
        source_path, compiler, file.path(build_root, "cache"),
        rebuild = TRUE, show_output = TRUE, extra_makevars = extra_makevars
    )
    compiled_directory <- normalizePath(compiled$buildDirectory, mustWork = TRUE)
    loaded <- vapply(getLoadedDLLs(), `[[`, character(1), "path")
    engine_candidates <- loaded[dirname(loaded) == compiled_directory & file.exists(loaded)]
    if (length(engine_candidates) != 1L) {
        stop("Unable to identify the compiled C++ engine library")
    }

    publish_cpp_engine(engine_candidates[[1L]], output_path, function(staged_library) {
        verify_cpp_engine(staged_library, compiler, analysis_root)
    })
    cat("Built ATOP C++ engine with R ", as.character(getRversion()), ": ", normalizePath(output_path), "\n", sep = "")
}

if (sys.nframe() == 0L) build_cpp_engine()
