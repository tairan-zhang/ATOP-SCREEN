cpp_exports <- list(
    calculate_observed_scores_cpp = function(diff_scores, gene_labels, unique_genes, min_sgrna_threshold = 0L) {},
    perform_cpp_permutation_test = function(
        diff_scores, gene_labels, unique_genes, n_permutations = 100000L,
        min_sgrna_threshold = 0L, seed = 42L, show_progress = TRUE,
        n_threads = 0L, permutation_offset = 0L
    ) {},
    calculate_ncs_cpp = function(lfc, delta0, delta1, delta2) {}
)

cpp_engine_ready <- function() {
    target <- environment(initialize_cpp_engine)
    all(vapply(names(cpp_exports), function(name) {
        exists(name, mode = "function", envir = target, inherits = FALSE)
    }, logical(1)))
}

compile_cpp_source <- function(source_path, target, cache_dir, rebuild = FALSE,
                               show_output = FALSE, extra_makevars = character()) {
    r_command <- file.path(
        R.home("bin"),
        if (.Platform$OS.type == "windows") "R.exe" else "R"
    )
    configured <- tryCatch(
        suppressWarnings(system2(r_command, c("CMD", "config", "CXX17FLAGS"),
            stdout = TRUE, stderr = FALSE)),
        error = function(e) character()
    )
    base_flags <- configured[nzchar(configured) & !startsWith(configured, "WARNING:")]
    makevars <- character()
    old_makevars <- Sys.getenv("R_MAKEVARS_USER", unset = NA_character_)
    custom_makevars <- !is.na(old_makevars) && nzchar(old_makevars) && file.exists(path.expand(old_makevars))
    if (custom_makevars) {
        makevars <- readLines(path.expand(old_makevars), warn = FALSE)
    }
    if (is.null(attr(configured, "status")) && length(base_flags)) {
        makevars <- c(makevars, paste("CXX17FLAGS =", paste(base_flags, collapse = " "), "-O3 -DNDEBUG"))
    }
    makevars <- c(makevars, extra_makevars)
    if (length(makevars)) {
        makevars_file <- tempfile("atop-cpp17-makevars-")
        on.exit({
            if (is.na(old_makevars)) {
                Sys.unsetenv("R_MAKEVARS_USER")
            } else {
                Sys.setenv(R_MAKEVARS_USER = old_makevars)
            }
            unlink(makevars_file)
        }, add = TRUE)
        writeLines(makevars, makevars_file)
        Sys.setenv(R_MAKEVARS_USER = makevars_file)
    }

    suppressMessages(Rcpp::sourceCpp(
        source_path,
        cacheDir = cache_dir,
        rebuild = rebuild || custom_makevars,
        showOutput = show_output,
        env = target
    ))
}

cpp_engine_path <- function(...) {
    file.path(Sys.getenv("ATOP_ANALYSIS_ROOT", unset = getwd()), ...)
}

compile_cpp_engine <- function() {
    cpp_file <- cpp_engine_path("src", "cpp_permutation_engine.cpp")
    if (!file.exists(cpp_file)) {
        stop("C++ source file not found: ", cpp_file)
    }

    cat("Compiling C++ Permutation Engine...\n")
    cache_dir <- tempfile("atop-cpp-engine-")
    compile_cpp_source(cpp_file, environment(initialize_cpp_engine), cache_dir)
    if (!cpp_engine_ready()) stop("C++ functions are unavailable after compilation.")
    cat("C++ Engine compiled successfully\n")
    invisible(TRUE)
}

load_precompiled_cpp_engine <- function(
    candidate = Sys.getenv("ATOP_CPP_ENGINE_LIBRARY", unset = ""),
    target = environment(initialize_cpp_engine)
) {
    library_name <- if (.Platform$OS.type == "windows") {
        "atop_permutation_engine.dll"
    } else {
        "atop_permutation_engine.so"
    }
    if (!nzchar(candidate)) candidate <- cpp_engine_path("lib", library_name)
    if (!file.exists(candidate)) {
        stop("The precompiled C++ engine library was not found.", call. = FALSE)
    }

    dll_info <- NULL
    loaded <- tryCatch({
        path <- normalizePath(candidate, mustWork = TRUE)
        already_loaded <- path %in% vapply(getLoadedDLLs(), `[[`, character(1), "path")
        dll_info <- dyn.load(path)
        exports <- lapply(names(cpp_exports), function(name) {
            Rcpp:::sourceCppFunction(cpp_exports[[name]], FALSE, dll_info, paste0("sourceCpp_1_", name))
        })
        names(exports) <- names(cpp_exports)
        list2env(exports, envir = target)
        TRUE
    }, error = identity)
    if (isTRUE(loaded)) {
        cat("Precompiled C++ Engine loaded successfully\n")
        return(invisible(TRUE))
    }
    if (!is.null(dll_info) && !already_loaded) try(dyn.unload(path), silent = TRUE)
    stop("Could not load the precompiled C++ engine: ", conditionMessage(loaded), call. = FALSE)
}

detect_system_config <- function() {
    detected <- suppressWarnings(parallel::detectCores(logical = TRUE))
    if (length(detected) != 1L || is.na(detected) || detected < 1L) {
        detected <- 1L
    }
    detected <- as.integer(detected)
    recommended_threads <- max(1L, detected - 1L)

    memory_gb <- tryCatch(
        {
            if (identical(Sys.info()[["sysname"]], "Darwin")) {
                bytes <- as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE))
                round(bytes / 1024^3, 1)
            } else {
                NA_real_
            }
        },
        error = function(e) NA_real_
    )

    list(
        n_cores = detected,
        optimal_threads = recommended_threads,
        memory_gb = memory_gb
    )
}

resolve_cpp_threads <- function(n_threads = NULL, n_permutations = 1L) {
    config <- detect_system_config()
    if (
        is.null(n_threads) ||
        length(n_threads) != 1L ||
        is.na(n_threads) ||
        !is.finite(n_threads) ||
        n_threads <= 0
    ) {
        n_threads <- config$optimal_threads
    }
    as.integer(max(1L, min(as.integer(n_threads), as.integer(n_permutations), config$n_cores)))
}

normalize_cpp_seed <- function(seed = NULL) {
    if (is.null(seed)) {
        return(sample.int(.Machine$integer.max, 1L))
    }
    if (length(seed) != 1L || is.na(seed) || !is.finite(seed)) {
        stop("seed must be one finite integer")
    }
    as.integer(seed)
}

prepare_cpp_permutation_data <- function(
    sgrna_data,
    gene_col = "Gene",
    score_col = "diff_score",
    min_sgrna_threshold = 0L
) {
    if (!gene_col %in% colnames(sgrna_data)) {
        stop("Gene column not found: ", gene_col)
    }
    if (!score_col %in% colnames(sgrna_data)) {
        stop("Score column not found: ", score_col)
    }
    if (length(min_sgrna_threshold) != 1L || !is.numeric(min_sgrna_threshold) ||
        !is.finite(min_sgrna_threshold) || min_sgrna_threshold < 0 ||
        min_sgrna_threshold != floor(min_sgrna_threshold) || min_sgrna_threshold > .Machine$integer.max) {
        stop("min_sgrna_threshold must be a nonnegative integer")
    }

    valid_rows <- !is.na(sgrna_data[[gene_col]]) &
        !is.na(sgrna_data[[score_col]]) &
        is.finite(sgrna_data[[score_col]])
    if (!any(valid_rows)) {
        stop("No valid data rows")
    }

    clean_data <- sgrna_data[valid_rows, , drop = FALSE]
    gene_counts <- table(clean_data[[gene_col]])
    valid_genes <- names(gene_counts)[gene_counts >= max(1L, min_sgrna_threshold)]
    if (length(valid_genes) == 0L) {
        stop("No genes have at least ", min_sgrna_threshold, " valid sgRNAs")
    }

    final_data <- clean_data[clean_data[[gene_col]] %in% valid_genes, , drop = FALSE]
    gene_labels <- as.character(final_data[[gene_col]])
    list(
        diff_scores = as.numeric(final_data[[score_col]]),
        gene_labels = gene_labels,
        unique_genes = sort(unique(gene_labels)),
        n_sgrnas = nrow(final_data)
    )
}

format_cpp_permutation_result <- function(
    cpp_result,
    gene_summary_data = NULL,
    gene_col = "Gene",
    elapsed_time = NA_real_
) {
    p_positive <- cpp_result$P_positive
    p_negative <- cpp_result$P_negative
    gene_names <- cpp_result$gene_names

    if (!is.null(gene_summary_data)) {
        if (!gene_col %in% colnames(gene_summary_data)) {
            stop("Gene column not found in gene summary data: ", gene_col)
        }
        matched <- match(as.character(gene_summary_data[[gene_col]]), gene_names)
        p_positive <- cpp_result$P_positive[matched]
        p_negative <- cpp_result$P_negative[matched]
    }

    elapsed_for_rate <- max(as.numeric(elapsed_time), .Machine$double.eps, na.rm = TRUE)
    list(
        P_positive = p_positive,
        P_negative = p_negative,
        gene_names = if (is.null(gene_summary_data)) gene_names else NULL,
        elapsed_time = as.numeric(elapsed_time),
        n_threads = as.integer(cpp_result$n_threads),
        seed = as.integer(cpp_result$seed),
        engine = "C++17",
        performance_stats = list(
            n_valid_genes = as.integer(cpp_result$n_valid_genes),
            n_permutations = as.integer(cpp_result$n_permutations),
            speed = paste(round(cpp_result$n_permutations / elapsed_for_rate), "perms/sec")
        )
    )
}

perform_cpp_permutation <- function(
    sgrna_data,
    gene_summary_data = NULL,
    gene_col = "Gene",
    score_col = "diff_score",
    n_permutations = 100000L,
    min_sgrna_threshold = 0L,
    n_threads = NULL,
    progress_callback = NULL,
    seed = NULL
) {
    n_permutations <- as.integer(n_permutations)
    if (length(n_permutations) != 1L || is.na(n_permutations) || n_permutations < 1L) {
        stop("n_permutations must be at least 1")
    }

    if (!cpp_engine_ready()) initialize_cpp_engine()
    if (!is.null(progress_callback)) {
        progress_callback("Starting C++17 permutation engine")
        progress_callback("Preprocessing data")
    }

    prepared <- prepare_cpp_permutation_data(
        sgrna_data,
        gene_col,
        score_col,
        min_sgrna_threshold
    )
    resolved_threads <- resolve_cpp_threads(n_threads, n_permutations)
    resolved_seed <- normalize_cpp_seed(seed)

    if (!is.null(progress_callback)) {
        progress_callback(paste0(
            "Executing ", n_permutations, " permutations with ",
            resolved_threads, " C++ thread", if (resolved_threads == 1L) "" else "s"
        ))
    }

    start_time <- proc.time()[["elapsed"]]
    cpp_result <- tryCatch(
        perform_cpp_permutation_test(
            diff_scores = prepared$diff_scores,
            gene_labels = prepared$gene_labels,
            unique_genes = prepared$unique_genes,
            n_permutations = n_permutations,
            min_sgrna_threshold = as.integer(min_sgrna_threshold),
            seed = resolved_seed,
            show_progress = FALSE,
            n_threads = resolved_threads,
            permutation_offset = 0L
        ),
        error = function(e) stop("C++ permutation test failed: ", conditionMessage(e))
    )
    elapsed_time <- proc.time()[["elapsed"]] - start_time

    if (!is.null(progress_callback)) {
        progress_callback(paste0(
            "Permutation test completed in ", round(elapsed_time, 2),
            " seconds using ", cpp_result$n_threads, " C++ thread",
            if (cpp_result$n_threads == 1L) "" else "s"
        ))
    }

    format_cpp_permutation_result(
        cpp_result,
        gene_summary_data,
        gene_col,
        elapsed_time
    )
}

initialize_cpp_engine <- function() {
    if (cpp_engine_ready()) return(invisible(TRUE))
    if (!requireNamespace("Rcpp", quietly = TRUE)) {
        stop("Rcpp is required by the C++ permutation engine.", call. = FALSE)
    }
    loaded <- tryCatch(load_precompiled_cpp_engine(), error = identity)
    if (isTRUE(loaded)) return(invisible(TRUE))
    if (!identical(Sys.getenv("ATOP_ALLOW_CPP_COMPILE", unset = "0"), "1")) stop(loaded)
    compile_cpp_engine()
}
