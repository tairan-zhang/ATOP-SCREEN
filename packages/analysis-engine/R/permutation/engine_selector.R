engine_selector <- function(
    sgrna_info_dt,
    gene_summary_dt,
    gene_col,
    N_perm = 100000,
    n_cores = NULL,
    progress_callback = NULL,
    user_engine_choice = "cpp",
    min_sgrna_threshold = 0, seed = 42L, cpp_load_error = NULL) {

    if (!user_engine_choice %in% c("cpp", "r_parallel")) {
        user_engine_choice <- "cpp"
        if (!is.null(progress_callback)) {
            progress_callback("Unknown engine choice, defaulting to C++ engine")
        }
    }

    engine_name <- switch(user_engine_choice, cpp = "C++17 Engine", r_parallel = "R Parallel Engine")
    if (!is.null(progress_callback)) {
        progress_callback(paste("User Selection:", engine_name))
    }

    fallback_reason <- NULL
    if (user_engine_choice == "cpp") {
        result <- tryCatch({
            if (!is.null(cpp_load_error)) stop(cpp_load_error, call. = FALSE)
            perform_cpp_permutation(
                sgrna_data = sgrna_info_dt,
                gene_summary_data = gene_summary_dt,
                gene_col = gene_col,
                n_permutations = N_perm,
                min_sgrna_threshold = min_sgrna_threshold,
                seed = seed,
                n_threads = n_cores,
                progress_callback = progress_callback
            )
        }, error = identity)
        if (!inherits(result, "error")) return(result)
        fallback_reason <- conditionMessage(result)
        if (!is.null(progress_callback)) {
            progress_callback(paste("C++ engine failed, switching to R Parallel Engine:", fallback_reason))
        }
    }

    if (!is.null(progress_callback)) {
        progress_callback("Using R Parallel Engine")
    }
    result <- perform_permutation(
        sgrna_info_dt = sgrna_info_dt,
        gene_summary_dt = gene_summary_dt,
        gene_col = gene_col,
        N_perm = N_perm,
        n_cores = n_cores,
        progress_callback = progress_callback,
        seed = seed
    )
    result$cpp_fallback_reason <- fallback_reason
    result
}
